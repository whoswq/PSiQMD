#include "gromacs_reader.h"

#include <climits>
#include <cmath>
#include <cstddef>
#include <deque>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../topology_builder.h"
#include "core/math/constants.h"

namespace psiqmd::pimd::generalff {
namespace {

std::string trim(const std::string& s) {
    const auto b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) { return ""; }
    const auto e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}

std::string strip_comment(const std::string& line) {
    const auto p = line.find(';');
    return p == std::string::npos ? line : line.substr(0, p);
}

std::vector<std::string> tokenize(const std::string& line) {
    std::vector<std::string> out;
    std::istringstream       iss(line);
    std::string              t;
    while (iss >> t) { out.push_back(t); }
    return out;
}

std::string dir_of(const std::string& path) {
    const auto p = path.find_last_of('/');
    return p == std::string::npos ? "" : path.substr(0, p + 1);
}

// Flatten #include directives; fail fast on C-preprocessor conditionals/macros.
void preprocess(const std::string& path, std::vector<std::string>& out, int depth) {
    if (depth >= 16) { throw std::invalid_argument("gromacs top #include nesting too deep: " + path); }
    std::ifstream in(path);
    if (!in) { throw std::invalid_argument("cannot open gromacs top: " + path); }
    std::string raw;
    while (std::getline(in, raw)) {
        const std::string line = trim(strip_comment(raw));
        if (line.empty()) { continue; }
        if (line[0] == '#') {
            if (line.rfind("#include", 0) == 0) {
                auto a = line.find_first_of("\"<");
                auto b = line.find_last_of("\">");
                if (!(a != std::string::npos && b != std::string::npos && b > a + 1)) {
                    throw std::invalid_argument("malformed #include: " + line);
                }
                preprocess(dir_of(path) + line.substr(a + 1, b - a - 1), out, depth + 1);
                continue;
            }
            std::ostringstream message;
            message << "gromacs top contains an unsupported C-preprocessor directive '" << line
                    << "'. Pre-flatten the topology with `grompp -pp` first.";
            throw std::invalid_argument(message.str());
        }
        out.push_back(line);
    }
}

// ---- intermediate per-moleculetype data (indices local, 0-based) ----
struct MolType {
    std::string                          name;
    std::vector<std::string>             atom_names;  // Local topology order, repeated for each copy
    int                                  nrexcl = 3;
    std::vector<int>                     lj_type;  // per atom -> global LJ type index
    std::vector<Real>                    charge;   // [atoms] in units of e
    std::vector<Real>                    mass;     // [atoms] in electron masses
    std::vector<BondTerm>                bonds;
    std::vector<AngleTerm>               angles;
    std::vector<DihedralTerm>            dihedrals;
    std::vector<std::pair<int, int>>     pairs14;
    std::vector<std::unordered_set<int>> excl;  // explicit [exclusions]
};

Real real_number(const std::string& text) {
    std::size_t end;
    const auto  value = std::stod(trim(text), &end);
    if (!std::isfinite(value) || end != trim(text).size()) {
        throw std::invalid_argument("invalid GROMACS value: " + text);
    }
    return value;
}

int integer(const std::string& text) {
    const Real value = real_number(text);
    if (value < INT_MIN || value > INT_MAX || std::trunc(value) != value) {
        throw std::invalid_argument("invalid GROMACS integer: " + text);
    }
    return static_cast<int>(value);
}

int atom_index(const MolType& molecule, const std::string& text) {
    const int index = integer(text);
    if (index < 1 || static_cast<std::size_t>(index) > molecule.lj_type.size()) {
        throw std::invalid_argument("invalid GROMACS atom index: " + text);
    }
    return index - 1;
}

}  // namespace

Topology read_gromacs(const std::string& top_path, const std::string& gro_path) {
    using namespace units;
    std::vector<std::string> lines;
    preprocess(top_path, lines, 0);

    // ---- defaults ----
    int  comb_rule      = 2;
    bool generate_pairs = false;
    Real fudge_lj       = 1.0;
    Real fudge_qq       = 1.0;

    // ---- atom types: name -> LJ index, sigma/epsilon (au) ----
    std::map<std::string, int>                   type_index;
    std::vector<Real>                            type_sigma;          // [types] in bohr
    std::vector<Real>                            type_eps;            // [types] in hartree
    std::vector<int>                             type_atomic_number;  // [types], zero if unavailable
    std::map<std::string, std::pair<Real, Real>> type_mc;             // name -> (mass_amu, charge_e)

    std::vector<MolType>                     moltypes;
    std::vector<std::pair<std::string, int>> molecules;  // (moltype name, count)

    std::string section;
    MolType*    cur = nullptr;

    auto type_of = [&](const std::string& name) -> int {
        const auto it = type_index.find(name);
        if (it == type_index.end()) {
            std::ostringstream message;
            message << "gromacs: unknown atom type '" << name << "'";
            throw std::invalid_argument(message.str());
        }
        return it->second;
    };

    bool                        defaults = false;
    const std::set<std::string> sections = {"defaults", "atomtypes", "moleculetype", "atoms",     "bonds", "pairs",
                                            "angles",   "dihedrals", "exclusions",   "molecules", "system"};
    for (const std::string& line : lines) {
        if (line[0] == '[') {
            section = trim(line.substr(1, line.find(']') - 1));
            if (line.back() != ']' || !sections.count(section)) {
                throw std::invalid_argument("unsupported GROMACS section " + line);
            }
            if (section == "moleculetype") {
                moltypes.emplace_back();
                cur = &moltypes.back();
            }
            continue;
        }
        const auto t = tokenize(line);
        if (t.empty() || section == "system") { continue; }
        if (!cur && section != "defaults" && section != "atomtypes") {
            throw std::invalid_argument("missing GROMACS moleculetype before " + section);
        }
        auto check_fields = [&](std::size_t lo, std::size_t hi) {
            if (t.size() < lo || t.size() > hi) {
                throw std::invalid_argument("unsupported GROMACS [" + section + "] row: " + line);
            }
        };

        if (section == "defaults") {
            check_fields(2, 5);
            if (defaults || integer(t[0]) != 1) {
                throw std::invalid_argument("invalid GROMACS defaults or non-LJ interaction");
            }
            if (t.size() >= 3 && t[2] != "yes" && t[2] != "no") {
                throw std::invalid_argument("invalid GROMACS gen-pairs");
            }
            generate_pairs = t.size() >= 3 && t[2] == "yes";
            defaults       = true;
            comb_rule      = integer(t[1]);
            if (t.size() >= 4) { fudge_lj = real_number(t[3]); }
            if (t.size() >= 5) { fudge_qq = real_number(t[4]); }
            if (comb_rule != 2 && comb_rule != 3) {
                std::ostringstream message;
                message << "gromacs comb-rule " << comb_rule << " is not supported (use 2 or 3).";
                throw std::invalid_argument(message.str());
            }
        } else if (section == "atomtypes") {
            // name [bonded type] [atomic number] mass charge ptype sigma epsilon
            check_fields(6, 8);
            const auto pt = t.size() - 3;
            if (t[pt] != "A") { throw std::invalid_argument("gromacs [atomtypes] line not understood: " + line); }
            // A single optional field can also be a bonded type (e.g. CT).
            const bool has_number = pt == 5 || (pt == 4 && t[1].find_first_not_of("+-0123456789") == std::string::npos);
            const int  atomic_number = has_number ? integer(t[pt - 3]) : 0;
            const Real sigma         = gmx_length(real_number(t[pt + 1]));
            const Real eps           = gmx_energy(real_number(t[pt + 2]));
            const Real mass          = real_number(t[pt - 2]);
            const Real charge        = real_number(t[pt - 1]);
            if (sigma < 0 || eps < 0 || type_index.count(t[0])) {
                throw std::invalid_argument("invalid GROMACS atom type " + t[0]);
            }
            type_index[t[0]] = static_cast<int>(type_sigma.size());
            type_sigma.push_back(sigma);
            type_eps.push_back(eps);
            type_atomic_number.push_back(atomic_number > 0 ? atomic_number : 0);
            type_mc[t[0]] = {mass, charge};
        } else if (section == "moleculetype") {
            check_fields(2, 2);
            if (!cur->name.empty()) { throw std::invalid_argument("duplicate GROMACS moleculetype definition"); }
            cur->name   = t[0];
            cur->nrexcl = integer(t[1]);
            if (cur->nrexcl < 0) { throw std::invalid_argument("negative GROMACS nrexcl"); }
        } else if (section == "atoms") {
            check_fields(6, 8);
            if (integer(t[0]) != static_cast<long>(cur->lj_type.size()) + 1) {
                throw std::invalid_argument("nonsequential GROMACS atom index " + t[0]);
            }
            cur->atom_names.push_back(t[4]);
            const std::string ty = t[1];
            cur->lj_type.push_back(type_of(ty));
            const Real q = (t.size() > 6) ? real_number(t[6]) : type_mc[ty].second;
            const Real m = (t.size() > 7) ? real_number(t[7]) : type_mc[ty].first;
            cur->charge.push_back(q);          // au charge == e
            cur->mass.push_back(gmx_mass(m));  // amu -> m_e
        } else if (section == "bonds") {
            check_fields(5, 5);
            const int funct = integer(t[2]);
            if (funct != 1) {
                std::ostringstream message;
                message << "gromacs bond function " << funct << " not supported (only 1).";
                throw std::invalid_argument(message.str());
            }
            BondTerm b;
            b.i  = atom_index(*cur, t[0]);
            b.j  = atom_index(*cur, t[1]);
            b.r0 = gmx_length(real_number(t[3]));
            b.k  = gmx_bond_k(real_number(t[4]));  // GROMACS already uses 0.5*k*(r-r0)^2
            cur->bonds.push_back(b);
        } else if (section == "pairs") {
            check_fields(3, 3);
            if (!generate_pairs || integer(t[2]) != 1) {
                throw std::invalid_argument("unsupported GROMACS pair function");
            }
            cur->pairs14.emplace_back(atom_index(*cur, t[0]), atom_index(*cur, t[1]));
        } else if (section == "angles") {
            // columns: ai aj ak funct theta0 k  [r_ub0 k_ub for func 5]
            check_fields(6, 8);
            const int funct = integer(t[3]);
            if (t.size() != (funct == 5 ? 8u : 6u)) {
                throw std::invalid_argument("invalid GROMACS angle coefficients");
            }
            if (funct != 1 && funct != 5) {
                std::ostringstream message;
                message << "gromacs angle function " << funct << " not supported (1 or 5).";
                throw std::invalid_argument(message.str());
            }
            AngleTerm a;
            a.i       = atom_index(*cur, t[0]);
            a.j       = atom_index(*cur, t[1]);
            a.k       = atom_index(*cur, t[2]);
            a.theta0  = real_number(t[4]) * psiqmd::pimd::units::pi / 180.0;
            a.k_theta = gmx_angle_k(real_number(t[5]));
            if (funct == 5 && t.size() >= 8) {  // Urey-Bradley 1-3 spring
                a.r_ub0 = gmx_length(real_number(t[6]));
                a.k_ub  = gmx_bond_k(real_number(t[7]));
            }
            cur->angles.push_back(a);
        } else if (section == "dihedrals") {
            check_fields(8, 8);
            const int    funct = integer(t[4]);
            DihedralTerm d;
            d.i = atom_index(*cur, t[0]);
            d.j = atom_index(*cur, t[1]);
            d.k = atom_index(*cur, t[2]);
            d.l = atom_index(*cur, t[3]);
            if (funct == 1 || funct == 9 || funct == 4) {
                d.kind    = (funct == 4) ? DihedralKind::PeriodicImproper : DihedralKind::Periodic;
                d.delta_n = {real_number(t[5]) * psiqmd::pimd::units::pi / 180.0};
                d.k_n     = {gmx_energy(real_number(t[6]))};
                d.n_n     = {integer(t[7])};
            } else {
                std::ostringstream message;
                message << "gromacs dihedral function " << funct
                        << " (Ryckaert-Bellemans / harmonic improper) is not supported yet.";
                throw std::invalid_argument(message.str());
            }
            cur->dihedrals.push_back(std::move(d));
        } else if (section == "exclusions") {
            if (cur->excl.size() < cur->lj_type.size()) { cur->excl.resize(cur->lj_type.size()); }
            if (t.size() < 2) { throw std::invalid_argument("incomplete GROMACS exclusion"); }
            const int ai = atom_index(*cur, t[0]);
            for (std::size_t k = 1; k < t.size(); ++k) {
                const int aj = atom_index(*cur, t[k]);
                cur->excl[ai].insert(aj);
            }
        } else if (section == "molecules") {
            check_fields(2, 2);
            molecules.emplace_back(t[0], integer(t[1]));
        }
    }
    if (!defaults) { throw std::invalid_argument("missing GROMACS [defaults]"); }
    if (type_sigma.empty() || type_sigma.size() > INT_MAX / type_sigma.size()) {
        throw std::invalid_argument("invalid GROMACS type count");
    }

    // ---- build the global topology ----
    Topology topo;
    topo.lj.n_types = static_cast<int>(type_sigma.size());
    const int nt    = topo.lj.n_types;
    topo.lj.pairs.resize(static_cast<std::size_t>(nt) * (nt + 1) / 2);
    for (int a = 0; a < nt; ++a) {
        for (int b = a; b < nt; ++b) {
            Real sig;
            Real eps;
            if (comb_rule == 2) {  // Lorentz-Berthelot
                sig = 0.5 * (type_sigma[a] + type_sigma[b]);
                eps = std::sqrt(type_eps[a] * type_eps[b]);
            } else {  // geometric (comb-rule 3)
                sig = std::sqrt(type_sigma[a] * type_sigma[b]);
                eps = std::sqrt(type_eps[a] * type_eps[b]);
            }
            const Real  s6 = std::pow(sig, 6);
            LJPairEntry e;
            e.C12                                   = 4.0 * eps * s6 * s6;
            e.C6                                    = 4.0 * eps * s6;
            topo.lj.pairs[topo.lj.pair_index(a, b)] = e;
        }
    }
    topo.lj.pairs14 = topo.lj.pairs;

    std::map<std::string, const MolType*> by_name;
    for (const auto& m : moltypes) {
        if (m.name.empty() || !by_name.emplace(m.name, &m).second) {
            throw std::invalid_argument("missing or duplicate GROMACS moleculetype " + m.name);
        }
    }

    int offset = 0;
    for (const auto& mc : molecules) {
        const auto it = by_name.find(mc.first);
        if (it == by_name.end()) {
            std::ostringstream message;
            message << "gromacs [molecules] references unknown moleculetype '" << mc.first << "'";
            throw std::invalid_argument(message.str());
        }
        const MolType& mt = *it->second;
        if (mc.second <= 0 || mt.lj_type.empty() ||
            mt.lj_type.size() > static_cast<std::size_t>((INT_MAX / 4 - offset) / mc.second)) {
            throw std::invalid_argument("invalid GROMACS molecule size or copy count");
        }
        const int natom = static_cast<int>(mt.lj_type.size());

        // Build the per-moleculetype exclusion sets once (bond graph up to nrexcl
        // plus any explicit exclusions), then remap for each copy.
        std::vector<std::vector<int>> adj(natom);
        for (const auto& b : mt.bonds) {
            adj[b.i].push_back(b.j);
            adj[b.j].push_back(b.i);
        }
        std::vector<std::unordered_set<int>> excl(natom);
        for (int s = 0; s < natom; ++s) {
            std::vector<int> dist(natom, -1);
            std::deque<int>  q{s};
            dist[s] = 0;
            while (!q.empty()) {
                const int u = q.front();
                q.pop_front();
                if (dist[u] == mt.nrexcl) { continue; }
                for (int v : adj[u]) {
                    if (dist[v] < 0) {
                        dist[v] = dist[u] + 1;
                        excl[s].insert(v);
                        q.push_back(v);
                    }
                }
            }
        }
        for (std::size_t s = 0; s < mt.excl.size(); ++s) {
            for (int v : mt.excl[s]) { excl[s].insert(v); }
        }

        for (int copy = 0; copy < mc.second; ++copy) {
            for (int a = 0; a < natom; ++a) {
                AtomRecord ar;
                ar.name          = mt.atom_names[a];
                ar.lj_type       = mt.lj_type[a];
                ar.atomic_number = type_atomic_number[ar.lj_type];
                ar.charge        = mt.charge[a];
                ar.mass          = mt.mass[a];
                ar.mol_id        = topo.nmol;
                topo.atoms.push_back(ar);
            }
            for (auto b : mt.bonds) {
                b.i += offset;
                b.j += offset;
                topo.bonds.push_back(b);
            }
            for (auto a : mt.angles) {
                a.i += offset;
                a.j += offset;
                a.k += offset;
                topo.angles.push_back(a);
            }
            for (auto d : mt.dihedrals) {
                d.i += offset;
                d.j += offset;
                d.k += offset;
                d.l += offset;
                topo.dihedrals.push_back(std::move(d));
            }
            topo.exclusions.resize(topo.exclusions.size() + natom);
            for (int a = 0; a < natom; ++a) {
                for (int v : excl[a]) {
                    topo.exclusions[offset + a].insert(offset + v);
                    topo.exclusions[offset + v].insert(offset + a);
                }
            }
            for (const auto& p : mt.pairs14) {
                Pair14 pr;
                pr.i    = p.first + offset;
                pr.j    = p.second + offset;
                pr.scee = fudge_qq;
                pr.scnb = fudge_lj;
                topo.pairs14.push_back(pr);
            }
            topo.mol_list.push_back(natom);
            ++topo.nmol;
            offset += natom;
        }
    }
    topo.Natom = offset;

    // ---- coordinates + box from the .gro file ----
    std::ifstream gro(gro_path);
    if (!gro) { throw std::invalid_argument("cannot open gromacs gro: " + gro_path); }
    std::string gline;
    std::getline(gro, gline);  // title
    std::getline(gro, gline);  // natom
    const int gnatom = integer(trim(gline));
    if (gnatom != topo.Natom) {
        std::ostringstream message;
        message << "gro natom " << gnatom << " != topology natom " << topo.Natom;
        throw std::invalid_argument(message.str());
    }
    topo.coords.resize(static_cast<std::size_t>(topo.Natom) * 3);
    for (int i = 0; i < topo.Natom; ++i) {
        if (!(std::getline(gro, gline))) { throw std::invalid_argument("gro truncated"); }
        if (gline.size() < 44 || trim(gline.substr(10, 5)) != topo.atoms[i].name) {
            throw std::invalid_argument("invalid gro coordinates or atom order at " + std::to_string(i + 1));
        }
        // fixed columns: x[20:28] y[28:36] z[36:44], nm (8.3f)
        const Real x           = real_number(gline.substr(20, 8));
        const Real y           = real_number(gline.substr(28, 8));
        const Real z           = real_number(gline.substr(36, 8));
        topo.coords[3 * i + 0] = gmx_length(x);
        topo.coords[3 * i + 1] = gmx_length(y);
        topo.coords[3 * i + 2] = gmx_length(z);
    }
    if (!std::getline(gro, gline)) { throw std::invalid_argument("missing GROMACS gro cell"); }
    const auto bt = tokenize(gline);
    if (bt.size() != 3 && bt.size() != 9) { throw std::invalid_argument("invalid GROMACS gro cell"); }
    // GRO order a_x b_y c_z [a_y a_z b_x b_z c_x c_y]. Store columns a,b,c.
    constexpr int index[9] = {0, 4, 8, 3, 6, 1, 7, 2, 5};
    for (std::size_t k = 0; k < bt.size(); ++k) {
        const Real value = gmx_length(real_number(bt[k]));
        if (bt.size() == 3 && value < 0) { throw std::invalid_argument("negative GROMACS box length"); }
        topo.box_tensor[index[k]] = value;
        if (value != 0) { topo.has_box = true; }
    }
    std::string err;
    if (!validate_topology(topo, &err)) { throw std::invalid_argument("GROMACS topology invalid: " + err); }
    return topo;
}

}  // namespace psiqmd::pimd::generalff
