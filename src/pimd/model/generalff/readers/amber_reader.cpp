#include "amber_reader.h"

#include <algorithm>
#include <cctype>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../topology_builder.h"
#include "core/math/Vector3.h"

namespace psiqmd::pimd::generalff {
namespace {

// ---------------------------------------------------------------------------
// Low-level prmtop block parsing
// ---------------------------------------------------------------------------

/// One %FLAG section: its %FORMAT field type/width and the width-sliced tokens.
struct FlagBlock {
    char                     type  = 'a';  ///< I, E/F/D, or a (char)
    int                      width = 0;
    std::vector<std::string> tokens;
};

std::string trim(const std::string& s) {
    const auto b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) { return ""; }
    const auto e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}

/// Parse the inside of a %FORMAT(...) descriptor, e.g. "10I8", "5E16.8", "20a4".
void parse_format(const std::string& fmt, char& type, int& width) {
    std::size_t i = 0;
    while (i < fmt.size() && std::isdigit(static_cast<unsigned char>(fmt[i]))) {
        ++i;  // repeat count
    }
    if (i >= fmt.size()) { throw std::invalid_argument("bad prmtop FORMAT: " + fmt); }
    type = fmt[i++];
    std::string w;
    while (i < fmt.size() && std::isdigit(static_cast<unsigned char>(fmt[i]))) { w.push_back(fmt[i++]); }
    width = w.empty() ? 0 : std::stoi(w);
}

/// Slice one data line into fixed-width fields. Numeric fields drop blanks;
/// char fields keep every slice (a blank atom name must not shift indices).
void slice_line(const std::string& line, char type, int width, std::vector<std::string>& out) {
    if (width <= 0) { return; }
    for (std::size_t pos = 0; pos < line.size(); pos += width) {
        std::string tok = trim(line.substr(pos, width));
        if (type == 'a') {
            out.push_back(tok);
        } else if (!tok.empty()) {
            out.push_back(tok);
        }
    }
}

std::map<std::string, FlagBlock> read_prmtop_blocks(const std::string& path) {
    std::ifstream in(path);
    if (!in) { throw std::invalid_argument("cannot open prmtop: " + path); }

    std::map<std::string, FlagBlock> blocks;
    FlagBlock*                       cur = nullptr;
    std::string                      line;
    while (std::getline(in, line)) {
        if (line.rfind("%FLAG", 0) == 0) {
            const std::string flag = trim(line.substr(5));
            if (blocks.count(flag)) { throw std::invalid_argument("duplicate AMBER flag " + flag); }
            cur = &blocks[flag];
        } else if (line.rfind("%FORMAT", 0) == 0) {
            if (cur == nullptr) { throw std::invalid_argument("%FORMAT before %FLAG in " + path); }
            const auto lp = line.find('(');
            const auto rp = line.find(')');
            if (!(lp != std::string::npos && rp != std::string::npos && rp > lp)) {
                throw std::invalid_argument("malformed %FORMAT: " + line);
            }
            parse_format(line.substr(lp + 1, rp - lp - 1), cur->type, cur->width);
        } else if (line.rfind("%VERSION", 0) == 0 || line.rfind("%COMMENT", 0) == 0) {
            continue;
        } else if (cur != nullptr) {
            slice_line(line, cur->type, cur->width, cur->tokens);
        }
    }
    return blocks;
}

// ---------------------------------------------------------------------------
// Token accessors
// ---------------------------------------------------------------------------

const FlagBlock& require(const std::map<std::string, FlagBlock>& b, const std::string& flag) {
    const auto it = b.find(flag);
    if (it == b.end()) { throw std::invalid_argument("prmtop missing required %FLAG " + flag); }
    return it->second;
}

const FlagBlock* optional_flag(const std::map<std::string, FlagBlock>& b, const std::string& flag) {
    const auto it = b.find(flag);
    return it == b.end() ? nullptr : &it->second;
}

std::vector<long> as_ints(const FlagBlock& fb) {
    std::vector<long> v;
    v.reserve(fb.tokens.size());
    for (const auto& t : fb.tokens) {
        std::size_t end;
        const long  value = std::stol(t, &end);
        if (end != t.size()) { throw std::invalid_argument("invalid AMBER integer " + t); }
        v.push_back(value);
    }
    return v;
}

std::vector<Real> as_dbls(const FlagBlock& fb) {
    std::vector<Real> v;
    v.reserve(fb.tokens.size());
    for (auto t : fb.tokens) {
        for (char& c : t) {
            if (c == 'D' || c == 'd') {
                c = 'E';  // Fortran double exponent
            }
        }
        std::size_t end;
        const Real  value = std::stod(t, &end);
        if (end != t.size() || !std::isfinite(value)) { throw std::invalid_argument("invalid AMBER value " + t); }
        v.push_back(value);
    }
    return v;
}

// ---------------------------------------------------------------------------
// Union-find for vacuum molecule decomposition (no ATOMS_PER_MOLECULE)
// ---------------------------------------------------------------------------

int uf_find(std::vector<int>& p, int x) {
    while (p[x] != x) {
        p[x] = p[p[x]];
        x    = p[x];
    }
    return x;
}
void uf_union(std::vector<int>& p, int a, int b) {
    a = uf_find(p, a);
    b = uf_find(p, b);
    if (a != b) { p[a] = b; }
}

// ---------------------------------------------------------------------------
// inpcrd / restart coordinates + box
// ---------------------------------------------------------------------------

void read_inpcrd(const std::string& path, int natom, std::vector<Real>& xyz_ang, Real box6[6], bool& has_box) {
    std::ifstream in(path);
    if (!in) { throw std::invalid_argument("cannot open inpcrd: " + path); }

    std::string line;
    if (!std::getline(in, line) || !std::getline(in, line)) {
        throw std::invalid_argument("truncated inpcrd: " + path);
    }
    {
        std::istringstream iss(line);
        long               n = 0;
        iss >> n;
        if (n != natom) {
            std::ostringstream message;
            message << "inpcrd natom " << n << " != prmtop natom " << natom;
            throw std::invalid_argument(message.str());
        }
    }

    std::vector<Real> tok;
    Real              v;
    while (in >> v) {
        tok.push_back(v);  // whitespace tokens (coords are <100 Ang in tests)
    }

    if (!in.eof()) { throw std::invalid_argument("invalid inpcrd numeric data: " + path); }
    const std::size_t ncoord = static_cast<std::size_t>(3) * natom;
    if (tok.size() < ncoord) { throw std::invalid_argument("inpcrd has too few coordinates"); }
    xyz_ang.assign(tok.begin(), tok.begin() + ncoord);

    const std::size_t rest = tok.size() - ncoord;
    has_box                = false;
    if (rest == 6) {
        for (int i = 0; i < 6; ++i) { box6[i] = tok[ncoord + i]; }
        has_box = true;
    } else if (rest == ncoord + 6) {  // coords + velocities + box
        for (int i = 0; i < 6; ++i) { box6[i] = tok[tok.size() - 6 + i]; }
        has_box = true;
    } else if (rest != 0 && rest != ncoord) {
        // Recognized layouts are coords, coords+box(6), coords+velocities, or
        // coords+velocities+box. Anything else is malformed; do not guess.
        std::ostringstream message;
        message << "inpcrd '" << path << "' has " << tok.size() << " numeric tokens; expected " << ncoord
                << " (coords), optionally +" << ncoord
                << " (velocities) and/or +6 (box). Refusing to guess the layout.";
        throw std::invalid_argument(message.str());
    }
}

// AMBER's lengths and opposite angles define the x-aligned, right-handed
// cell. Keep a nominal right angle exactly orthogonal for the diagonal path.
void box6_to_tensor_au(const Real box6[6], Real box_tensor[9]) {
    Vector3 length;  // Lattice vector lengths in bohr.
    Vector3 cosine;  // Cosines of alpha, beta and gamma.
    for (int axis = 0; axis < 3; ++axis) {
        const Real angle = box6[axis + 3];
        length[axis]     = units::amber_length(box6[axis]);
        if (!(length[axis] > 0 && std::isfinite(length[axis]) && angle > 0 && angle < 180)) {
            throw std::invalid_argument("invalid AMBER cell length or angle");
        }
        cosine[axis] = angle == 90 ? 0 : std::cos(angle * (psiqmd::pimd::units::pi / 180));
    }
    const Real sin_gamma = std::sqrt(1 - cosine[2] * cosine[2]);
    if (!(sin_gamma > 0)) { throw std::invalid_argument("singular AMBER cell angle"); }
    const Real cy  = (cosine[0] - cosine[1] * cosine[2]) / sin_gamma;
    const Real cz2 = 1 - cosine[1] * cosine[1] - cy * cy;
    if (!(cz2 > 0)) { throw std::invalid_argument("inconsistent AMBER cell angles"); }
    box_tensor[0] = length[0];
    box_tensor[1] = length[1] * cosine[2];
    box_tensor[2] = length[2] * cosine[1];
    box_tensor[4] = length[1] * sin_gamma;
    box_tensor[5] = length[2] * cy;
    box_tensor[8] = length[2] * std::sqrt(cz2);
}

// Only dihedral offsets three and four can carry sign flags.
int atom_index(long offset, int natom, bool signed_flag = false) {
    if ((!signed_flag && offset < 0) || offset <= -3L * natom || offset >= 3L * natom || offset % 3 != 0) {
        throw std::invalid_argument("invalid AMBER atom offset " + std::to_string(offset));
    }
    return static_cast<int>(std::labs(offset) / 3);
}

}  // namespace

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

Topology read_amber(const std::string& prmtop_path, const std::string& inpcrd_path) {
    using namespace units;
    const auto blocks = read_prmtop_blocks(prmtop_path);

    const auto pointers = as_ints(require(blocks, "POINTERS"));
    if (pointers.size() < 31u) { throw std::invalid_argument("POINTERS too short"); }
    if (pointers[0] <= 0 || pointers[0] > INT_MAX / 4 || pointers[1] <= 0 || pointers[1] > INT_MAX / pointers[1]) {
        throw std::invalid_argument("invalid AMBER atom or type count");
    }
    if (pointers[20] != 0 || pointers[30] != 0) {
        throw std::invalid_argument("unsupported AMBER perturbation or extra points");
    }
    if (const auto* pol = optional_flag(blocks, "IPOL"); pol && as_ints(*pol) != std::vector<long>{0}) {
        throw std::invalid_argument("unsupported AMBER polarization");
    }
    for (const auto& block : blocks) {
        if (block.first.find("CMAP") != std::string::npos || block.first.rfind("CHARMM", 0) == 0 ||
            block.first == "LENNARD_JONES_CCOEF" || block.first == "CTITLE") {
            throw std::invalid_argument("unsupported AMBER interaction: " + block.first);
        }
    }
    const int natom  = static_cast<int>(pointers[0]);
    const int ntypes = static_cast<int>(pointers[1]);
    const int ifbox  = static_cast<int>(pointers[27]);

    Topology topo;
    topo.Natom = natom;

    // --- per-atom: name, charge, mass, LJ type ---
    const auto names   = require(blocks, "ATOM_NAME").tokens;
    const auto charges = as_dbls(require(blocks, "CHARGE"));
    const auto masses  = as_dbls(require(blocks, "MASS"));
    const auto atype   = as_ints(require(blocks, "ATOM_TYPE_INDEX"));
    if (static_cast<int>(charges.size()) != natom) { throw std::invalid_argument("CHARGE count"); }
    if (static_cast<int>(masses.size()) != natom) { throw std::invalid_argument("MASS count"); }
    if (static_cast<int>(atype.size()) != natom) { throw std::invalid_argument("ATOM_TYPE_INDEX count"); }
    if (names.size() < static_cast<size_t>(natom)) { throw std::invalid_argument("insufficient ATOM_NAME entries"); }
    topo.atoms.resize(natom);
    for (int i = 0; i < natom; ++i) {
        if (atype[i] < 1 || atype[i] > ntypes) { throw std::invalid_argument("invalid AMBER atom type"); }
        topo.atoms[i].name    = names[i];
        topo.atoms[i].charge  = amber_charge(charges[i]);
        topo.atoms[i].mass    = amber_mass(masses[i]);
        topo.atoms[i].lj_type = static_cast<int>(atype[i]) - 1;  // 1-based -> 0-based
    }
    if (const auto* flag = optional_flag(blocks, "ATOMIC_NUMBER")) {
        const auto numbers = as_ints(*flag);
        if (numbers.size() != topo.atoms.size()) { throw std::invalid_argument("AMBER ATOMIC_NUMBER count"); }
        for (int i = 0; i < natom; ++i) {
            if (numbers[i] > INT_MAX) { throw std::invalid_argument("AMBER ATOMIC_NUMBER exceeds int"); }
            if (numbers[i] > 0) { topo.atoms[i].atomic_number = static_cast<int>(numbers[i]); }
        }
    }

    // --- LJ pair table from ICO + ACOEF/BCOEF ---
    const auto ico   = as_ints(require(blocks, "NONBONDED_PARM_INDEX"));
    const auto acoef = as_dbls(require(blocks, "LENNARD_JONES_ACOEF"));
    const auto bcoef = as_dbls(require(blocks, "LENNARD_JONES_BCOEF"));
    if (!(static_cast<int>(ico.size()) == ntypes * ntypes)) {
        throw std::invalid_argument("NONBONDED_PARM_INDEX size");
    }
    topo.lj.n_types = ntypes;
    topo.lj.pairs.resize(static_cast<std::size_t>(ntypes) * (ntypes + 1) / 2);
    for (int ti = 0; ti < ntypes; ++ti) {
        for (int tj = ti; tj < ntypes; ++tj) {
            const long  idx = ico[ntypes * ti + tj];  // 1-based 6-12 index
            LJPairEntry e;
            if (idx > 0) {
                if (static_cast<std::size_t>(idx) > std::min(acoef.size(), bcoef.size())) {
                    throw std::invalid_argument("invalid AMBER LJ parameter index");
                }
                e.C12 = amber_lj_A(acoef[idx - 1]);
                e.C6  = amber_lj_B(bcoef[idx - 1]);
            } else if (idx < 0) {
                // A negative index selects a 10-12 H-bond interaction.
                std::ostringstream message;
                message << "generalff AMBER reader: type pair (" << ti << "," << tj
                        << ") uses an unsupported 10-12 H-bond LJ "
                           "(negative NONBONDED_PARM_INDEX).";
                throw std::invalid_argument(message.str());
            }  // idx == 0: no LJ interaction defined for this type pair
            topo.lj.pairs[topo.lj.pair_index(ti, tj)] = e;
        }
    }
    topo.lj.pairs14 = topo.lj.pairs;  // AMBER 1-4 uses the same LJ table, scaled per pair

    // --- bonds ---
    const auto bond_k    = as_dbls(require(blocks, "BOND_FORCE_CONSTANT"));
    const auto bond_r0   = as_dbls(require(blocks, "BOND_EQUIL_VALUE"));
    auto       add_bonds = [&](const FlagBlock& fb) {
        const auto t = as_ints(fb);
        if (t.size() % 3 != 0) { throw std::invalid_argument("truncated AMBER bonded list"); }
        for (std::size_t k = 0; k + 3 <= t.size(); k += 3) {
            BondTerm bt;
            bt.i           = atom_index(t[k], natom);
            bt.j           = atom_index(t[k + 1], natom);
            const auto idx = t[k + 2];
            if (idx < 1 || static_cast<std::size_t>(idx) > std::min({bond_k.size(), bond_r0.size()})) {
                throw std::invalid_argument("invalid AMBER bonded parameter index");
            }
            const auto p = static_cast<std::size_t>(idx - 1);
            // AMBER bond energy is K(r-r0)^2 (no 1/2 factor); double the constant
            // for BondTerm's 0.5*k*(r-r0)^2 convention.
            bt.k  = amber_bond_k(2.0 * bond_k[p]);
            bt.r0 = amber_length(bond_r0[p]);
            topo.bonds.push_back(bt);
        }
    };
    add_bonds(require(blocks, "BONDS_INC_HYDROGEN"));
    add_bonds(require(blocks, "BONDS_WITHOUT_HYDROGEN"));

    // --- angles ---
    const auto ang_k      = as_dbls(require(blocks, "ANGLE_FORCE_CONSTANT"));
    const auto ang_th0    = as_dbls(require(blocks, "ANGLE_EQUIL_VALUE"));  // already radians
    auto       add_angles = [&](const FlagBlock& fb) {
        const auto t = as_ints(fb);
        if (t.size() % 4 != 0) { throw std::invalid_argument("truncated AMBER bonded list"); }
        for (std::size_t k = 0; k + 4 <= t.size(); k += 4) {
            AngleTerm at;
            at.i           = atom_index(t[k], natom);
            at.j           = atom_index(t[k + 1], natom);
            at.k           = atom_index(t[k + 2], natom);
            const auto idx = t[k + 3];
            if (idx < 1 || static_cast<std::size_t>(idx) > std::min({ang_k.size(), ang_th0.size()})) {
                throw std::invalid_argument("invalid AMBER bonded parameter index");
            }
            const auto p = static_cast<std::size_t>(idx - 1);
            // AMBER angle energy is K(theta-theta0)^2 (no 1/2 factor); double the
            // constant for AngleTerm's 0.5*k*(theta-theta0)^2 convention.
            at.k_theta = amber_angle_k(2.0 * ang_k[p]);
            at.theta0  = ang_th0[p];
            topo.angles.push_back(at);
        }
    };
    add_angles(require(blocks, "ANGLES_INC_HYDROGEN"));
    add_angles(require(blocks, "ANGLES_WITHOUT_HYDROGEN"));

    // --- dihedrals (proper + improper) and 1-4 pairs ---
    const auto  dih_k   = as_dbls(require(blocks, "DIHEDRAL_FORCE_CONSTANT"));
    const auto  dih_per = as_dbls(require(blocks, "DIHEDRAL_PERIODICITY"));
    const auto  dih_ph  = as_dbls(require(blocks, "DIHEDRAL_PHASE"));
    const auto* scee_fb = optional_flag(blocks, "SCEE_SCALE_FACTOR");
    const auto* scnb_fb = optional_flag(blocks, "SCNB_SCALE_FACTOR");
    const auto  scee    = scee_fb ? as_dbls(*scee_fb) : std::vector<Real>(dih_k.size(), 1.2);
    const auto  scnb    = scnb_fb ? as_dbls(*scnb_fb) : std::vector<Real>(dih_k.size(), 2.0);

    std::set<std::pair<int, int>> seen14;
    auto                          add_dihedrals = [&](const FlagBlock& fb) {
        const auto t = as_ints(fb);
        if (t.size() % 5 != 0) { throw std::invalid_argument("truncated AMBER bonded list"); }
        for (std::size_t k = 0; k + 5 <= t.size(); k += 5) {
            const long ak3 = t[k + 2], al3 = t[k + 3];
            const auto idx = t[k + 4];
            if (idx < 1 || static_cast<std::size_t>(idx) >
                               std::min({dih_k.size(), dih_ph.size(), dih_per.size(), scee.size(), scnb.size()})) {
                throw std::invalid_argument("invalid AMBER bonded parameter index");
            }
            const auto   p = static_cast<std::size_t>(idx - 1);
            DihedralTerm d;
            d.i                    = atom_index(t[k], natom);
            d.j                    = atom_index(t[k + 1], natom);
            d.k                    = atom_index(ak3, natom, true);
            d.l                    = atom_index(al3, natom, true);
            const bool is_improper = (al3 < 0);
            d.kind                 = is_improper ? DihedralKind::PeriodicImproper : DihedralKind::Periodic;
            d.k_n                  = {amber_energy(dih_k[p])};
            d.delta_n              = {dih_ph[p]};
            if (std::abs(dih_per[p]) > INT_MAX || std::trunc(dih_per[p]) != dih_per[p]) {
                throw std::invalid_argument("invalid AMBER dihedral periodicity");
            }
            d.n_n = {std::abs(static_cast<int>(std::lround(dih_per[p])))};
            topo.dihedrals.push_back(std::move(d));

            // A 1-4 pair is generated only when neither flag is set (proper,
            // not end-suppressed). AMBER stores SCEE/SCNB as divisors.
            if (ak3 >= 0 && al3 >= 0) {
                int a = atom_index(t[k], natom);
                int b = atom_index(al3, natom);
                if (a > b) { std::swap(a, b); }
                if (a != b && seen14.insert({a, b}).second) {
                    const Real se = scee[p];
                    const Real sn = scnb[p];
                    if (!(se > 0 && sn > 0)) { throw std::invalid_argument("invalid AMBER 1-4 scale factor"); }
                    Pair14 pr;
                    pr.i    = a;
                    pr.j    = b;
                    pr.scee = 1.0 / se;
                    pr.scnb = 1.0 / sn;
                    topo.pairs14.push_back(pr);
                }
            }
        }
    };
    add_dihedrals(require(blocks, "DIHEDRALS_INC_HYDROGEN"));
    add_dihedrals(require(blocks, "DIHEDRALS_WITHOUT_HYDROGEN"));

    // --- exclusions (1-2/1-3/1-4 are all listed; 1-4 re-added scaled above) ---
    const auto nexcl = as_ints(require(blocks, "NUMBER_EXCLUDED_ATOMS"));
    const auto exlst = as_ints(require(blocks, "EXCLUDED_ATOMS_LIST"));
    if (static_cast<int>(nexcl.size()) != natom) { throw std::invalid_argument("NUMBER_EXCLUDED_ATOMS count"); }
    topo.exclusions.assign(natom, {});
    {
        std::size_t cursor = 0;
        for (int i = 0; i < natom; ++i) {
            const long cnt = nexcl[i];
            if (cnt < 0 || static_cast<std::size_t>(cnt) > exlst.size() - cursor) {
                throw std::invalid_argument("invalid AMBER exclusion list size");
            }
            for (long c = 0; c < cnt; ++c, ++cursor) {
                if (exlst[cursor] < 0 || exlst[cursor] > natom) {
                    throw std::invalid_argument("invalid AMBER exclusion index");
                }
                const int j = static_cast<int>(exlst[cursor]) - 1;  // 1-based; 0 -> placeholder
                if (j >= 0 && j < natom && j != i) {
                    topo.exclusions[i].insert(j);
                    topo.exclusions[j].insert(i);
                }
            }
        }
        if (cursor != exlst.size()) { throw std::invalid_argument("unexpected AMBER exclusion entries"); }
    }

    if (topo.bonds.size() != static_cast<std::size_t>(pointers[2]) + pointers[12] ||
        topo.angles.size() != static_cast<std::size_t>(pointers[4]) + pointers[13] ||
        topo.dihedrals.size() != static_cast<std::size_t>(pointers[6]) + pointers[14] ||
        exlst.size() != static_cast<std::size_t>(pointers[10])) {
        throw std::invalid_argument("AMBER bonded or exclusion count differs from POINTERS");
    }

    // --- molecules: ATOMS_PER_MOLECULE if periodic, else union-find over bonds ---
    const auto* apm = optional_flag(blocks, "ATOMS_PER_MOLECULE");
    if (ifbox > 0 && apm != nullptr) {
        const auto sizes = as_ints(*apm);
        topo.mol_list.reserve(sizes.size());
        int running = 0;
        int mol     = 0;
        for (long s : sizes) {
            if (s < 1 || s > natom - running) { throw std::invalid_argument("invalid ATOMS_PER_MOLECULE"); }
            for (int a = 0; a < s; ++a) { topo.atoms[running + a].mol_id = mol; }
            topo.mol_list.push_back(static_cast<int>(s));
            running += static_cast<int>(s);
            ++mol;
        }
    } else {
        std::vector<int> parent(natom);
        for (int i = 0; i < natom; ++i) { parent[i] = i; }
        for (const auto& b : topo.bonds) { uf_union(parent, b.i, b.j); }
        // Contiguous run-length grouping by component root (AMBER orders atoms so
        // each molecule is contiguous).
        int mol       = -1;
        int prev_root = -2;
        int count     = 0;
        for (int i = 0; i < natom; ++i) {
            const int root = uf_find(parent, i);
            if (root != prev_root) {
                if (count > 0) { topo.mol_list.push_back(count); }
                ++mol;
                prev_root = root;
                count     = 0;
            }
            topo.atoms[i].mol_id = mol;
            ++count;
        }
        if (count > 0) { topo.mol_list.push_back(count); }

        // The contiguous run-length grouping above is only valid if each bonded
        // component is contiguous in atom order (true for tleap/AMBER output).
        // Reject non-contiguous molecules instead of silently splitting one
        // physical molecule into several mol_list entries.
        std::set<int> roots;
        for (int i = 0; i < natom; ++i) { roots.insert(uf_find(parent, i)); }
        if (static_cast<int>(roots.size()) != static_cast<int>(topo.mol_list.size())) {
            throw std::invalid_argument(
                "generalff AMBER reader: bonded atoms are not contiguous per molecule; cannot "
                "derive mol_list (provide a periodic prmtop with ATOMS_PER_MOLECULE).");
        }
    }
    topo.nmol = static_cast<int>(topo.mol_list.size());

    // --- coordinates + box from inpcrd ---
    std::vector<Real> xyz_ang;
    Real              box6[6] = {0, 0, 0, 90, 90, 90};
    bool              has_box = false;
    read_inpcrd(inpcrd_path, natom, xyz_ang, box6, has_box);
    topo.coords.resize(static_cast<std::size_t>(natom) * 3);
    for (std::size_t k = 0; k < topo.coords.size(); ++k) { topo.coords[k] = amber_length(xyz_ang[k]); }
    topo.has_box = has_box;
    if (ifbox > 0 && !has_box) { throw std::invalid_argument("periodic AMBER topology requires inpcrd cell"); }
    if (has_box) { box6_to_tensor_au(box6, topo.box_tensor); }

    std::string err;
    if (!validate_topology(topo, &err)) { throw std::invalid_argument("AMBER topology invalid: " + err); }
    return topo;
}

}  // namespace psiqmd::pimd::generalff
