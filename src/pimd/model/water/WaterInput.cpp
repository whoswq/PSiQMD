#include "WaterInput.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>

namespace psiqmd::pimd::water {
namespace {

std::ifstream open_input(const std::string& path) {
    if (path.empty() || path.find('\0') != std::string::npos) {
        throw std::invalid_argument("invalid water file path");
    }
    std::ifstream stream(path);
    if (!stream) { throw std::invalid_argument("cannot open water file " + path); }
    return stream;
}

std::istringstream row(const std::string& line) {
    std::istringstream stream(line);
    stream.imbue(std::locale::classic());
    return stream;
}

Real length(std::istream& stream, const std::string& path, int line) {
    Real x;
    if (!(stream >> x) || !std::isfinite(x / units::au_2_ang) || (!stream.eof() && !std::isspace(stream.peek()))) {
        throw std::invalid_argument(path + ":" + std::to_string(line) + " expected finite lengths in Angstrom");
    }
    return x / units::au_2_ang;
}

// The parameter file uses Angstrom, kcal/mol and degrees unless the key specifies radians.
bool assign(Parameters& p, const std::string& key, Real x) {
    if (key == "sigma_o" || (p.qtip && key == "sigma_oo")) {
        p.sigma = x;
    } else if (key == "epsilon_o" || (p.qtip && key == "epsilon_oo")) {
        p.epsilon = x;
    } else if (key == "q_h") {
        p.hydrogen = x;
    } else if (key == (p.qtip ? "q_m" : "q_o")) {
        p.negative = x;
    } else if (key == "r0_oh" || (p.qtip && key == "r_eq")) {
        p.r0 = x;
    } else if (key == "theta0_hoh" || (p.qtip && key == "theta_eq_deg")) {
        p.theta0 = x * units::pi / 180;
    } else if (key == "theta0_hoh_rad" || (p.qtip && key == "theta_eq_rad")) {
        p.theta0 = x;
    } else if (key == "k_theta") {
        p.bend = x;
    } else if (key == "alpha" || (p.qtip && key == "alpha_ewald")) {
        p.alpha = x;
    } else if (key == "rcut") {
        p.cutoff = x;
    } else if (key == "skin") {
        p.skin = x;
    } else if (key == "kmax" && x >= 0 && x == std::floor(x) && x <= (std::numeric_limits<int>::max() - 1) / 2) {
        p.kmax = static_cast<int>(x);
    } else if (!p.qtip && key == "k_oh") {
        p.stretch = x;
    } else if (p.qtip && key == "gamma") {
        p.gamma = x;
    } else if (p.qtip && (key == "d_r" || key == "dr")) {
        p.depth = x;
    } else if (p.qtip && key == "alpha_r") {
        p.range = x;
    } else {
        return false;
    }
    return true;
}

void read_overrides(const std::string& path, Parameters& p) {
    auto        stream = open_input(path);
    std::string line;
    int         number = 0;
    while (std::getline(stream, line)) {
        ++number;
        auto        record = row(line.substr(0, line.find_first_of("#!")));
        std::string key, extra;
        if (!(record >> key)) { continue; }
        std::transform(key.begin(), key.end(), key.begin(), [](unsigned char c) { return std::tolower(c); });
        Real x;
        if (!(record >> x) || !std::isfinite(x) || (record >> extra) || !assign(p, key, x)) {
            throw std::invalid_argument(path + ":" + std::to_string(number) + " invalid water parameter " + key);
        }
    }
    if (stream.bad()) { throw std::runtime_error("failed to read water parameters " + path); }
}

void normalize(Parameters& p) {
    constexpr Real a = units::au_2_ang;
    constexpr Real e = units::au_2_kcal_per_mol;
    p.sigma /= a;
    p.r0 /= a;
    p.cutoff /= a;
    p.skin /= a;
    p.epsilon /= e;
    p.bend /= e;
    p.depth /= e;
    p.range *= a;
    p.stretch *= a * a / e;
    p.alpha *= a;
    if (!(p.sigma > 0 && std::isfinite(p.sigma * p.sigma) && p.epsilon >= 0 && p.r0 > 0 && std::isfinite(p.r0) &&
          p.theta0 > 0 && p.theta0 < units::pi && p.bend >= 0 && p.cutoff > 0 && p.cutoff * p.cutoff > 0 &&
          std::isfinite(1024 / p.cutoff) && p.skin >= 0 && std::isfinite((p.cutoff + p.skin) * (p.cutoff + p.skin)) &&
          p.alpha >= 0 && std::isfinite(p.alpha * p.alpha) && p.stretch >= 0 && p.depth >= 0 &&
          (!p.qtip || p.range > 0) && p.gamma >= 0 && p.gamma <= 1)) {
        throw std::invalid_argument("invalid water force constants, geometry or Ewald parameters");
    }
    if (!(std::abs(p.negative + 2 * p.hydrogen) <= 1e-12)) {
        throw std::invalid_argument("water Ewald requires a neutral O/H/H or M/H/H charge set");
    }
}
}  // namespace

InitialConfiguration read_xyz(const std::string& path) {
    auto        stream = open_input(path);
    std::string line, token;
    std::getline(stream, line);
    auto header = row(line);
    int  count;
    if (!(header >> count) || count <= 0 || count % 3 || count > std::numeric_limits<int>::max() / 4 ||
        (header >> token)) {
        throw std::invalid_argument(path + ": expected a positive multiple of three water atoms");
    }
    std::getline(stream, line);
    auto comment = row(line);
    while (comment >> token && token != "BOX=") {}
    if (!comment) { throw std::invalid_argument(path + ": expected BOX= with nine cell entries"); }
    InitialConfiguration result;
    for (int d = 0; d < 9; ++d) { result.cell.push_back(length(comment, path, 2)); }
    for (int i = 0; i < count; ++i) {
        if (!std::getline(stream, line)) { throw std::invalid_argument(path + ": incomplete O/H/H water XYZ"); }
        auto atom = row(line);
        if (!(atom >> token) || token.size() != 1 ||
            std::toupper(static_cast<unsigned char>(token[0])) != (i % 3 ? 'H' : 'O')) {
            throw std::invalid_argument(path + ":" + std::to_string(i + 3) + " expected O/H/H water atom order");
        }
        for (int d = 0; d < 3; ++d) { result.position.push_back(length(atom, path, i + 3)); }
    }
    return result;
}

Parameters read_parameters(input::Json& metadata) {
    const auto type = input::name(metadata.at("type"), "model.type");
    if (type != "spcfw_intramolecular" && type != "water_spcfw" && type != "water_qtip4pf") {
        throw std::invalid_argument("unknown flexible water model " + type);
    }
    // opendf SPCFWParams and QTIP4PFParams defaults in parameter-file units.
    Parameters p{};
    p.intramolecular_only = type == "spcfw_intramolecular";
    p.qtip                = type == "water_qtip4pf";
    p.sigma               = p.qtip ? 3.1589 : 3.165492;
    p.epsilon             = p.qtip ? 0.1852 : 0.1554253;
    p.r0                  = p.qtip ? 0.9419 : 1.012;
    p.theta0              = (p.qtip ? 107.4 : 113.24) * units::pi / 180;
    p.bend                = p.qtip ? 87.85 : 75.90;
    p.hydrogen            = p.qtip ? 0.5564 : 0.41;
    p.negative            = -2 * p.hydrogen;
    p.alpha               = p.qtip ? 0.35 : 0.25;
    p.cutoff              = p.qtip ? 9 : 10;
    p.skin                = 2;
    p.kmax                = p.qtip ? 7 : 6;
    if (p.qtip) {
        p.depth = 116.09;
        p.range = 2.287;
        p.gamma = 0.73612;
    } else {
        p.stretch = 1059.162;
        p.gamma   = 1;
    }
    if (metadata.contains("input_parm")) {
        const auto path = input::name(metadata.at("input_parm"), "model.input_parm");
        if (path != "none") { read_overrides(path, p); }
    }
    normalize(p);
    metadata["r_cutoff"]             = p.cutoff;
    metadata["neighbor_skin"]        = p.skin;
    metadata["ewald_alpha_per_bohr"] = p.alpha;
    metadata["ewald_kmax"]           = p.kmax;
    metadata["water"]                = {
        {"sigma_OO",     p.sigma   },
        {"epsilon_OO",   p.epsilon },
        {"r_eq",         p.r0      },
        {"theta_eq_rad", p.theta0  },
        {"k_theta",      p.bend    },
        {"q_H",          p.hydrogen},
        {"coulomb",      coulomb   }
    };
    auto& fields = metadata["water"];
    if (p.qtip) {
        fields["q_M"]     = p.negative;
        fields["gamma"]   = p.gamma;
        fields["D_r"]     = p.depth;
        fields["alpha_r"] = p.range;
    } else {
        fields["q_O"]  = p.negative;
        fields["k_OH"] = p.stretch;
    }
    return p;
}
}  // namespace psiqmd::pimd::water
