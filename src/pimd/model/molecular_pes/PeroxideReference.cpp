#include "PeroxideReference.h"

#include <algorithm>
#include <cmath>

#include "core/math/constants.h"
#include "model/generalff/bonded_kernels.h"

namespace psiqmd::pimd {
namespace {
// opendf molecular_pes/h2o2/harmonic_reference.h. The lengths in the fit are in Angstrom.
constexpr Real oh    = .962755 / units::au_2_ang;
constexpr Real oo    = 1.456199 / units::au_2_ang;
constexpr Real coh   = .86097723;
constexpr Real coo   = 1.08154998;
constexpr Real bend  = 2 * .11016112;
constexpr Real angle = 100.9059 * units::pi / 180;
}  // namespace

input::Json PeroxideReference::parameters() const {
    return {
        {"type",  "h2o2_kch"},
        {"roh",   oh        },
        {"roo",   oo        },
        {"coh",   coh       },
        {"coo",   coo       },
        {"ka",    bend      },
        {"theta", angle     }
    };
}

void PeroxideReference::validate_system(const System& system) const {
    system.validate();
    if (system.dimension != 3 || system.atom_types != default_system().atom_types) {
        throw std::invalid_argument("h2o2_kch requires H/O/O/H in three dimensions");
    }
}

void PeroxideReference::validate_layout(const EvaluationLayout& layout) const {
    if (layout.ndof != 12 || layout.dimension != 3 || layout.has_cell) {
        throw std::invalid_argument("h2o2_kch requires one isolated peroxide molecule");
    }
}

void PeroxideReference::evaluate(ConfigurationView configuration, ModelResult result) {
    const auto r = configuration.position;
    validate_layout({r.size(), 3, !configuration.cell.empty(), {}});
    auto g = result.gradient;
    if ((!g.empty() && g.size() != 12) || !result.virial.empty() || !result.cell_derivative.empty() ||
        !result.hessian.empty()) {
        throw std::invalid_argument("h2o2_kch supports only energy and a 12-component gradient");
    }
    const auto delta = [r](int i, int j) {
        return Vector3{r[3 * i] - r[3 * j], r[3 * i + 1] - r[3 * j + 1], r[3 * i + 2] - r[3 * j + 2]};
    };
    Real energy = 0;
    std::fill(g.begin(), g.end(), 0);
    for (int i = 0; i < 3; ++i) {
        const auto d      = delta(i, i + 1);
        const Real length = vector3::norm(d);
        if (!(length >= 1e-12 && std::isfinite(length))) throw std::domain_error("undefined peroxide stretch");
        const Real c         = i == 1 ? coo : coh;
        const Real reference = i == 1 ? oo : oh;
        const Real u         = (length - reference) / length;
        energy += c * u * u;
        if (g.empty()) continue;
        const Real scale = 2 * c * u * reference / (length * length * length);
        for (int j = 0; j < 3; ++j) {
            g[3 * i + j] += scale * d[j];
            g[3 * (i + 1) + j] -= scale * d[j];
        }
    }
    for (int i = 0; i < 2; ++i) {
        generalff::AngleTerm term{};
        term.i            = i;
        term.j            = i + 1;
        term.k            = i + 2;
        term.k_theta      = bend;
        term.theta0       = angle;
        const auto a      = delta(term.i, term.j);
        const auto b      = delta(term.k, term.j);
        const Real ra     = vector3::norm(a);
        const Real rb     = vector3::norm(b);
        const Real cosine = vector3::dot(a, b) / (ra * rb);
        if (!(1 - cosine * cosine > generalff::bonded::angle_sin_squared_floor)) {
            throw std::domain_error("undefined peroxide bend");
        }
        generalff::bonded::accumulate_angle(term, energy, g.empty() ? nullptr : g.data(), nullptr, delta, a, b, ra, rb,
                                            cosine);
    }
    result.energy = energy;
}
}  // namespace psiqmd::pimd
