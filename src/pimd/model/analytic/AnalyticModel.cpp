#include "AnalyticModel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

#include "core/math/constants.h"

namespace psiqmd::pimd {
namespace {
using input::Json;

Real positive(const Json& section, const char* key, Real fallback) {
    if (!section.contains(key)) { return fallback; }
    const Real x = input::number(section.at(key), key);
    if (!(x > 0)) { throw std::invalid_argument(std::string(key) + " must be positive"); }
    return x;
}

/// Immutable settings shared by setup, model validation and file metadata.
struct Definition {
    System system{1, {1}, {}, {}};
    Array  position{0};
    Array  cell;
    Json   metadata;
};

/// Powers begin at x². The fixed coefficients and unit mass follow opendf MD1D.
struct Polynomial {
    static constexpr ModelCapabilities capabilities{2};
    Real                               quadratic = 0;
    Real                               cubic     = 0;
    Real                               quartic   = 0;

    Polynomial(const Json& section, Definition& d) {
        input::fields(section, "model", {"type", "ffflag"});
        const auto flag = section.value("ffflag", "#ho");
        if (flag == "#ho") {
            quadratic = 0.5;
        } else if (flag == "#quartic") {
            quartic = 0.25;
        } else if (flag == "#doublewell") {
            quadratic = -0.5;
            quartic   = 0.25;
        } else if (flag == "#asymmetric_anharmonic") {
            quadratic = 0.5;
            cubic     = 0.1;
            quartic   = 0.01;
        } else {
            throw std::invalid_argument("unsupported md1d ffflag " + flag);
        }
        d.metadata = {
            {"type",   "md1d"},
            {"ffflag", flag  }
        };
    }

    void evaluate(ConfigurationView c, ModelResult out) const {
        const Real x = c.position[0];
        out.energy   = x * (x * (quadratic + x * (cubic + x * quartic)));
        if (!out.gradient.empty()) { out.gradient[0] = x * (2 * quadratic + x * (3 * cubic + x * 4 * quartic)); }
        if (!out.hessian.empty()) { out.hessian[0] = 2 * quadratic + x * (6 * cubic + x * 12 * quartic); }
    }
};

/// U = m omega² (L/2pi)² (1 - cos(2pi x/L)). MD holds L fixed.
struct Cosine {
    static constexpr ModelCapabilities capabilities{1, true, true, true};
    Real                               stiffness;  ///< m omega² in hartree/bohr²

    Cosine(const Json& section, Definition& d) {
        input::fields(section, "model", {"type", "mass", "omega", "box_length"});
        const Real mass  = input::quantity(section.value("mass", Json(1)), "mass", units::Quantity::mass);
        const Real omega = positive(section, "omega", 1);
        const Real length =
            input::quantity(section.value("box_length", Json(1)), "box_length", units::Quantity::length);
        stiffness = mass * omega * omega;
        if (!(std::isfinite(stiffness) && stiffness > 0 && length / units::two_pi > 0)) {
            throw std::invalid_argument("unrepresentable cosine stiffness or box_length");
        }
        d.system.physical_mass = {mass};
        d.cell                 = {length};
        d.metadata             = {
            {"type",       "cosine"},
            {"mass",       mass    },
            {"omega",      omega   },
            {"box_length", length  }
        };
    }

    void evaluate(ConfigurationView c, ModelResult out) const {
        const Real x      = c.position[0];
        const Real length = c.cell[0];
        const Real scale  = length / units::two_pi;
        const Real half   = 0.5 * std::remainder(x, length) / scale;
        const Real s      = std::sin(half);
        const Real g      = stiffness * scale * std::sin(2 * half);
        out.energy        = 2 * stiffness * (scale * s) * (scale * s);
        if (!out.gradient.empty()) { out.gradient[0] = g; }
        // A common strain preserves x/L. Only the explicit derivative uses unwrapped x.
        if (!out.virial.empty()) { out.virial[0] = 2 * out.energy; }
        if (!out.cell_derivative.empty()) { out.cell_derivative[0] = (2 * out.energy - x * g) / length; }
    }
};

/// One Morse well measured from its dissociation limit.
struct Morse {
    Real depth;        ///< Well depth in hartree
    Real range;        ///< Exponential coefficient in bohr^-1
    Real equilibrium;  ///< Equilibrium distance in bohr

    struct Value {
        Real energy;
        Real gradient;
        Real curvature;
    };

    Value at(Real r) const {
        const Real y      = std::exp(-range * (r - equilibrium));
        const Real factor = 2 * depth * range * y;
        return {depth * y * (y - 2), factor * (1 - y), factor * range * (2 * y - 1)};
    }
};

/// A collinear bridge. The mobile variants share the same potential and reference energy.
class Bridge {
   public:
    static constexpr ModelCapabilities capabilities{2};
    Bridge(const Json& section, Definition& d) {
        const auto variant  = section.value("variant", "#fixed_oo_1d");
        const bool fixed    = variant == "#fixed_oo_1d";
        const bool internal = variant == "#mobile_oo_2d";
        if (fixed) {
            input::fields(section, "model",
                          {"type", "variant", "dissociation_eV", "inverse_range_inv_a", "equilibrium_oh_a",
                           "oxygen_distance_a", "mass_mp"});
        } else if (internal || variant == "#three_site_collinear_3dof") {
            input::fields(
                section, "model",
                {"type", "variant", "dissociation_eV", "inverse_range_inv_a", "equilibrium_oh_a", "oo_dissociation_eV",
                 "oo_inverse_range_inv_a", "oo_reference_distance_a", "hydrogen_site_mass_mp", "oxygen_site_mass_mp"});
        } else {
            throw std::invalid_argument("unsupported oho variant " + variant);
        }
        constexpr Real ang    = units::au_2_ang;
        constexpr Real proton = units::proton_mass / units::electron_mass;
        oh_                   = {positive(section, "dissociation_eV", 8.838) / units::au_2_ev,
                                 positive(section, "inverse_range_inv_a", 3.027) * ang,
                                 positive(section, "equilibrium_oh_a", 0.966) / ang};
        d.metadata            = {
            {"type",           "oho"          },
            {"variant",        variant        },
            {"dissociation",   oh_.depth      },
            {"inverse_range",  oh_.range      },
            {"equilibrium_oh", oh_.equilibrium}
        };
        if (fixed) {
            distance_                     = positive(section, "oxygen_distance_a", 2.497) / ang;
            d.metadata["oxygen_distance"] = distance_;
            d.system.physical_mass        = {positive(section, "mass_mp", 2.3) * proton};
        } else {
            oo_                                 = {positive(section, "oo_dissociation_eV", 10.542) / units::au_2_ev,
                                                   positive(section, "oo_inverse_range_inv_a", 0.831) * ang,
                                                   positive(section, "oo_reference_distance_a", 2.917) / ang};
            const Real h                        = positive(section, "hydrogen_site_mass_mp", 2.3) * proton;
            const Real o                        = positive(section, "oxygen_site_mass_mp", 15.879368922) * proton;
            d.metadata["oo_dissociation"]       = oo_.depth;
            d.metadata["oo_inverse_range"]      = oo_.range;
            d.metadata["oo_reference_distance"] = oo_.equilibrium;
            d.metadata["hydrogen_site_mass"]    = h;
            d.metadata["oxygen_site_mass"]      = o;
            if (internal) {
                // xi = 2 x_H - x_L - x_R, R = x_R - x_L after separating the free center of mass.
                d.system.dimension     = 2;
                d.system.physical_mass = {0.25 / (1 / h + 0.5 / o), 0.5 * o};
            } else {
                d.system.physical_mass = {o, h, o};
            }
        }
        d.system.validate();
        const Real r = fixed ? distance_ : minimum_distance();
        const Real x = midpoint(r);
        if (!(std::isfinite(r) && x < r / 2)) { throw std::invalid_argument("invalid OHO minimum geometry"); }
        offset_ = oh_.at(r / 2 + x).energy + oh_.at(r / 2 - x).energy;
        if (fixed) {
            d.position = {x};
        } else {
            offset_ += oo_.at(r).energy;
            if (internal) {
                d.position = {2 * x, r};
            } else {
                const auto& mass = d.system.physical_mass;
                const Real  mid  = -(mass[1] / (2 * mass[0] + mass[1])) * x;
                d.position       = {mid - r / 2, mid + x, mid + r / 2};
            }
        }
        if (!std::isfinite(offset_)) { throw std::invalid_argument("nonfinite OHO offset"); }
        d.metadata["energy_offset"] = offset_;
    }

    void evaluate(ConfigurationView c, ModelResult out) const {
        const auto q     = c.position;
        const auto n     = q.size();
        const Real left  = n == 1 ? distance_ / 2 + q[0] : n == 2 ? (q[1] + q[0]) / 2 : q[1] - q[0];
        const Real right = n == 1 ? distance_ / 2 - q[0] : n == 2 ? (q[1] - q[0]) / 2 : q[2] - q[1];
        if (!(left > 0 && right > 0 && std::isfinite(left + right))) {
            throw std::domain_error("outside O-H-O bridge domain");
        }
        out.energy = -offset_;
        std::fill(out.gradient.begin(), out.gradient.end(), 0);
        std::fill(out.hessian.begin(), out.hessian.end(), 0);
        // Each distance is linear in q. Its Hessian contribution is V'' times J^T J.
        if (n == 1) {
            add(out, n, oh_.at(left), {1});
            add(out, n, oh_.at(right), {-1});
        } else if (n == 2) {
            add(out, n, oh_.at(left), {0.5, 0.5});
            add(out, n, oh_.at(right), {-0.5, 0.5});
            add(out, n, oo_.at(q[1]), {0, 1});
        } else {
            add(out, n, oh_.at(left), {-1, 1, 0});
            add(out, n, oh_.at(right), {0, -1, 1});
            add(out, n, oo_.at(q[2] - q[0]), {-1, 0, 1});
        }
    }

   private:
    static void add(ModelResult out, std::size_t n, Morse::Value value, const std::array<Real, 3>& j) {
        out.energy += value.energy;
        for (std::size_t a = 0; a < n; ++a) {
            if (!out.gradient.empty()) { out.gradient[a] += j[a] * value.gradient; }
            if (!out.hessian.empty()) {
                for (std::size_t b = 0; b < n; ++b) { out.hessian[a * n + b] += j[a] * j[b] * value.curvature; }
            }
        }
    }

    // Positive branch of acosh(exp(t))/a with no overflow at large t.
    Real midpoint(Real r) const {
        const Real t = oh_.range * (r / 2 - oh_.equilibrium) - std::log(2.);
        if (t <= 0) { return 0; }
        return (t + std::log1p(std::sqrt(-std::expm1(-2 * t)))) / oh_.range;
    }

    Real relaxed(Real r) const {
        const Real x = midpoint(r);
        return oh_.at(r / 2 + x).energy + oh_.at(r / 2 - x).energy + oo_.at(r).energy;
    }

    // Use the bounded relaxed search of opendf, then solve the stationary equation with
    // curvature along the relaxed branch. For x=0 the mixed derivative vanishes.
    Real minimum_distance() const {
        const Real lower = std::max(1.5 / units::au_2_ang, 1.5 * oh_.equilibrium);
        const Real upper = oo_.equilibrium + 4 / oo_.range;
        if (!(lower < upper && std::isfinite(upper))) { throw std::invalid_argument("invalid OHO search interval"); }
        constexpr Real phi = 0.6180339887498948482;
        Real           lo  = lower;
        Real           hi  = upper;
        for (int k = 0; k < 512 && hi - lo > 1e-13 / units::au_2_ang; ++k) {
            const Real a = hi - phi * (hi - lo);
            const Real b = lo + phi * (hi - lo);
            if (relaxed(a) < relaxed(b)) {
                hi = b;
            } else {
                lo = a;
            }
        }
        Real r = (lo + hi) / 2;
        for (int k = 0; k < 16; ++k) {
            const Real x   = midpoint(r);
            const auto a   = oh_.at(r / 2 + x);
            const auto b   = oh_.at(r / 2 - x);
            const auto c   = oo_.at(r);
            const Real g   = (a.gradient + b.gradient) / 2 + c.gradient;
            const Real sum = a.curvature + b.curvature;
            const Real h   = c.curvature + (x == 0 ? sum / 4 : a.curvature * b.curvature / sum);
            if (!(h > 0 && std::isfinite(h))) { break; }
            if (std::abs(g) < 1e-14) { return r; }
            r -= g / h;
            if (!(r >= lower && r <= upper)) { break; }
        }
        throw std::invalid_argument("OHO minimum search failed");
    }

    Morse oh_{};
    Morse oo_{};
    Real  distance_ = 0;  ///< Fixed O-O distance, bohr
    Real  offset_;        ///< Reference energy at the positive minimum, hartree
};

/// Bind one coordinate system and its mass convention to a stateless analytic kernel.
template <class Kernel>
class AnalyticModel final : public AbstractModel {
   public:
    explicit AnalyticModel(const Json& section) : kernel_(section, definition_) {}
    ModelCapabilities capabilities() const override { return Kernel::capabilities; }
    Json              parameters() const override { return definition_.metadata; }
    System            default_system() const override { return definition_.system; }
    Array             reference_position() const override { return definition_.position; }
    Array             reference_cell() const override { return definition_.cell; }
    void              validate_layout(const EvaluationLayout& layout) const override {
        if (layout.dimension != definition_.system.dimension || layout.ndof != definition_.position.size() ||
            layout.has_cell != Kernel::capabilities.explicit_cell) {
            throw std::invalid_argument("analytic model layout mismatch");
        }
    }
    void validate_system(const System& system) const override {
        system.validate();
        if (system.dimension != definition_.system.dimension ||
            system.physical_mass != definition_.system.physical_mass || !system.bonds.empty() ||
            !system.atom_types.empty()) {
            throw std::invalid_argument("analytic model requires its configured masses and coordinate layout");
        }
    }
    void validate_cell(ConstView cell) const override {
        if constexpr (Kernel::capabilities.explicit_cell) {
            if (cell.size() != 1 || !(cell[0] > 0 && std::isfinite(cell[0]))) {
                throw std::invalid_argument("expected positive 1D cell");
            }
        } else if (!cell.empty()) {
            throw std::invalid_argument("analytic model is isolated");
        }
    }
    void evaluate(ConfigurationView c, ModelResult out) override {
        constexpr auto caps = Kernel::capabilities;
        const auto     n    = definition_.position.size();
        if (c.position.size() != n || (!out.gradient.empty() && out.gradient.size() != n) ||
            (!out.hessian.empty() && (caps.max_derivative_order < 2 || out.hessian.size() != n * n)) ||
            (!out.virial.empty() && (!caps.virial || out.virial.size() != 1)) ||
            (!out.cell_derivative.empty() && (!caps.cell_derivative || out.cell_derivative.size() != 1))) {
            throw std::invalid_argument("unsupported analytic model input or derivative shape");
        }
        validate_cell(c.cell);
        kernel_.evaluate(c, out);
        if (!std::isfinite(out.energy)) { throw std::domain_error("nonfinite analytic energy"); }
        for (ConstView field : {out.gradient, out.hessian, out.virial, out.cell_derivative}) {
            for (Real v : field) {
                if (!std::isfinite(v)) { throw std::domain_error("nonfinite analytic derivative"); }
            }
        }
    }

   private:
    Definition definition_;
    Kernel     kernel_;
};
}  // namespace

std::unique_ptr<AbstractModel> create_analytic_model(const Json& section) {
    const auto type = input::name(section.at("type"), "model.type");
    if (type == "md1d") { return std::make_unique<AnalyticModel<Polynomial>>(section); }
    if (type == "cosine") { return std::make_unique<AnalyticModel<Cosine>>(section); }
    if (type == "oho") { return std::make_unique<AnalyticModel<Bridge>>(section); }
    throw std::invalid_argument("unknown analytic model.type " + type);
}
}  // namespace psiqmd::pimd
