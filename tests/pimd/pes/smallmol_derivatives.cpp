// Adapted from opendf d26e2b6e unitests/test_models/test_smallmol_output_contract.cpp
#include <memory>
#include <vector>

#include "reference.h"


extern "C" {
void h2opot_ccall(double*, double*, double*, double*, int*);
void h2o2_pot_cart_ccall(double*, double*, double*, double*, int*);
void nh3_pot_cart_ccall(double*, double*, double*, double*, int*);
void ch2o_pot_cart_ccall(double*, double*, double*, double*, int*);
void ch4_pot_cart_ccall(double*, double*, double*, double*, int*);
void h5o2_pot_cart_ccall(double*, double*, double*, double*, int*);
}

namespace {
using RawPes              = void (*)(double*, double*, double*, double*, int*);
constexpr double sentinel = 12345.25;
// Differentiate in bohr at a step distinct from either backend's Hessian step.
// Use flag 0 for energy differences to test the force-free path independently.
template <std::size_t N>
void check_cartesian_derivatives(RawPes pes, bool position_first, std::array<double, N> r) {
    std::array<double, N>     g{}, gp{}, gm{};
    std::array<double, N * N> h{};
    double                    energy, ep, em, unused_g = sentinel, unused = sentinel;
    auto                      evaluate = [&](int order, auto& position, double& v, double* grad, double* hess) {
        if (position_first) {
            pes(position.data(), &v, grad, hess, &order);
        } else {
            pes(&v, grad, hess, position.data(), &order);
        }
    };
    evaluate(2, r, energy, g.data(), h.data());
    evaluate(1, r, ep, gp.data(), &unused);
    evaluate(0, r, em, &unused_g, &unused);
    near(ep, energy, 1e-13, "ep");
    near(em, energy, 1e-13, "em");
    for (std::size_t i = 0; i < N; ++i) { near(gp[i], g[i], 1e-12, "gp[i]"); }

    for (double step : {5e-5, 2e-5}) {
        for (std::size_t j = 0; j < N; ++j) {
            auto plus = r, minus = r;
            plus[j] += step;
            minus[j] -= step;
            evaluate(0, plus, ep, &unused_g, &unused);
            evaluate(0, minus, em, &unused_g, &unused);
            near(g[j], (ep - em) / (2 * step), 1e-8, "g[j]");
            evaluate(1, plus, ep, gp.data(), &unused);
            evaluate(1, minus, em, gm.data(), &unused);
            for (std::size_t i = 0; i < N; ++i) {
                near(h[i + N * j], (gp[i] - gm[i]) / (2 * step), 1e-7, "h[i + N * j]");
            }
        }
    }
}

// Exact tetrahedral symmetry makes several SP2001 polynomial factors vanish.
void tetrahedral_hessian_matches_cartesian_gradient_differences() {
    check_cartesian_derivatives<15>(
        ch4_pot_cart_ccall, false,
        {0, 0, 0, 1.19, 1.19, 1.19, 1.19, -1.19, -1.19, -1.19, 1.19, -1.19, -1.19, -1.19, 1.19});
}

void distorted_geometry_matchessp2001_and_cartesian_differences() {
    std::array<double, 15> r{0.05, 0.04, 0, 1.25, 1.19, 1.2, 1.1, -1.29, -1.18, -1.13, 1.17, -1.21, -1.27, -1.19, 1.22};
    int                    flag = 0;
    double                 energy, unused_g, unused_h;
    ch4_pot_cart_ccall(&energy, &unused_g, &unused_h, r.data(), &flag);
    // Reference from the direct product of each SP2001 monomial (Hartree).
    near(energy, 0.0031914523893443103, 1e-13, "energy");
    check_cartesian_derivatives(ch4_pot_cart_ccall, false, r);
}

void planar_and_distorted_cartesian_derivatives() {
    check_cartesian_derivatives<12>(
        ch2o_pot_cart_ccall, true,
        {-1.13630895, 0, 0, 1.13829676, 0, 0, 2.23597444, 1.77170056, 0, 2.23597444, -1.77170056, 0});
    std::array<double, 12> r{-1.12, 0.04, 0.02, 1.15, -0.03, 0.01, 2.22, 1.79, 0.19, 2.26, -1.73, 0.34};
    check_cartesian_derivatives(ch2o_pot_cart_ccall, true, r);
    int                     flag = 2;
    double                  energy, swapped_energy, unused;
    std::array<double, 12>  g, swapped_g;
    std::array<double, 144> h;
    ch2o_pot_cart_ccall(r.data(), &energy, g.data(), h.data(), &flag);
    // Direct six-axis energy sum with H exchange, differentiated in bohr
    // at 55 decimal digits (central energy differences, step 1e-12 bohr).
    near(energy, 0.0034023208790271643, 1e-13, "energy");
    near(g[0], 0.004731061350142779, 1e-12, "g[0]");
    near(h[0], 0.8795047254339338, 1e-9, "h[0]");
    near(h[8 + 12 * 11], 0.018982059813663316, 1e-9, "h[8 + 12 * 11]");

    flag = 1;
    std::swap_ranges(r.begin() + 6, r.begin() + 9, r.begin() + 9);
    std::swap_ranges(g.begin() + 6, g.begin() + 9, g.begin() + 9);
    ch2o_pot_cart_ccall(r.data(), &swapped_energy, swapped_g.data(), &unused, &flag);
    near(energy, swapped_energy, 1e-13, "energy");
    for (std::size_t i = 0; i < g.size(); ++i) { near(g[i], swapped_g[i], 1e-12, "g[i]"); }
}

void cartesian_hessian_uses_bohr_for_both_derivatives() {
    std::array<double, 12> r{1.79, -0.113, 1.783, 0.0381, 0.172, 1.365, 0.176, 0.042, -1.373, -0.108, 1.793, -1.787};
    check_cartesian_derivatives(h2o2_pot_cart_ccall, true, r);
    int                     flag = 2;
    double                  energy;
    std::array<double, 12>  g;
    std::array<double, 144> h;
    h2o2_pot_cart_ccall(r.data(), &energy, g.data(), h.data(), &flag);
    // Direct 152-term energy sum with cos(n*phi), same high-precision
    // energy differences as for CH2O. Hessian entries are in Ha/bohr^2.
    near(h[0], 0.4757400724909903, 1e-9, "h[0]");
    near(h[8 + 12 * 11], -0.05089873691510209, 1e-9, "h[8 + 12 * 11]");
}

void unit_conversion_preserves_input_coordinates() {
    const std::array<double, 12> input{
        {1.79, -0.113, 1.783, 0.0381, 0.172, 1.365, 0.176, 0.042, -1.373, -0.108, 1.793, -1.787}
    };
    std::array<double, 12>  g{};
    std::array<double, 144> h{};
    for (int flag : {0, 1, 2}) {
        auto   r = input;
        double energy;
        h2o2_pot_cart_ccall(r.data(), &energy, g.data(), h.data(), &flag);
        check(r == input, "r");
    }
}

void requested_derivatives_match_finite_differences() {
    std::array<double, 9> r{
        {1.81, 0.05, 0.02, 0.0, 0.0, 0.0, -0.45, 1.72, 0.10}
    };
    std::array<double, 9>  g{};
    std::array<double, 81> h{};
    double                 energy = 0.0;
    int                    flag   = 2;
    h2opot_ccall(&energy, g.data(), h.data(), r.data(), &flag);
    check(std::isfinite(energy), "std::isfinite(energy)");
    for (double step : {2e-4, 1e-4, 5e-5}) {
        for (int j = 0; j < 9; ++j) {
            auto plus = r, minus = r;
            plus[j] += step;
            minus[j] -= step;
            std::array<double, 9> gp{}, gm{};
            double                ep = 0.0, em = 0.0, unused_h = sentinel;
            flag = 1;
            h2opot_ccall(&ep, gp.data(), &unused_h, plus.data(), &flag);
            h2opot_ccall(&em, gm.data(), &unused_h, minus.data(), &flag);
            check(unused_h == sentinel, "unused_h");
            near((ep - em) / (2 * step), g[j], 1e-7, "(ep - em) / (2 * step)");  // Ha/bohr
            for (int i = 0; i < 9; ++i) {
                check(std::isfinite(h[i + 9 * j]), "std::isfinite(h[i + 9 * j])");
                near((gp[i] - gm[i]) / (2 * step), h[i + 9 * j], 1e-6, "(gp[i] - gm[i]) / (2 * step)");  // Ha/bohr^2
            }
        }
    }
}
}  // namespace

int main() {
    tetrahedral_hessian_matches_cartesian_gradient_differences();
    distorted_geometry_matchessp2001_and_cartesian_differences();
    planar_and_distorted_cartesian_derivatives();
    cartesian_hessian_uses_bohr_for_both_derivatives();
    unit_conversion_preserves_input_coordinates();
    requested_derivatives_match_finite_differences();
}
