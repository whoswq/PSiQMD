#include "solver/pathintegral/Action.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "core/types/NumericalFailure.h"

namespace psiqmd::pimd::pathintegral {

Array make_links(const Settings& p) {
    if (!p.beads) { throw std::invalid_argument("invalid PIMD bead count"); }
    if (p.action == Action::chin4a && p.beads % 2) { throw std::invalid_argument("chin4a requires even nbead"); }
    Array links(p.beads, 1);
    if (p.action == Action::g4t3v) {
        if (p.beads % 3 || p.basis == Representation::primitive) {
            throw std::invalid_argument("g4t3v requires nbead divisible by three and staging or normal_mode");
        }
        if (!(p.split_t > 0 && p.split_t < .5 && p.split_c >= 0 && p.split_c <= 1 && p.split_v >= 0 &&
              p.split_v <= 1)) {
            throw std::invalid_argument("invalid g4t3v split_t, split_v or split_c");
        }
        if (p.split_t != 1. / 3) {
            for (std::size_t i = 0; i < p.beads; ++i) { links[i] = 3 * (i % 3 == 2 ? 1 - 2 * p.split_t : p.split_t); }
        }
    }
    return links;
}

void prepare_action(const Settings& p, View weights, View coefficients) {
    if (weights.size() != p.beads || coefficients.size() != p.beads) {
        throw std::invalid_argument("expected one action weight and coefficient per bead");
    }
    // Three-node gradient action, Wang et al. CJCP 35, 516 (2022), Eqs. 49-52.
    const Real cross = 1 - 2 * p.split_t;
    const Real outer = 1 - p.split_v;
    const Real kappa = ((2 - 3 * cross) * outer * outer + (3 * cross * cross - 1) * outer + p.split_v * p.split_v) / 24;
    for (std::size_t i = 0; i < p.beads; ++i) {
        weights[i]      = 1;
        coefficients[i] = 0;
        if (p.action == Action::ti) { coefficients[i] = 1. / 24; }
        if (p.action == Action::chin4a) {
            weights[i]      = i % 2 ? 2 * (1 - 2 * p.sc_a) : 4 * p.sc_a;
            coefficients[i] = i % 2 ? (12 * p.sc_a * p.sc_a - 6 * p.sc_a + 1) / 3 : 0;
        }
        if (p.action == Action::g4t3v) {
            weights[i]      = i % 3 ? 1.5 * outer : 3 * p.split_v;
            coefficients[i] = i % 3 ? 13.5 * kappa * (1 - p.split_c) : 27 * kappa * p.split_c;
        }
        if (!std::isfinite(weights[i]) || !std::isfinite(coefficients[i])) {
            throw std::invalid_argument("nonfinite action coefficient");
        }
    }
}

Real spring_energy(const PimdParameters& params, const PimdState& state) {
    const auto& q   = state.q;
    const auto  d   = params.ndof;
    Real        sum = 0;
    if (params.basis == Representation::primitive) {
        // Unwrapped differences retain both incoming links of a two-bead path.
        for (std::size_t i = 0; i < params.beads; ++i) {
            const auto previous = (i + params.beads - 1) % params.beads;
            for (std::size_t j = 0; j < d; ++j) {
                const Real delta = q[i * d + j] - q[previous * d + j];
                sum += params.mass[j] * delta * delta;
            }
        }
        return .5 * params.beads / (params.beta * params.beta) * sum;
    }
    const auto& t = params.transform;
    for (std::size_t i = 1; i < params.beads; ++i) {
        for (std::size_t j = 0; j < d; ++j) {
            const auto k = i * d + j;
            sum += t.mass[k] * t.omega2[i] * q[k] * q[k];
        }
    }
    return .5 * sum;
}

void spring_gradient(const PimdParameters& params, PimdState& state) {
    const auto& q = state.q;
    const auto  d = params.ndof;
    auto&       g = state.work.spring;
    if (params.beads == 1) {
        std::fill(g.begin(), g.end(), 0);
        return;
    }
    if (params.basis == Representation::primitive) {
        const Real factor = params.beads / (params.beta * params.beta);
        for (std::size_t i = 0; i < params.beads; ++i) {
            const auto previous = (i + params.beads - 1) % params.beads;
            const auto next     = (i + 1) % params.beads;
            for (std::size_t j = 0; j < d; ++j) {
                const auto k = i * d + j;
                g[k]         = factor * params.mass[j] * (2 * q[k] - q[next * d + j] - q[previous * d + j]);
            }
        }
        return;
    }
    const auto& t = params.transform;
    for (std::size_t i = 0; i < params.beads; ++i) {
        for (std::size_t j = 0; j < d; ++j) {
            const auto k = i * d + j;
            g[k]         = t.mass[k] * t.omega2[i] * q[k];
        }
    }
}

namespace {
void probe(PimdWorkspace& work, Evaluation& probes, ConstView cell, View gradient) {
    probes.evaluate(work.displaced, cell, {work.scratch_energy, gradient, {}, {}, {}});
}

// Central difference along M^-1 grad(V) at fixed cell. Zero directions contribute no correction.
bool force_gradient(const PimdParameters& p, PimdState& s, Evaluation& probes) {
    auto& work   = s.work;
    bool  active = false;
    for (std::size_t b = 0; b < p.beads; ++b) {
        Real norm2 = 0;
        for (std::size_t d = 0; d < p.ndof; ++d) {
            const Real v = s.gradient[b * p.ndof + d] / p.mass[d];
            norm2 += v * v;
        }
        if (!std::isfinite(norm2)) { throw NumericalFailure("invalid force-gradient direction"); }
        work.scale[b] = p.coefficients[b] != 0 && norm2 >= 1e-60 ? std::sqrt(norm2) : 0;
        active |= work.scale[b] != 0;
    }
    if (!active) { return false; }
    for (int sign : {1, -1}) {
        for (std::size_t i = 0; i < s.q.size(); ++i) {
            const Real norm = work.scale[i / p.ndof];
            work.displaced[i] =
                s.position[i] + (norm ? sign * p.sc_fd_eps * (s.gradient[i] / p.mass[i % p.ndof]) / norm : 0);
        }
        probe(work, probes, s.cell, sign > 0 ? work.plus : work.minus);
    }
    const Real tau = p.beta / p.beads;
    for (std::size_t i = 0; i < s.q.size(); ++i) {
        const auto b = i / p.ndof;
        s.sampling[i] += p.coefficients[b] * tau * tau * work.scale[b] * (work.plus[i] - work.minus[i]) / p.sc_fd_eps;
    }
    return true;
}

// Differentiate the squared gradient with respect to log V under common affine dilation.
// Only the trace is defined by this probe and only the isotropic piston consumes it.
Real volume_correction(const PimdParameters& p, PimdState& s, Evaluation& probes) {
    auto& work = s.work;
    for (int sign : {1, -1}) {
        const Real factor = std::exp(sign * p.sc_fd_eps / 3);
        auto       cell   = matrix3::from_view(s.cell);
        for (auto& h : cell) { h *= factor; }
        for (std::size_t i = 0; i < s.q.size(); ++i) { work.displaced[i] = factor * s.position[i]; }
        probe(work, probes, cell, sign > 0 ? work.plus : work.minus);
    }
    Real diff = 0;
    for (std::size_t i = 0; i < s.q.size(); ++i) {
        const auto b = i / p.ndof;
        if (work.scale[b]) {
            diff += p.coefficients[b] * (work.plus[i] - work.minus[i]) * (work.plus[i] + work.minus[i]) /
                    p.mass[i % p.ndof];
        }
    }
    const Real tau = p.beta / p.beads;
    return tau * tau * diff / (2 * p.sc_fd_eps * p.beads);
}
}  // namespace

void refresh_force(const PimdParameters& p, PimdState& s, Evaluation& primary, Evaluation& probes, Step stage) {
    p.transform.to_beads(s.q, s.position);
    primary.evaluate();

    for (std::size_t i = 0; i < s.q.size(); ++i) { s.sampling[i] = p.weights[i / p.ndof] * s.gradient[i]; }
    const bool corrected = p.action != Action::trotter && force_gradient(p, s, probes);
    if (s.umbrella) { s.umbrella->apply(s.position, s.cell, s.gradient, s.sampling); }
    p.transform.project_gradient(s.sampling, s.integration);

    if (s.npt) {
        auto& n = *s.npt;
        n.virial.fill(0);
        for (std::size_t b = 0; b < p.beads; ++b) {
            for (int k = 0; k < 9; ++k) { n.virial[k] += p.weights[b] * s.virial[9 * b + k] / p.beads; }
        }
        if (corrected) {
            const Real correction = volume_correction(p, s, probes);
            for (int k : {0, 4, 8}) { n.virial[k] += correction; }
        }
        if (s.umbrella) {
            // Only the trace is defined. The reduced piston already subtracts the internal
            // displacement contribution using the biased sampling gradient.
            const Real diagonal = s.umbrella->frame().affine / 3;
            for (int k : {0, 4, 8}) { n.virial[k] += diagonal; }
        }
        n.record_force(s.cell, stage, p.barostat->cutoff_coefficient);
    }
}
}  // namespace psiqmd::pimd::pathintegral
