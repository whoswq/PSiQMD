#include "solver/pathintegral/Estimator.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "core/types/NumericalFailure.h"
#include "solver/pathintegral/Action.h"

namespace psiqmd::pimd::pathintegral {

EstimatorFields estimator_fields(const PimdParameters& params) {
    constexpr std::array<const char*, 4> ppi_fields = {"force_contraction", "force_contraction_drv",
                                                       "force_contraction_hess", "hess_contraction"};
    constexpr std::array<const char*, 4> sc_fields  = {"sc_grad_energy", "sc_grad_virial", "sc_grad_hess_contraction",
                                                       "sc_hess_contraction"};

    EstimatorFields fields{};
    const auto      extra = std::copy(energies.begin(), energies.end(), fields.begin());
    if (params.action != Action::trotter) {
        std::copy(sc_fields.begin(), sc_fields.end(), extra);
    } else if (params.ppi == Ppi::full) {
        std::copy(ppi_fields.begin(), ppi_fields.end(), extra);
    } else if (params.ppi == Ppi::free_energy) {
        *extra = ppi_fields.front();
    }
    return fields;
}

namespace {
void measure_energies(const PimdParameters& p, const PimdState& s, PimdWorkspace& work, Sample& out) {
    std::fill(work.centroid.begin(), work.centroid.end(), 0);
    for (std::size_t i = 0; i < s.q.size(); ++i) { work.centroid[i % p.ndof] += s.position[i] / p.beads; }

    for (std::size_t b = 0; b < p.beads; ++b) { out[0] += p.weights[b] * s.energy[b] / p.beads; }
    out[1] = .5 * p.ndof * p.beads / p.beta - spring_energy(p, s);
    out[2] = .5 * p.ndof / p.beta;
    for (std::size_t i = 0; i < s.q.size(); ++i) {
        out[2] += .5 * (s.position[i] - work.centroid[i % p.ndof]) * s.sampling[i] / p.beads;
        out[3] += .5 * s.p[i] * s.p[i] / p.transform.mass[i];
    }
}

// Preserve opendf's current-cell probes, including splits whose retained center
// gradient predates the last cell change. Never refresh the propagation record here.
void displaced_pair(const PimdParameters& p, const PimdState& s, PimdWorkspace& work, Evaluation& measurements,
                    Real eps) {
    for (int sign : {1, -1}) {
        for (std::size_t i = 0; i < s.q.size(); ++i) {
            const Real delta  = s.position[i] - work.centroid[i % p.ndof];
            work.displaced[i] = s.position[i] + sign * eps * delta / work.scale[i / p.ndof];
        }
        measurements.evaluate(work.displaced, s.cell,
                              {work.scratch_energy, sign > 0 ? work.plus : work.minus, {}, {}, {}});
    }
}

// See the measurement equations in doc_develop/theory/pathintegral.md.
// Slots 4-7 hold the squared-gradient term, first and second contractions and the Hessian contraction.
void contractions(const PimdParameters& p, const PimdState& s, PimdWorkspace& work, Evaluation& measurements,
                  Sample& out) {
    const bool high      = p.action != Action::trotter;
    const Real tau       = p.beta / p.beads;
    const Real prefactor = tau * tau * tau / 24;
    for (std::size_t i = 0; i < s.q.size(); ++i) {
        const auto b      = i / p.ndof;
        const Real factor = high ? 3 * p.coefficients[b] * tau * tau / p.beads : prefactor;
        out[4] += factor * s.gradient[i] * s.gradient[i] / p.mass[i % p.ndof];
    }
    if (!high && p.ppi != Ppi::full) { return; }
    for (std::size_t b = 0; b < p.beads; ++b) {
        Real norm2 = 0;
        for (std::size_t d = 0; d < p.ndof; ++d) {
            const Real u = s.position[b * p.ndof + d] - work.centroid[d];
            norm2 += u * u;
        }
        work.scale[b] = 1e-3 + std::sqrt(norm2);
    }

    displaced_pair(p, s, work, measurements, p.fd_eps1st);
    for (std::size_t i = 0; i < s.q.size(); ++i) {
        const auto b  = i / p.ndof;
        const auto d  = i % p.ndof;
        const Real hd = (work.plus[i] - work.minus[i]) * work.scale[b] / (2 * p.fd_eps1st);
        out[7] += p.weights[b] * (s.position[i] - work.centroid[d]) * hd / p.beads;
        const Real factor = high ? p.coefficients[b] * s.gradient[i] : prefactor * (work.plus[i] + work.minus[i]);
        out[5] += factor * hd / p.mass[d];
    }

    if (high && p.beads == 1) { return; }
    displaced_pair(p, s, work, measurements, p.fd_eps2nd);
    for (std::size_t i = 0; i < s.q.size(); ++i) {
        const auto b      = i / p.ndof;
        const Real factor = high ? p.coefficients[b] : prefactor;
        const Real scale  = work.scale[b] / p.fd_eps2nd;
        out[6] += factor *
                  (work.plus[i] * work.plus[i] + work.minus[i] * work.minus[i] - 2 * s.gradient[i] * s.gradient[i]) *
                  scale * scale / p.mass[i % p.ndof];
    }
}
}  // namespace

Sample estimate(const PimdParameters& params, PimdState& state, Evaluation& measurements) {
    Sample out{};
    measure_energies(params, state, state.work, out);
    if (params.action != Action::trotter || params.ppi != Ppi::off) {
        contractions(params, state, state.work, measurements, out);
    }

    for (Real value : out) {
        if (!std::isfinite(value)) { throw NumericalFailure("nonfinite PIMD estimator"); }
    }
    return out;
}
}  // namespace psiqmd::pimd::pathintegral
