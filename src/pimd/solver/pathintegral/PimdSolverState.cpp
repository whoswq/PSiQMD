#include "solver/pathintegral/PimdSolverState.h"

#include <cmath>
#include <utility>

#include "solver/pathintegral/Action.h"
#include "solver/pathintegral/PimdNptIntegrator.h"
#include "solver/pathintegral/PimdNvtIntegrator.h"

namespace psiqmd::pimd::pathintegral {

namespace {
Array validated_links(const Settings& p) {
    if (p.barostat && p.basis == Representation::primitive) {
        throw std::invalid_argument("NPT requires staging or normal_mode");
    }
    if (p.barostat && p.barostat->mode != CellMode::Isotropic && p.action != Action::trotter) {
        throw std::invalid_argument("flexible NPT requires trotter");
    }
    if (p.ppi != Ppi::off && p.action != Action::trotter) { throw std::invalid_argument("PPI requires trotter"); }
    if (p.ppi == Ppi::free_energy && p.barostat && p.barostat->mode != CellMode::Isotropic) {
        throw std::invalid_argument("flexible NPT does not support free_energy");
    }
    if (p.umbrella && (p.action != Action::trotter || p.ppi != Ppi::free_energy)) {
        throw std::invalid_argument("umbrella requires trotter and explicit ppi_estimator_mode free_energy");
    }
    return make_links(p);
}
}  // namespace

PimdParameters::PimdParameters(Settings settings, ConstView masses)
    : Settings(std::move(settings)),
      mass(masses),
      ndof(mass.size()),
      beta(1 / thermostat.temperature),
      half_dt(dt / 2),
      links(validated_links(*this)),
      weights(beads),
      coefficients(beads),
      transform(basis, scaled, links, mass, beta) {
    if (!(dt > 0 && std::isfinite(dt))) { throw std::invalid_argument("invalid PIMD dt"); }
    Real fraction;
    if (barostat) {
        validate_barostat(*barostat, mass, thermostat);
        npt_split = &select_npt_split(integrator);
        fraction  = npt_split->particle_fraction;
        piston_bath.emplace(Array(barostat->mode == CellMode::Isotropic ? 1 : 9, barostat->mass),
                            dt * npt_split->piston_fraction, barostat->thermostat);
    } else {
        nvt_split = &select_nvt_split(integrator);
        fraction  = nvt_split->particle_fraction;
    }

    prepare_action(*this, weights, coefficients);
    baths.reserve(beads);
    for (std::size_t i = 0; i < beads; ++i) {
        auto bath = thermostat;
        if (i) {
            bath.gamma =
                basis == Representation::primitive ? std::sqrt(Real(beads)) / beta : std::sqrt(transform.omega2[i]);
        }
        baths.emplace_back(ConstView(transform.mass).subspan(i * ndof, ndof), dt * fraction, bath);
    }
}

PimdState::PimdState(const PimdParameters& params)
    : PathIntegralState(params.beads, params.ndof),
      position(q.size()),
      energy(params.beads),
      gradient(q.size()),
      virial(params.barostat ? checked_product(params.beads, 9) : 0),
      sampling(q.size()),
      integration(q.size()),
      work(params) {
    if (params.barostat) { npt.emplace(params.barostat->mode); }
    if (params.umbrella) { umbrella.emplace(*params.umbrella, params.beads, params.beta, params.mass); }
}

PimdWorkspace::PimdWorkspace(const PimdParameters& params)
    : spring(params.transform.mass.size()), centroid(params.ndof) {
    if (params.barostat || params.basis == Representation::primitive) { q.resize(spring.size()); }
    if (params.basis == Representation::primitive) { p.resize(spring.size()); }
    if (params.action != Action::trotter || params.ppi == Ppi::full) {
        displaced.resize(spring.size());
        plus.resize(spring.size());
        minus.resize(spring.size());
        scratch_energy.resize(params.beads);
        scale.resize(params.beads);
    }
}
}  // namespace psiqmd::pimd::pathintegral
