// One-bead reference for opendf b82a6df5, solvers/solvers_statistics/npt/nptpimd_dynamics.cpp.
// Keep event order, wrapping, thermal draws and force lifetimes independent of the MD kernels.
#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "../check.h"
#include "TestEvaluation.h"
#include "solver/md/MdNptIntegrator.h"

namespace {
using namespace psiqmd::pimd;
using Wide   = long double;
using Triple = std::array<Wide, 3>;
using Tensor = std::array<Wide, 9>;  // Row-major, cell vectors in columns
using Values = std::vector<Wide>;

constexpr auto A  = NptEvent::Drift;
constexpr auto B  = NptEvent::Kick;
constexpr auto C  = NptEvent::Cell;
constexpr auto D  = NptEvent::Piston;
constexpr auto F  = NptEvent::Force;
constexpr auto O  = NptEvent::ParticleBath;
constexpr auto Ov = NptEvent::PistonBath;
constexpr auto M  = NptEvent::MomentumScale;
constexpr auto R  = NptEvent::PositionScale;
constexpr auto K  = NptEvent::FixedKick;
constexpr auto X  = NptEvent::FixedDrift;

// Ordered legacy calls after removing the zero one-bead spring kicks.
struct Split {
    std::string           method;
    std::vector<NptEvent> events;
};

const Split splits[] = {
    {"OABCD",           {D, B, C, A, O, Ov, A, C, F, B, D}                },
    {"OACDB",           {B, D, C, A, O, Ov, A, C, F, D, B}                },
    {"OCDAB",           {B, A, F, D, C, O, Ov, C, D, A, F, B}             },
    {"ODABC",           {C, B, A, F, D, O, Ov, D, A, F, B, C}             },
    {"OADBC",           {C, B, D, A, O, Ov, A, F, D, B, C}                },
    {"OABDC",           {C, D, B, A, O, Ov, A, F, B, D, C}                },
    {"GROMACS_vv",      {Ov, O, D, C, B, A, F, B, C, D, O, Ov}            },
    {"GROMACS_vv_avek", {Ov, D, B, O, C, A, C, F, O, B, D, Ov}            },
    {"U_Middle",        {K, M, D, C, R, Ov, X, O, X, Ov, C, R, F, D, M, K}},
};

constexpr Real          dt          = 0.13;
constexpr Real          temperature = 0.6;    // k_B T in hartree
constexpr Real          external    = 0.057;  // Pressure in hartree / bohr^3
constexpr Real          inertia     = 8;      // W in electron masses times bohr^2
constexpr LangevinInput particles{temperature, 0.51, 2};
constexpr LangevinInput piston{temperature, 1.23, 3};
const Array             masses{1.3, 1.3, 1.3, 2.25, 2.25, 2.25};  // [2,3] electron masses, xyz contiguous

void near(Wide actual, Wide expected, const char* field) {
    if (!(std::abs(actual - expected) <= 1e-12L * (1 + std::abs(expected)))) {
        std::cerr.precision(18);
        std::cerr << field << " actual " << actual << " expected " << expected << '\n';
        throw std::runtime_error("NPT reference mismatch");
    }
}

template <class Range>
void compare(ConstView actual, const Range& expected, const char* field) {
    check(actual.size() == expected.size(), field);
    for (std::size_t i = 0; i < actual.size(); ++i) { near(actual[i], expected[i], field); }
}

Triple column(const Tensor& h, int j) { return {h[j], h[3 + j], h[6 + j]}; }

Wide triple_product(Triple a, Triple b, Triple c) {
    return a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
}

Wide volume(const Tensor& h) { return triple_product(column(h, 0), column(h, 1), column(h, 2)); }

Triple apply_matrix(const Tensor& h, Triple v) {
    Triple result{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) { result[i] += h[3 * i + j] * v[j]; }
    }
    return result;
}

// Cramer's rule for the centered primitive cell in models/forcefieldbase.cpp::wrap_box.
Triple wrap(const Tensor& h, Triple q) {
    Triple fractional{};
    for (int i = 0; i < 3; ++i) {
        const Wide s  = triple_product(q, column(h, (i + 1) % 3), column(h, (i + 2) % 3)) / volume(h);
        fractional[i] = s - std::round(s);
    }
    return apply_matrix(h, fractional);
}

// Taylor coefficients of x' = L x + b. Evaluate the action on each vector directly.
// Bound the first omitted term for these small probes without inverting L or diagonalizing it.
Triple evolve(const Tensor& rate, Wide t, Triple x, Triple source = {}) {
    Triple term = apply_matrix(rate, x);
    for (int i = 0; i < 3; ++i) { term[i] = t * (term[i] + source[i]); }
    for (int k = 1; k <= 24; ++k) {
        for (int i = 0; i < 3; ++i) { x[i] += term[i]; }
        term = apply_matrix(rate, term);
        for (auto& value : term) { value *= t / (k + 1); }
    }
    for (auto value : term) { check(std::abs(value) < 1e-25L, "reference Taylor truncation"); }
    return x;
}

// Test-only local polynomial on the supplied representative. Unequal curvatures yield
// a nonsymmetric D, exposing index swaps and accidental projection of the physical pressure.
template <class Vector, class Matrix, class Virial>
Wide probe(const Vector& q, const Matrix& h, Vector& gradient, Virial& virial) {
    Wide energy = 0;
    virial.fill(0);
    for (int i = 0; i < 6; ++i) {
        gradient[i] = (i + 1) * q[i] / 16;
        energy += q[i] * gradient[i] / 2;
        for (int j = 0; j < 3; ++j) { virial[3 * (i % 3) + j] += gradient[i] * q[3 * (i / 3) + j]; }
    }
    for (int i = 0; i < 9; ++i) {
        energy += h[i] * h[i] / 64;
        for (int j = 0; j < 3; ++j) { virial[3 * (i / 3) + j] += h[i] * h[3 * j + i % 3] / 32; }
    }
    return energy;
}

// An independent extended state, in atomic units. Initial conditions straddle faces
// so a drift crosses the primitive boundary even when the cell is tilted.
struct Reference {
    const BarostatParameters baro;
    Values                   q = Values(6);                          // [2,3] positions
    Values                   p{1.6, -0.75, -1.9, -2.0, 1.75, 0.41};  // [2,3] momenta
    Tensor                   h{3.5, 0, 0, 0, 3.25, 0, 0, 0, 3.6};    // [3,3] current cell, bohr
    Values                   live;                                   // [1] or [3,3] current piston momentum
    Values                   saved;                                  // [1] or [3,3] snapshot used by exponentials

    Wide         energy{};
    Values       gradient = Values(6);  // [2,3] positive gradient
    Tensor       virial{};              // [3,3] affine derivative of the last potential, hartree
    Tensor       force_cell{};          // [3,3] cell used for that derivative, bohr
    Step         force_stage = 0;
    Tensor       stress{};           // [3,3] unprojected pressure, hartree / bohr^3
    Tensor       pressure_virial{};  // [3,3] derivative at the last piston kick, hartree
    Wide         pressure_volume{};
    Wide         cutoff_pressure{};
    Step         pressure_stage       = 0;
    Step         pressure_force_stage = 0;
    std::mt19937 rng;

    explicit Reference(BarostatParameters settings) : baro(settings) {
        // opendf trajectory_seeded_engine with nonzero high and low words.
        std::seed_seq words{2026u, 15u, 9u, 3u};
        rng.seed(words);
        if (baro.mode != CellMode::Diag) {
            h[1] = 0.73;
            h[2] = -0.43;
            h[5] = 0.62;
        }
        if (baro.mode == CellMode::Isotropic) {
            h[3] = 0.17;
            h[7] = -0.11;
            live = {0.45};
        } else {
            live = {0.8, 0.44, -0.8, 0, -0.4, 0.30, 0, 0, 0.25};
            project();
        }
        const Triple first  = apply_matrix(h, {0.496, 0.25, -0.498});
        const Triple second = apply_matrix(h, {-0.495, 0.49, 0.4});
        std::copy(first.begin(), first.end(), q.begin());
        std::copy(second.begin(), second.end(), q.begin() + 3);
        force(0);
        pressure_kick(0, 0);
    }

    void project() {
        for (std::size_t k = 0; k < live.size(); ++k) {
            if (k / 3 > k % 3 || (baro.mode == CellMode::Diag && k % 4 != 0)) { live[k] = 0; }
        }
    }

    void force(Step stage) {
        energy      = probe(q, h, gradient, virial);
        force_cell  = h;
        force_stage = stage;
    }

    Wide pressure() const { return (stress[0] + stress[4] + stress[8]) / 3; }

    void pressure_kick(Wide t, Step stage) {
        pressure_stage        = stage;
        pressure_force_stage  = force_stage;
        pressure_volume       = volume(h);
        pressure_virial       = virial;
        cutoff_pressure       = baro.cutoff_coefficient / (volume(force_cell) * pressure_volume);
        const Wide atoms      = p.size() / 3;
        Wide       flux_trace = 0;
        for (int k = 0; k < 9; ++k) {
            Wide flux = 0;
            if (baro.pin_type == PressureDrive::Ek) {
                for (std::size_t a = 0; a < p.size(); a += 3) { flux += p[a + k / 3] * p[a + k % 3] / masses[a]; }
            } else if (k % 4 == 0) {
                flux = atoms * temperature;
            }
            stress[k] = (flux - virial[k]) / pressure_volume;
            if (k % 4 == 0) {
                flux_trace += flux;
                stress[k] += cutoff_pressure;
            }
        }
        if (baro.mode == CellMode::Isotropic) {
            live[0] += t * (3 * pressure_volume * (pressure() - external) + flux_trace / atoms);
        } else {
            for (int k = 0; k < 9; ++k) {
                Wide drive = pressure_volume * stress[k];
                if (k % 4 == 0) { drive += flux_trace / p.size() - external * pressure_volume; }
                if (baro.measure == CellMeasure::QR) { drive += 2 * temperature * ((k == 0) - (k == 8)); }
                live[k] += t * drive;
            }
            project();
        }
        saved = live;
    }

    // Scalar Box-Muller, two words per component. The discarded lower triangle still consumes draws.
    void bath(Wide t, bool for_piston) {
        auto&      momenta = for_piston ? live : p;
        const Wide decay   = std::exp(-t * (for_piston ? piston.gamma : particles.gamma));
        for (std::size_t i = 0; i < momenta.size(); ++i) {
            const Wide u      = (rng() + 0.5L) * 0x1p-32L;
            const Wide v      = (rng() + 0.5L) * 0x1p-32L;
            const Wide normal = std::sqrt(-2 * std::log(u)) * std::cos(2 * std::acos(-1.L) * v);
            const Wide mass   = for_piston ? inertia : masses[i];
            momenta[i]        = decay * momenta[i] + std::sqrt((1 - decay * decay) * mass * temperature) * normal;
        }
        if (for_piston) {
            project();
            // Only a piston force update refreshed the legacy flexible eigensystem.
            if (baro.mode == CellMode::Isotropic) { saved = live; }
        }
    }

    Tensor dilation() const {
        Tensor rate{};
        for (int k = 0; k < 9; ++k) {
            if (baro.mode == CellMode::Isotropic) {
                if (k % 4 == 0) { rate[k] = live[0] / inertia; }
            } else {
                rate[k] = saved[k] / inertia;
            }
        }
        return rate;
    }

    void affine(NptEvent event, Wide t) {
        Tensor rate = dilation();
        if (event == C) {
            for (int j = 0; j < 3; ++j) {
                const Triple next = evolve(rate, t, column(h, j));
                for (int i = 0; i < 3; ++i) { h[3 * i + j] = next[i]; }
            }
            return;
        }
        const bool position = event == A || event == X || event == R;
        if (event == X || event == K || (!position && baro.pin_type == PressureDrive::kT)) {
            rate.fill(0);
        } else if (!position) {
            const Wide trace = (rate[0] + rate[4] + rate[8]) / p.size();
            for (int k = 0; k < 9; ++k) { rate[k] = -rate[k] - (k % 4 == 0) * trace; }
        }
        auto& field = position ? q : p;
        for (std::size_t a = 0; a < field.size(); a += 3) {
            Triple source{};
            if (event != R && event != M) {
                for (int i = 0; i < 3; ++i) { source[i] = position ? p[a + i] / masses[a + i] : -gradient[a + i]; }
            }
            Triple next = evolve(rate, t, {field[a], field[a + 1], field[a + 2]}, source);
            if (event == A || event == R) { next = wrap(h, next); }
            std::copy(next.begin(), next.end(), field.begin() + a);
        }
    }

    void verify(const MdTrajectory& trajectory) const {
        const auto& state = trajectory.state;
        const auto& cell  = *state.npt;
        compare(state.cell.cell, h, "cell");
        near(cell.volume, volume(h), "volume");
        compare(state.particles.position, q, "position");
        compare(state.particles.momentum, p, "momentum");
        compare(cell.piston_momentum, live, "piston momentum");
        compare(cell.propagation_piston, saved, "propagation piston");
        near(state.force.energy[0], energy, "potential");
        compare(state.force.gradient, gradient, "positive gradient");
        compare(cell.virial, virial, "affine virial");
        compare(cell.force_cell, force_cell, "force cell");
        near(cell.pressure_cutoff_correction, cutoff_pressure, "cutoff pressure");
        near(cell.int_pressure, pressure(), "internal pressure");
        near(cell.pressure_volume, pressure_volume, "volume at last piston kick");
        compare(cell.pressure_virial, pressure_virial, "pressure virial");
        if (baro.mode != CellMode::Isotropic) { compare(cell.pressure_tensor, stress, "pressure tensor"); }
        check(cell.force_stage == force_stage && cell.pressure_force_stage == pressure_force_stage &&
                  cell.pressure_stage == pressure_stage,
              "NPT stage ordinals");
        check(trajectory.run.rng == rng, "NPT random engine");
    }
};

// Check bath durations and output metadata against the independent substep sequence.
void check_timing(const MdParameters::NptSplit& split, const std::vector<NptEvent>& events) {
    const auto count = [&](NptEvent event) { return std::count(events.begin(), events.end(), event); };
    const auto last  = [&](NptEvent event) { return std::find(events.rbegin(), events.rend(), event).base(); };
    check(split.particle_fraction * count(O) == 1 && split.piston_fraction * count(Ov) == 1, "bath durations");
    check(split.force_calls == static_cast<Step>(count(F)), "force count");
    check(split.final_cell_change == (last(C) > last(F)), "cell after last force");
    check(split.pressure_at_end_volume == (last(D) > last(C)), "volume at last piston kick");
}

// The first four execution indices (0,1,2,3) trigger both baths, neither, particles only and piston only.
MdTrajectory exercise(const Split& split, BarostatParameters baro) {
    Reference          ref(baro);
    const MdParameters params(masses, dt, split.method, particles, baro);
    check_timing(*params.npt_split, split.events);

    MdTrajectory trajectory{RunState((15ULL << 32) + 2026, (3ULL << 32) + 9), MdState(masses.size())};
    auto&        state = trajectory.state;
    state.cell.cell.assign(ref.h.begin(), ref.h.end());
    state.particles.position.assign(ref.q.begin(), ref.q.end());
    state.particles.momentum.assign(ref.p.begin(), ref.p.end());
    auto& cell = state.npt.emplace(baro.mode);
    cell.piston_momentum.assign(ref.live.begin(), ref.live.end());

    Step           evaluations = 0;
    TestEvaluation model(state, [&] {
        compare(state.particles.position, ref.q, "force input positions");
        compare(state.cell.cell, ref.h, "force input cell");
        state.force.energy[0] = probe(state.particles.position, state.cell.cell, state.force.gradient, cell.virial);
        ++evaluations;
    });
    initialize_npt(params, state, model.evaluation);
    check(evaluations == 1 && trajectory.run.next_step == 1, "NPT initialization");
    ref.verify(trajectory);

    const bool vv     = split.method == "GROMACS_vv" || split.method == "GROMACS_vv_avek";
    const bool middle = split.method == "U_Middle" || split.method == "U_BCOCB";
    for (Step step = 0; step < 4; ++step) {
        trajectory.run.next_step = step + 1;
        std::vector<NptEvent> expected;
        for (auto event : split.events) {
            if (event == M && baro.pin_type == PressureDrive::kT) { continue; }
            if (event == O && step % particles.interval) { continue; }
            if (event == Ov && step % piston.interval) { continue; }
            expected.push_back(event);
        }
        std::size_t cursor = 0;
        Step        cells  = 0;
        Step        forces = 0;
        Step        kicks  = 0;
        evaluations        = 0;
        model.check_cell   = [&](ConstView h) {
            check(cursor < expected.size() && expected[cursor] == C, "cell validated at wrong stage");
            compare(h, state.cell.cell, "validated cell");
            ++cells;
        };
        // Advance the independent state only after checking the published event against the legacy trace.
        const auto observe = [&](NptEvent event) {
            check(cursor < expected.size() && expected[cursor] == event, "NPT event order");
            ++cursor;
            if (event == F) {
                ref.force(++forces);
            } else if (event == D) {
                ref.pressure_kick(dt / 2, ++kicks);
            } else if (event == O) {
                ref.bath(vv ? dt / 2 : dt, false);
            } else if (event == Ov) {
                ref.bath(vv || middle ? dt / 2 : dt, true);
            } else {
                ref.affine(event, event == A && vv ? dt : dt / 2);
            }
            check(evaluations == forces, "extra or missing force call");
            ref.verify(trajectory);
        };
        try {
            integrate_npt_step(params, trajectory, model.evaluation, observe);
            check(cursor == expected.size() && cells == 2, "incomplete NPT step");
            ref.verify(trajectory);
        } catch (const std::exception&) {
            std::cerr << split.method << " execution step " << step << " event " << cursor << '\n';
            throw;
        }
    }
    return trajectory;
}

// N=2, V=24, Pext V=2, kBT=1.5. The momentum flux has diagonal (3,12,3),
// upper entries (-2,1,-6) and trace 18. D has trace 1. OABCD begins with D(dt/2).
void first_piston(CellMode mode, CellMeasure measure, PressureDrive drive) {
    const Array              mass{1, 1, 1, 2, 2, 2};
    const LangevinInput      heat{1.5, 0.4};
    const BarostatParameters baro{mode, measure, drive, 1. / 12, 16, heat};
    const MdParameters       params(mass, 0.25, "OABCD", heat, baro);
    MdTrajectory             trajectory{RunState(42, 7), MdState(6)};
    auto&                    state = trajectory.state;
    auto&                    cell  = state.npt.emplace(mode);
    state.particles.momentum       = {1, 2, -1, 2, -4, 2};
    state.cell.cell                = {2, 0, 0, 0, 3, 0, 0, 0, 4};
    TestEvaluation model(state, [&] {
        state.force.energy[0] = 0;
        std::fill(state.force.gradient.begin(), state.force.gradient.end(), 0);
        cell.virial = {1, 0.5, -0.125, 0.5, 2, 0.125, -0.125, 0.125, -2};
    });
    initialize_npt(params, state, model.evaluation);
    const bool ek = drive == PressureDrive::Ek;
    near(cell.int_pressure, (ek ? 17.L : 8.L) / 72, "initial pressure");
    bool       first   = true;
    const auto inspect = [&](NptEvent event) {
        if (!first) { return; }
        first = false;
        check(event == D, "first OABCD operation");
        if (mode == CellMode::Isotropic) {
            near(cell.piston_momentum[0], (ek ? 20.L : 6.5L) / 8, "isotropic first piston");
            return;
        }
        Tensor drive_matrix =
            ek ? Tensor{3, -2.5, 1.125, 0, 11, -6.125, 0, 0, 6} : Tensor{1.5, -0.5, 0.125, 0, 0.5, -0.125, 0, 0, 4.5};
        if (measure == CellMeasure::QR) {
            drive_matrix[0] += 3;
            drive_matrix[8] -= 3;
        }
        for (int k = 0; k < 9; ++k) {
            const Wide expected = (mode == CellMode::Upper || k % 4 == 0) ? drive_matrix[k] / 8 : 0;
            near(cell.piston_momentum[k], expected, "flexible first piston");
        }
    };
    integrate_npt_step(params, trajectory, model.evaluation, inspect);
    check(!first, "missing OABCD event");
}

// For one atom and k_B T=1, U=2 log(V/8)-V/8 cancels the kT piston force at Pext=1/8.
// At execution index 1 both baths are idle. Each half cell step doubles the edge since
// eta=1/2 and dt=4 log 2. These closed-form endpoints test two different wrapping cells.
void isotropic_endpoint(const std::string& method) {
    const Array              mass{1, 1, 1};
    const Array              velocity{0.125, 0.375, 0.4375};
    const Real               log2 = std::log(2.);
    const BarostatParameters baro{
        CellMode::Isotropic, CellMeasure::MTK, PressureDrive::kT, 0.125, 4, {1, 0.3, 3}
    };
    const MdParameters params(mass, 4 * log2, method, LangevinInput{1, 0.5, 2}, baro);
    MdTrajectory       trajectory{RunState(42, 7), MdState(3)};
    const auto         initial_rng = trajectory.run.rng;
    auto&              state       = trajectory.state;
    auto&              cell        = state.npt.emplace(baro.mode);
    cell.piston_momentum[0]        = 2;
    state.particles.position       = {0.125, -0.375, 0.75};
    state.particles.momentum       = velocity;
    state.cell.cell                = {2, 0, 0, 0, 2, 0, 0, 0, 2};
    TestEvaluation model(state, [&] {
        const auto& h         = state.cell.cell;
        const Real  v         = h[0] * h[4] * h[8];
        const Real  d         = 2 - v / 8;
        state.force.energy[0] = 2 * std::log(v / 8) - v / 8;
        std::fill(state.force.gradient.begin(), state.force.gradient.end(), 0);
        cell.virial = {d, 0, 0, 0, d, 0, 0, 0, d};
    });
    initialize_npt(params, state, model.evaluation);
    trajectory.run.next_step = 2;
    integrate_npt_step(params, trajectory, model.evaluation);

    // OACDB twice maps q to 2q+2v modulo 4, with intermediate (0.5, 0, -1.625).
    // U_Middle yields 4q+8v log 2 modulo 8 after its pair of unwrapped free drifts.
    const Triple expected =
        method == "OACDB" ? Triple{1.25, 0.75, 1.625} : Triple{0.5 + log2, -1.5 + 3 * log2, -5 + 3.5 * log2};
    compare(state.particles.position, expected, "isotropic endpoint");
    compare(state.particles.momentum, velocity, "thermal drive momentum");
    compare(state.cell.cell, Tensor{8, 0, 0, 0, 8, 0, 0, 0, 8}, "isotropic cell");
    near(cell.volume, 512, "isotropic volume");
    near(cell.int_pressure, 63.L / 512, "isotropic pressure");
    near(cell.piston_momentum[0], 2, "isotropic piston");
    near(state.force.energy[0], 12 * log2 - 64, "isotropic potential");
    check(trajectory.run.rng == initial_rng, "inactive Langevin baths consumed noise");
}

void verify_splits(CellMode mode, CellMeasure measure, PressureDrive drive) {
    first_piston(mode, measure, drive);
    const BarostatParameters baro{mode, measure, drive, external, inertia, piston};
    for (const auto& split : splits) {
        auto corrected               = baro;
        corrected.cutoff_coefficient = -3.25;
        exercise(split, corrected);
        const auto result = exercise(split, baro);
        if (split.method == "U_Middle") {
            const auto alias = exercise({"U_BCOCB", split.events}, baro);
            check(result.run.rng == alias.run.rng &&
                      result.state.particles.position == alias.state.particles.position &&
                      result.state.particles.momentum == alias.state.particles.momentum &&
                      result.state.cell.cell == alias.state.cell.cell &&
                      result.state.npt->piston_momentum == alias.state.npt->piston_momentum,
                  "U_BCOCB one-bead equivalence");
        }
    }
}
}  // namespace

int main() {
    try {
        isotropic_endpoint("OACDB");
        isotropic_endpoint("U_Middle");
        for (auto drive : {PressureDrive::Ek, PressureDrive::kT}) {
            verify_splits(CellMode::Isotropic, CellMeasure::MTK, drive);
            verify_splits(CellMode::Diag, CellMeasure::MTK, drive);
            verify_splits(CellMode::Upper, CellMeasure::MTK, drive);
            verify_splits(CellMode::Upper, CellMeasure::QR, drive);
        }
        std::cout << "NPT reference passed 72 combinations and 8 U_BCOCB aliases\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
