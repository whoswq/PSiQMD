#include "solver/md/io/MdInput.h"

#include <algorithm>
#include <cmath>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "solver/thermostat/Langevin.h"

namespace psiqmd::pimd {

using namespace input;

namespace {
Step bath_interval(const Json& section, const char* key) {
    const auto period = section.contains("interval") ? integer(section.at("interval"), key) : 1;
    if (!period) { throw std::invalid_argument(std::string(key) + " must be positive"); }
    return period;
}

LangevinInput particle_thermostat(const Json& section) {
    // Keep the fixed-cell thermostat schema unchanged.
    auto       values = section;
    const Step period = bath_interval(section, "thermostat.interval");
    if (section.is_object()) { values.erase("interval"); }
    auto bath     = read_langevin(values);
    bath.interval = period;
    return bath;
}

BarostatParameters read_barostat(const Json& section, Real temperature) {
    fields(section, "barostat", {"type", "constraint", "measure", "pressure", "mass", "pin_type", "thermostat"});
    const auto type = name(section.at("type"), "barostat.type");
    CellMode   mode = CellMode::Isotropic;
    if (type == "flexible") {
        const auto constraint = section.value("constraint", "Upper");
        if (constraint == "Diag") {
            mode = CellMode::Diag;
        } else if (constraint == "Upper") {
            mode = CellMode::Upper;
        } else {
            throw std::invalid_argument("barostat.constraint must be Diag or Upper");
        }
    } else if (type != "isotropic" || section.contains("constraint")) {
        throw std::invalid_argument("barostat.type must be isotropic without constraint, or flexible");
    }
    if (mode != CellMode::Upper && section.contains("measure")) {
        throw std::invalid_argument("barostat.measure requires Upper");
    }
    const auto measure = section.value("measure", "MTK");
    if (measure != "MTK" && measure != "QR") { throw std::invalid_argument("barostat.measure must be MTK or QR"); }
    const auto drive = section.value("pin_type", "Ek");
    if (drive != "Ek" && drive != "kT") { throw std::invalid_argument("barostat.pin_type must be Ek or kT"); }

    const auto& bath = section.at("thermostat");
    fields(bath, "barostat.thermostat", {"type", "gamma", "interval"});
    if (bath.at("type") != "langevin") { throw std::invalid_argument("barostat.thermostat.type must be langevin"); }
    const auto gamma = quantity(bath.at("gamma"), "barostat.thermostat.gamma", units::Quantity::friction);
    const auto mass  = number(section.at("mass"), "barostat.mass");
    if (!(mass > 0)) { throw std::invalid_argument("barostat.mass must be positive"); }
    return {
        mode,
        measure == "MTK" ? CellMeasure::MTK : CellMeasure::QR,
        drive == "Ek" ? PressureDrive::Ek : PressureDrive::kT,
        quantity(section.at("pressure"), "barostat.pressure", units::Quantity::pressure),
        mass,
        {temperature, gamma, bath_interval(bath, "barostat.thermostat.interval")}
    };
}

Json encode_barostat(const BarostatParameters& input) {
    Json result = {
        {"type",       input.mode == CellMode::Isotropic ? "isotropic" : "flexible"                        },
        {"pin_type",   input.pin_type == PressureDrive::Ek ? "Ek" : "kT"                                   },
        {"pressure",   input.ext_pressure                                                                  },
        {"mass",       input.mass                                                                          },
        {"thermostat",
         {{"type", "langevin"}, {"gamma", input.thermostat.gamma}, {"interval", input.thermostat.interval}}}
    };
    if (input.mode != CellMode::Isotropic) { result["constraint"] = input.mode == CellMode::Diag ? "Diag" : "Upper"; }
    if (input.mode == CellMode::Upper) { result["measure"] = input.measure == CellMeasure::MTK ? "MTK" : "QR"; }
    return result;
}

input::Json npt_stages(const MdParameters::NptSplit& split) {
    return {
        {"potential_energy",         "last_force"                                },
        {"gradient",                 "last_force"                                },
        {"virial",                   "last_force"                                },
        {"kinetic_energy",           "step_end"                                  },
        {"total_energy",             "last_force_potential_plus_step_end_kinetic"},
        {"pressure",                 "last_piston_kick"                          },
        {"cell",                     "step_end"                                  },
        {"force_calls_per_step",     split.force_calls                           },
        {"cell_changes_after_force", split.final_cell_change                     },
        {"pressure_at_end_volume",   split.pressure_at_end_volume                }
    };
}

std::vector<std::string> read_frames(const Json& output, MdOutputOptions& options) {
    fields(output, "output", {"checkpoint_interval", "frame_interval", "frame_fields"});
    if (!output.contains("frame_fields")) { return {}; }
    const auto& keys = MdOutputOptions::frame_names;
    for (const auto& key : names(output.at("frame_fields"), "output.frame_fields")) {
        const auto it = std::find(keys.begin(), keys.end(), key);
        if (it == keys.end()) { throw std::invalid_argument("unknown output.frame_fields entry " + key); }
        auto& selected = options.frames[it - keys.begin()];
        if (selected) { throw std::invalid_argument("duplicate output.frame_fields entry " + key); }
        selected = true;
    }
    std::vector<std::string> result;
    for (std::size_t i = 0; i < keys.size(); ++i) {
        if (options.frames[i]) { result.emplace_back(keys[i]); }
    }
    return result;
}

std::vector<std::string> read_estimators(const Json& root, const MdParameters& params, const Schedule& schedule,
                                         MdOutputOptions& options) {
    const auto&              keys = MdOutputOptions::energy_names;
    std::vector<std::string> estimators;
    if (root.contains("estimators")) {
        estimators = names(root.at("estimators"), "estimators");
    } else if (params.barostat) {
        estimators.assign(keys.begin(), keys.end());
    }

    // Preserve the requested order, then append only missing mandatory NPT fields.
    std::vector<std::string> required;
    if (params.barostat) {
        required = {"pressure",   "volume",          "cell",           "piston_momentum", "virial",
                    "force_cell", "pressure_volume", "pressure_virial"};
        if (params.barostat->cutoff_coefficient != 0) {
            options.cutoff_pressure = true;
            required.emplace_back("pressure_cutoff_correction");
        }
        if (params.barostat->mode != CellMode::Isotropic) { required.emplace_back("pressure_tensor"); }
    }
    std::set<std::string> seen;
    for (const auto& key : estimators) {
        const auto energy = std::find(keys.begin(), keys.end(), key);
        if (!seen.insert(key).second ||
            (energy == keys.end() && std::find(required.begin(), required.end(), key) == required.end())) {
            throw std::invalid_argument("unsupported or duplicate estimator " + key);
        }
        if (energy != keys.end()) { options.energies[energy - keys.begin()] = true; }
    }
    for (const auto& key : required) {
        if (!seen.count(key)) { estimators.push_back(key); }
    }
    if ((schedule.initial_sample || schedule.sample_interval) && estimators.empty()) {
        throw std::invalid_argument("sampling requires estimators");
    }
    return estimators;
}
}  // namespace

MdParameters read_md_parameters(const Json& root, const System& system, Real cutoff_coefficient) {
    const auto& solver = root.at("solver");
    fields(solver, "solver", {"method", "nbead", "representation", "action", "integrator", "dt"});
    if (solver.at("method") != "md" || count(solver.at("nbead"), "solver.nbead") != 1 ||
        solver.at("representation") != "cartesian" || solver.at("action") != "classical") {
        throw std::invalid_argument(
            "expected solver.method md, nbead 1, cartesian representation and classical action");
    }

    const auto dt = quantity(solver.at("dt"), "solver.dt", units::Quantity::time);
    if (root.contains("barostat")) {
        if (system.dimension != 3) { throw std::invalid_argument("NPT requires three spatial dimensions"); }
        if (!root.contains("thermostat")) { throw std::invalid_argument("NPT requires a Langevin thermostat"); }
        const auto bath             = particle_thermostat(root.at("thermostat"));
        auto       barostat         = read_barostat(root.at("barostat"), bath.temperature);
        barostat.cutoff_coefficient = cutoff_coefficient;
        const auto method =
            solver.contains("integrator") ? name(solver.at("integrator"), "solver.integrator") : "OACDB";
        return {system.physical_mass, dt, method, bath, barostat};
    }
    std::optional<LangevinInput> bath;
    if (root.contains("thermostat")) { bath = read_langevin(root.at("thermostat")); }
    return {system.physical_mass, dt, name(solver.at("integrator"), "solver.integrator"), bath};
}

MdInput::MdInput(const Json& root, const System& system, const AbstractModel& model)
    : parameters(read_md_parameters(root, system, model.cutoff_pressure_coefficient())),
      reference_cell(model.reference_cell()) {
    fields(root, "input",
           {"system", "model", "initialization", "solver", "control", "estimators", "random", "parallel", "output",
            "restart", "thermostat", "barostat"});
    if (root.contains("parallel")) { fields(root.at("parallel"), "parallel", {"ranks_per_trajectory"}); }
    const auto section = root.value("output", Json::object());
    const auto frames  = read_frames(section, output);
    schedule           = read_schedule(root.at("control"), section);
    if (frames.empty()) {
        schedule.frame_interval = 0;
    } else if (!schedule.frame_interval) {
        throw std::invalid_argument("output.frame_interval must be positive with frame_fields");
    }
    const auto& params = parameters;
    if (!std::isfinite(schedule.nstep * params.dt)) { throw std::invalid_argument("nonfinite terminal time"); }
    const auto  estimators = read_estimators(root, params, schedule, output);
    const auto& bath       = params.thermostat;
    read_start(root, start, system, &model, bath ? std::optional<Real>{bath->temperature} : std::nullopt);

    output.ndof     = system.ndof();
    output.dt       = params.dt;
    output.periodic = !reference_cell.empty();
    if (params.barostat) { output.piston = params.barostat->mode; }
    output.sample_capacity = schedule.initial_sample;
    if (schedule.sample_interval) { output.sample_capacity += schedule.nstep / schedule.sample_interval; }
    if (schedule.frame_interval) {
        output.frame_capacity = schedule.nstep / schedule.frame_interval + schedule.initial_sample;
    }

    auto& definition     = output.definition;
    definition["system"] = {
        {"dimension",     system.dimension    },
        {"physical_mass", system.physical_mass},
        {"atom_types",    system.atom_types   },
        {"bonds",         system.bonds        }
    };
    definition["model"]  = model.parameters();
    definition["solver"] = {
        {"method",         "md"             },
        {"nbead",          1                },
        {"representation", "cartesian"      },
        {"action",         "classical"      },
        {"integrator",     params.integrator},
        {"dt",             params.dt        }
    };
    definition["control"] = {
        {"type",            "time_evolution"        },
        {"nstep",           schedule.nstep          },
        {"check_interval",  schedule.check_interval },
        {"sample_interval", schedule.sample_interval},
        {"initial_sample",  schedule.initial_sample }
    };
    definition["estimators"] = estimators;
    definition["output"]     = {
        {"frame_interval",      schedule.frame_interval     },
        {"frame_fields",        frames                      },
        {"checkpoint_interval", schedule.checkpoint_interval}
    };
    if (params.thermostat) { definition["thermostat"] = encode_langevin(*params.thermostat); }
    if (params.barostat) {
        definition["thermostat"]["interval"] = params.thermostat->interval;
        definition["barostat"]               = encode_barostat(*params.barostat);
        definition["stages"]                 = npt_stages(*params.npt_split);
        if (output.cutoff_pressure) {
            definition["model"]["cutoff_pressure_coefficient"] = params.barostat->cutoff_coefficient;
            definition["stages"]["pressure_cutoff_correction"] = "last_piston_kick";
        }
    }
}
}  // namespace psiqmd::pimd
