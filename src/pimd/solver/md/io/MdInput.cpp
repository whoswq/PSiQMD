#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>

#include "solver/md/io/MdIO.h"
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
}  // namespace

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

bool same_fixed_cell(ConstView actual, ConstView reference) {
    if (actual.size() != reference.size()) { return false; }
    for (std::size_t i = 0; i < actual.size(); ++i) {
        if (!(std::abs(actual[i] - reference[i]) <=
              8 * std::numeric_limits<Real>::epsilon() * std::abs(reference[i]))) {
            return false;
        }
    }
    return true;
}

// Canonical field order is shared by file metadata and the writer.
std::vector<std::string> read_frame_fields(const Json& output) {
    fields(output, "output", {"checkpoint_interval", "frame_interval", "frame_fields"});
    if (!output.contains("frame_fields")) { return {}; }
    std::set<std::string> selected;
    for (const auto& key : names(output.at("frame_fields"), "output.frame_fields")) {
        if (!selected.insert(key).second) { throw std::invalid_argument("duplicate output.frame_fields entry " + key); }
    }
    std::vector<std::string> result;
    for (const auto* key : {"position", "momentum", "gradient"}) {
        if (selected.erase(key)) { result.emplace_back(key); }
    }
    if (!selected.empty()) { throw std::invalid_argument("unknown output.frame_fields entry " + *selected.begin()); }
    return result;
}

Schedule read_md_schedule(const Json& root) {
    fields(root, "input",
           {"system", "model", "initialization", "solver", "control", "estimators", "random", "parallel", "output",
            "restart", "thermostat", "barostat"});
    if (root.contains("parallel")) { fields(root.at("parallel"), "parallel", {"ranks_per_trajectory"}); }
    const auto output   = root.value("output", Json::object());
    auto       schedule = read_schedule(root.at("control"), output);
    if (!output.contains("frame_fields") || output.at("frame_fields").empty()) {
        schedule.frame_interval = 0;
    } else if (!schedule.frame_interval) {
        throw std::invalid_argument("output.frame_interval must be positive with frame_fields");
    }
    return schedule;
}

MdParameters read_md_parameters(const Json& root, const System& system) {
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
        const auto bath     = particle_thermostat(root.at("thermostat"));
        const auto barostat = read_barostat(root.at("barostat"), bath.temperature);
        const auto method =
            solver.contains("integrator") ? name(solver.at("integrator"), "solver.integrator") : "OACDB";
        return {system.physical_mass, dt, method, bath, barostat};
    }
    std::optional<LangevinInput> bath;
    if (root.contains("thermostat")) { bath = read_langevin(root.at("thermostat")); }
    return {system.physical_mass, dt, name(solver.at("integrator"), "solver.integrator"), bath};
}
}  // namespace psiqmd::pimd
