#include "model/python/PythonModel.h"

#include <pybind11/embed.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>

#include "PythonSources.h"
#include "core/math/PeriodicCell.h"
#include "core/math/constants.h"

namespace psiqmd::pimd {
namespace py = pybind11;

/// An embedding session owns one interpreter across concurrently live rank-local models.
class PythonRuntime {
   public:
    PythonRuntime() : interpreter_(false, 1, argv_, false) {}

   private:
    const char* const      argv_[1] = {PSIPIMD_PYTHON_EXECUTABLE};
    py::scoped_interpreter interpreter_;
};

// The last model must finalize Python before PyTorch's static destructors run.
// NumPy cannot be imported safely again after Py_Finalize in the same process.
std::shared_ptr<PythonRuntime> acquire_python_runtime() {
    static std::weak_ptr<PythonRuntime> active;
    static bool                         started = false;
    if (auto running = active.lock()) { return running; }
    if (started) { throw std::runtime_error("cannot restart an embedded Python interpreter after shutdown"); }
    auto interpreter = std::make_shared<PythonRuntime>();
    active           = interpreter;
    started          = true;
    return interpreter;
}

namespace {
using input::Json;

template <typename Operation>
auto invoke_python(const std::string& context, Operation operation) {
    try {
        return operation();
    } catch (const py::error_already_set& error) {
        // Never let Python-owned exceptions escape into MPI error handling.
        throw std::runtime_error(context + " failed: " + error.what());
    }
}

void text_option(Json& params, const char* key, const char* fallback = nullptr) {
    if (fallback && !params.contains(key)) { params[key] = fallback; }
    const auto value = input::name(params.at(key), key);
    if (value.find('\0') != std::string::npos) { throw std::invalid_argument(std::string("NUL in ") + key); }
}

std::size_t callback_options(Json& params) {
    text_option(params, "pymod_file", "py_force.py");
    text_option(params, "batch_mode", "#none");
    if (!params.contains("Ndim")) { params["Ndim"] = 3u; }
    const auto d = input::count(params.at("Ndim"), "model.Ndim");
    const auto n = input::count(params.at("rdim"), "model.rdim");
    if (n % d) { throw std::invalid_argument("model.rdim must be divisible by model.Ndim"); }
    if (params.at("type") == "NPTpyff" && d != 1 && d != 3) {
        throw std::invalid_argument("NPTpyff requires Ndim 1 or 3");
    }
    if (params.at("batch_mode") == "#batch") {
        if (params.contains("batch_size")) { return input::count(params.at("batch_size"), "model.batch_size"); }
        return std::numeric_limits<std::size_t>::max();
    }
    if (params.at("batch_mode") != "#none" || params.contains("batch_size")) {
        throw std::invalid_argument("model.batch_mode must be #none or #batch, batch_size requires #batch");
    }
    return 0;
}

void openmm_options(Json& params) {
    const auto type = input::name(params.at("input_type"), "model.input_type");
    if (type == "#pdb") {
        input::fields(params, "model",
                      {"type", "input_type", "input_pdb", "input_xml", "platform", "nbdMethod", "nbdCutoff", "minimize",
                       "rdim", "Ndim"});
        text_option(params, "input_pdb");
        text_option(params, "input_xml");
    } else if (type == "#amber") {
        input::fields(params, "model",
                      {"type", "input_type", "input_inpcrd", "input_prmtop", "platform", "nbdMethod", "nbdCutoff",
                       "minimize", "rdim", "Ndim"});
        text_option(params, "input_inpcrd", "input.inpcrd");
        text_option(params, "input_prmtop", "input.prmtop");
    } else {
        throw std::invalid_argument("pyopenmm supports only input_type #pdb and #amber");
    }
    text_option(params, "platform", "CPU");
    text_option(params, "nbdMethod", "PME");
    const auto& method = params.at("nbdMethod");
    if (method != "NoCutoff" && method != "CutoffNonPeriodic" && method != "CutoffPeriodic" && method != "Ewald" &&
        method != "PME" && method != "LJPME") {
        throw std::invalid_argument("unsupported pyopenmm nbdMethod");
    }
    if (!params.contains("nbdCutoff")) { params["nbdCutoff"] = 1.; }
    if (input::number(params.at("nbdCutoff"), "model.nbdCutoff") <= 0) {
        throw std::invalid_argument("pyopenmm nbdCutoff must be positive in nm");
    }
    if (!params.contains("minimize")) { params["minimize"] = false; }
    if (!params.at("minimize").is_boolean()) { throw std::invalid_argument("pyopenmm minimize must be boolean"); }
    if (params.contains("Ndim") && input::count(params.at("Ndim"), "model.Ndim") != 3) {
        throw std::invalid_argument("pyopenmm requires Ndim 3");
    }
}

// Copy into Python storage so a callback cannot overwrite or retain solver arrays.
py::array_t<Real> read_only(ConstView values) {
    py::array_t<Real> array(values.size(), values.data());
    array.attr("setflags")(false);
    return array;
}

using Buffer = py::array_t<Real, py::array::c_style>;

Buffer checked_array(py::handle value, std::size_t count, const char* field) {
    if (!Buffer::check_(value)) {
        throw std::runtime_error(std::string("expected contiguous float64 array for ") + field);
    }
    auto array = py::reinterpret_borrow<Buffer>(value);
    if (array.ndim() != 1 || static_cast<std::size_t>(array.size()) != count) {
        throw std::runtime_error(std::string("invalid Python shape for ") + field);
    }
    for (const auto x : ConstView(array.data(), count)) {
        if (!std::isfinite(x)) { throw std::runtime_error(std::string("nonfinite or unwritten Python ") + field); }
    }
    return array;
}

Array vector_from(py::handle value) {
    const auto array = checked_array(value, py::len(value), "initial configuration");
    return {array.data(), array.data() + array.size()};
}

/// The Python object retains the configured module or OpenMM Context across force calls.
class PythonModel final : public AbstractModel {
   public:
    explicit PythonModel(Json params)
        : parameters_(std::move(params)), type_(parameters_.at("type").get<std::string>()) {
        if (type_ == "pyopenmm") {
            openmm_options(parameters_);
        } else {
            batch_ = callback_options(parameters_);
        }
        interpreter_ = acquire_python_runtime();
        invoke_python(type_ + " initialization", [&] { load(); });
        system_.validate();
        if (position_.size() != system_.ndof()) { throw std::invalid_argument(type_ + " initial coordinate count"); }
        if (parameters_.contains("rdim") &&
            static_cast<std::size_t>(input::count(parameters_.at("rdim"), "model.rdim")) != system_.ndof()) {
            throw std::invalid_argument(type_ + " rdim differs from the particle count");
        }
        validate_cell(cell_);
    }

    ModelCapabilities capabilities() const override {
        const bool variable  = type_ == "NPTpyff";
        const auto variation = variable && system_.dimension == 3 ? CellVariation::Triclinic : CellVariation::Fixed;
        return {1, !cell_.empty(), variable, variable, true, variation};
    }

    Json parameters() const override { return parameters_; }

    Json ensemble_parameters() const override {
        auto result = parameters_;
        result["implementation"] =
            invoke_python(type_, [&] { return force_field_.attr("ensemble_definition")().cast<std::string>(); });
        return result;
    }

    System default_system() const override { return system_; }
    Array  reference_position() const override { return position_; }
    Array  reference_cell() const override { return cell_; }

    Array initial_positions(std::uint64_t trajectory, std::size_t beads) const override {
        if (type_ == "pyopenmm") { return position_; }
        const auto count = checked_product(system_.ndof(), beads);
        return invoke_python(type_ + " ForceField_init", [&] {
            const auto values    = force_field_.attr("initial_positions")(trajectory, beads);
            const auto positions = checked_array(values, count, "positions");
            return Array(positions.data(), positions.data() + count);
        });
    }

    void validate_system(const System& system) const override {
        system.validate();
        if (system.dimension != system_.dimension || system.ndof() != system_.ndof()) {
            throw std::invalid_argument(type_ + " system dimensions differ from model");
        }
        if (type_ == "pyopenmm") {
            if (system.atom_types != system_.atom_types || system.bonds != system_.bonds) {
                throw std::invalid_argument("pyopenmm requires the input atom order and bonds");
            }
        } else if (system.physical_mass != system_.physical_mass) {
            throw std::invalid_argument(type_ + " system masses differ from ForceField_init");
        }
    }

    void validate_layout(const EvaluationLayout& layout) const override {
        if (layout.dimension != system_.dimension || layout.ndof != system_.ndof() ||
            layout.has_cell != !cell_.empty()) {
            throw std::invalid_argument(type_ + " evaluation layout differs from model");
        }
    }

    void validate_cell(ConstView cell) const override {
        if (cell.size() != cell_.size()) { throw std::invalid_argument(type_ + " cell size mismatch"); }
        if (cell.empty()) { return; }
        if (cell.size() == 9) {
            cell_volume(matrix3::from_view(cell));
        } else if (cell.size() != 1 || !std::isfinite(cell.front()) || cell.front() <= 0) {
            throw std::invalid_argument(type_ + " invalid cell");
        }
        if (capabilities().cell_variation == CellVariation::Fixed &&
            !std::equal(cell.begin(), cell.end(), cell_.begin())) {
            throw std::invalid_argument(type_ + " requires the reference fixed cell");
        }
    }

    std::size_t batch_size() const override { return batch_; }

    void evaluate(ConfigurationView configuration, ModelResult result) override {
        compute(configuration.position, configuration.cell,
                {View(&result.energy, 1), result.gradient, result.hessian, result.virial, result.cell_derivative});
    }

    void evaluate_batch(ConstView position, ConstView cell, ResultsView result) override {
        if (batch_ == 0 || result.energy.size() > batch_) {
            throw std::invalid_argument(type_ + " invalid batch size");
        }
        compute(position, cell, result);
    }

   private:
    void load() {
        py::dict scope;
        scope["__name__"] = "_psipimd_bridge";
        if (type_ == "pyopenmm") {
            py::exec(python::openmm, scope);
            force_field_ = scope["ForceField"](parameters_.dump(), units::au_2_ang / 10, units::au_2_j_per_mol / 1000,
                                               units::au_2_amu);
            parameters_["openmm_version"] = force_field_.attr("version").cast<std::string>();
            system_.dimension             = 3;
            system_.atomic_numbers = force_field_.attr("atomic_numbers").cast<decltype(system_.atomic_numbers)>();
        } else {
            py::exec(python::callbacks, scope);
            force_field_      = scope["ForceField"](parameters_.dump());
            system_.dimension = parameters_.at("Ndim").get<std::size_t>();
        }
        system_.atom_types    = force_field_.attr("labels").cast<decltype(system_.atom_types)>();
        system_.bonds         = force_field_.attr("bonds").cast<decltype(system_.bonds)>();
        system_.physical_mass = vector_from(force_field_.attr("masses"));
        cell_                 = vector_from(force_field_.attr("cell"));
        position_             = vector_from(force_field_.attr("position"));
        evaluate_             = force_field_.attr("evaluate");
    }

    void compute(ConstView position, ConstView cell, ResultsView result) {
        validate_cell(cell);
        const auto count  = result.energy.size();
        const auto tensor = type_ == "NPTpyff" ? checked_product(count, cell.size()) : 0;
        if (!count || position.size() != checked_product(count, system_.ndof()) || !result.hessian.empty() ||
            (!result.gradient.empty() && result.gradient.size() != position.size()) ||
            (!result.virial.empty() && result.virial.size() != tensor) ||
            (!result.cell_derivative.empty() && result.cell_derivative.size() != tensor)) {
            throw std::invalid_argument(type_ + " incompatible output request");
        }
        invoke_python(type_, [&] { call(position, cell, result); });
    }

    void call(ConstView position, ConstView cell, ResultsView result) {
        const bool derivatives = !result.gradient.empty() || !result.virial.empty() || !result.cell_derivative.empty();
        const auto values      = evaluate_(read_only(position), read_only(cell), derivatives).cast<py::tuple>();
        // Validate the entire request before publishing any component to the solver.
        const View            fields[] = {result.energy, result.gradient, result.virial, result.cell_derivative};
        const char*           names[]  = {"energy", "gradient", "Vir", "dUdh"};
        std::optional<Buffer> output[4];
        for (std::size_t i = 0; i < 4; ++i) {
            if (!fields[i].empty()) { output[i] = checked_array(values[i], fields[i].size(), names[i]); }
        }
        for (std::size_t i = 0; i < 4; ++i) {
            if (output[i]) { std::copy_n(output[i]->data(), fields[i].size(), fields[i].begin()); }
        }
    }

    Json                           parameters_;
    std::string                    type_;
    std::size_t                    batch_ = 0;
    System                         system_{};
    Array                          position_;     // [D] reference Cartesian coordinates in bohr
    Array                          cell_;         // [d,d] reference lattice in bohr, or empty
    std::shared_ptr<PythonRuntime> interpreter_;  // Outlives every Python reference.
    py::object                     force_field_;
    py::object                     evaluate_;
};

}  // namespace

std::unique_ptr<AbstractModel> create_python_model(const input::Json& section) {
    const auto type = input::name(section.at("type"), "model.type");
    if (!((PSIPIMD_ENABLE_PYTHON && (type == "BOpyff" || type == "NPTpyff")) ||
          (PSIPIMD_ENABLE_PYOPENMM && type == "pyopenmm"))) {
        throw std::invalid_argument("unsupported Python model.type " + type);
    }
    return std::make_unique<PythonModel>(section);
}

}  // namespace psiqmd::pimd
