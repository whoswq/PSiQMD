#include "MbxModel.h"

#include <bblock/system.h>
#include <io_tools/read_nrg.h>
#include <tools/properties.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "core/io/snapshot.h"
#include "core/math/Matrix3.h"
#include "core/math/PeriodicCell.h"
#include "core/math/Vector3.h"
#include "core/math/constants.h"
#include "core/math/element.h"

namespace psiqmd::pimd {
namespace {
using input::Json;

constexpr Matrix3 identity{1, 0, 0, 0, 1, 0, 0, 0, 1};

LatticeFrame checked_frame(ConstView cell, bool periodic) {
    if (!periodic) {
        if (!cell.empty()) { throw std::invalid_argument("vacuum MBX cannot accept a periodic cell"); }
        return {identity, {}};
    }
    const auto h = matrix3::from_view(cell);
    cell_volume(h);
    return align_lattice(h);
}

void check_auxiliary_inputs(const Json& config) {
    for (const char* key : {"monomers_file", "nonbonded_file", "connectivity_file"}) {
        const auto path = config.value(key, std::string{});
        if (path.empty()) { continue; }
        if (path.find('\0') != std::string::npos) { throw std::invalid_argument("invalid MBX auxiliary file path"); }
        // MBX catches auxiliary file errors and substitutes defaults. Check the inputs up front.
        if (std::string(key) == "connectivity_file") {
            std::unordered_map<std::string, eff::Conn> map;
            tools::ReadConnectivity(path.c_str(), map);
        } else {
            std::ifstream stream(path);
            if (!stream || !Json::accept(stream)) {
                throw std::invalid_argument(std::string("invalid MBX ") + key + " " + path);
            }
        }
    }
}

// Record the NRG molecule partition once in the ensemble definition.
Json molecule_groups(bblock::System& system) {
    auto              groups = Json::array();
    std::vector<bool> seen(system.GetMonNumAt().size());
    for (std::size_t i = 0; i < system.GetNumMol(); ++i) {
        const auto group = system.GetMolecule(i);
        if (group.empty()) { throw std::invalid_argument("empty MBX molecule"); }
        for (auto monomer : group) {
            if (monomer >= seen.size() || seen[monomer]) {
                throw std::invalid_argument("invalid MBX molecule grouping");
            }
            seen[monomer] = true;
        }
        groups.push_back(group);
    }
    if (std::find(seen.begin(), seen.end(), false) != seen.end()) {
        throw std::invalid_argument("incomplete MBX molecule grouping");
    }
    return groups;
}

Json monomer_runs(bblock::System& system, const std::vector<std::string>& names) {
    auto        runs   = Json::array();
    const auto  ids    = system.GetMonId();
    const auto  counts = system.GetMonNumAt();
    std::size_t atom   = 0;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        auto sites = Json::array();
        for (std::size_t k = 0; k < counts[i]; ++k) { sites.push_back(names.at(atom++)); }
        const Json species = {ids.at(i), sites};
        if (runs.empty() || runs.back()["species"] != species) {
            runs.push_back({
                {"species", species},
                {"count",   0      }
            });
        }
        runs.back()["count"] = runs.back()["count"].get<std::size_t>() + 1;
    }
    if (atom != names.size()) { throw std::invalid_argument("invalid MBX real-site order"); }
    return runs;
}

Json ensemble_definition(bblock::System& system, const std::vector<std::string>& names) {
    auto config   = system.GetJsonConfig().at("MBX");
    config["box"] = system.GetBox();
    // MBX 1.4.3 serializes the Lennard-Jones pair list under ttm_pairs.
    if (!config.contains("use_lennard_jones")) { config["use_lennard_jones"] = config.at("ttm_pairs"); }
    config["ttm_pairs"] = system.GetTTMnrgPairs();
    const auto  path    = config.value("connectivity_file", std::string{});
    std::string connectivity;
    if (!path.empty()) {
        std::ifstream stream(path);
        if (!stream) { throw std::invalid_argument("cannot read MBX connectivity file " + path); }
        connectivity.assign(std::istreambuf_iterator<char>(stream), {});
    }
    for (const char* key : {"connectivity_file", "monomers_file", "nonbonded_file"}) { config.erase(key); }

    // MBX 1.4.3 exposes the monomer and dispersion parameters as JSON text.
    Json settings = {
        {"type", "mbx"},
        {"configuration", config},
        {"monomer_runs", monomer_runs(system, names)},
        {"molecules", molecule_groups(system)},
        {"monomer_parameters", Json::parse(system.GetJsonMonomersText())},
        {"dispersion_repulsion_parameters", Json::parse(system.GetJsonDispersionRepulsionText())},
        {"connectivity", connectivity}
    };
#ifdef MBX_VERSION
    settings["mbx_version"] = MBX_VERSION;
#endif
    return settings;
}

Json read_mbx(const std::string& path) {
    auto document = input::read_json(read_snapshot(path));
    if (document.empty()) { return document; }
    if (!document.contains("MBX") || !document.at("MBX").is_object()) {
        throw std::invalid_argument("input_mbx requires an MBX object or explicit empty defaults");
    }
    const auto& config = document.at("MBX");
    if (config.contains("box")) {
        const auto& box = config.at("box");
        if (!box.is_array() || (!box.empty() && box.size() != 6 && box.size() != 9)) {
            throw std::invalid_argument("MBX.box requires 0, 6 or 9 entries");
        }
        if (box.size() == 9) {
            const auto h = matrix3::transpose(matrix3::from_view(input::array(box, "MBX.box")));
            cell_volume(h);
            if (h[3] || h[6] || h[7] || h[0] <= 0 || h[4] <= 0 || h[8] <= 0) {
                throw std::invalid_argument("MBX.box requires the native upper triangular lattice");
            }
        }
        if (box.size() == 6) {
            const auto values = input::array(box, "MBX.box");
            for (int i = 0; i < 3; ++i) {
                if (!(values[i] > 0 && values[i + 3] > 0 && values[i + 3] < 180)) {
                    throw std::invalid_argument(
                        "MBX.box requires positive lengths and angles between 0 and 180 degrees");
                }
            }
        }
    }
    check_auxiliary_inputs(config);
    return document;
}

Vector3 transform(const Matrix3& rotation, const Real* xyz, Real scale) {
    auto result = matrix3::transform(rotation, vector3::load(xyz));
    for (auto& x : result) {
        x *= scale;
        if (!std::isfinite(x)) { throw std::domain_error("nonfinite MBX Cartesian component"); }
    }
    return result;
}

void rotate(const Matrix3& rotation, ConstView input, View output, Real scale) {
    if (input.size() != output.size() || input.size() % 3) {
        throw std::invalid_argument("MBX real-site count mismatch");
    }
    for (std::size_t i = 0; i < input.size(); i += 3) {
        const auto v = transform(rotation, input.data() + i, scale);
        std::copy(v.begin(), v.end(), output.begin() + i);
    }
}
}  // namespace

MbxModel::MbxModel(const input::Json& section) {
    input::fields(section, "model", {"type", "input_nrg", "input_mbx", "rdim"});
    if (section.at("type") != "mbx") { throw std::invalid_argument("expected model.type mbx"); }
    const auto nrg  = input::name(section.value("input_nrg", "input.nrg"), "model.input_nrg");
    const auto path = input::name(section.value("input_mbx", "mbx.json"), "model.input_mbx");
    parameters_     = {
        {"type",      "mbx"},
        {"input_nrg", nrg  },
        {"input_mbx", path }
    };

    std::vector<std::string> names;
    try {
        const auto document = read_mbx(path);
        tools::ReadNrg(nrg.c_str(), native_);
        if (native_.size() != 1) { throw std::invalid_argument("MBX input_nrg requires one system"); }
        auto& native = native_.front();
        // The filename overload can silently use defaults on malformed JSON.
        native.SetUpFromJson(document);
        names = native.GetRealAtomNames();
        if (names.empty() || names.size() != native.GetNumRealSites()) {
            throw std::invalid_argument("MBX requires a nonempty real-site topology");
        }
        ensemble_            = ensemble_definition(native, names);
        const auto& resolved = ensemble_.at("configuration");
        // A malformed MBX field may otherwise silently take the library default.
        if (document.contains("MBX")) {
            for (const auto& [key, value] : document.at("MBX").items()) {
                if (key == "box" || key == "connectivity_file" || key == "monomers_file" || key == "nonbonded_file") {
                    continue;
                }
                if (!resolved.contains(key) || resolved.at(key) != value) {
                    throw std::invalid_argument("unrecognized or unresolved MBX option " + key);
                }
            }
        }
        parameters_["configuration"] = resolved;
        if (ensemble_.contains("mbx_version")) { parameters_["mbx_version"] = ensemble_.at("mbx_version"); }
    } catch (const std::exception& error) {
        throw std::invalid_argument("MBX setup failed for input_nrg " + nrg + " and input_mbx " + path + ": " +
                                    error.what());
    }

    system_.dimension = 3;
    for (auto& label : names) {
        // Numbered NRG sites still identify elements. Keep the original labels in the ensemble definition.
        while (!label.empty() && label.back() >= '0' && label.back() <= '9') { label.pop_back(); }
        const auto& atom = element(label == "D" ? "H" : label);
        system_.atom_types.emplace_back(atom.symbol);
        const auto& mass_label = label == "D" ? label : system_.atom_types.back();
        const auto  mass       = tools::GetMass(mass_label) / units::au_2_amu;
        system_.physical_mass.insert(system_.physical_mass.end(), 3, mass);
    }

    initial_.position = native_.front().GetRealXyz();
    for (auto& value : initial_.position) { value /= units::au_2_ang; }
    const auto native_box = native_.front().GetBox();
    if (!native_box.empty()) {
        const auto h = matrix3::transpose(matrix3::from_view(native_box));
        for (const auto entry : h) { initial_.cell.push_back(entry / units::au_2_ang); }
    }
    initial_.validate(system_);
    if (section.contains("rdim") && input::integer(section.at("rdim"), "model.rdim") != system_.ndof()) {
        throw std::invalid_argument("MBX rdim does not match the input_nrg real sites");
    }
    validate_cell(initial_.cell);
    xyz_.resize(system_.ndof());
    box_.resize(initial_.cell.size());
}

MbxModel::~MbxModel() = default;

ModelCapabilities MbxModel::capabilities() const {
    const bool periodic = !initial_.cell.empty();
    return {1, periodic, periodic, false, true, periodic ? CellVariation::Triclinic : CellVariation::Fixed};
}

void MbxModel::validate_layout(const EvaluationLayout& layout) const {
    if (layout.dimension != 3 || layout.ndof != system_.ndof() || layout.has_cell != !initial_.cell.empty()) {
        throw std::invalid_argument("MBX requires a 3D layout matching the NRG real sites and MBX periodicity");
    }
}

void MbxModel::validate_system(const System& system) const {
    system.validate();
    if (system.dimension != 3 || system.atom_types != system_.atom_types || !system.bonds.empty()) {
        throw std::invalid_argument("MBX requires the real sites in input_nrg order and the native topology");
    }
}

void MbxModel::validate_cell(ConstView cell) const { checked_frame(cell, !initial_.cell.empty()); }

void MbxModel::evaluate(ConfigurationView configuration, ModelResult result) {
    validate_layout({configuration.position.size(), 3, !configuration.cell.empty(), {}});
    if ((!result.gradient.empty() && result.gradient.size() != system_.ndof()) ||
        (!result.virial.empty() && (result.virial.size() != 9 || initial_.cell.empty())) ||
        !result.cell_derivative.empty() || !result.hessian.empty()) {
        throw std::invalid_argument("MBX supports energy, Cartesian gradient and periodic affine virial");
    }

    const auto frame = checked_frame(configuration.cell, !box_.empty());
    if (!box_.empty()) {
        const auto h = matrix3::transpose(frame.upper);
        for (int k = 0; k < 9; ++k) { box_[k] = h[k] * units::au_2_ang; }
    }
    rotate(frame.qt, configuration.position, xyz_, units::au_2_ang);
    auto& native = native_.front();
    native.SetRealXyz(xyz_);
    // SetPBC rebuilds whole monomers and virtual sites from the current real coordinates.
    native.SetPBC(box_);
    const bool derivatives = !result.gradient.empty() || !result.virial.empty();
    const Real energy      = native.Energy(derivatives) / units::au_2_kcal_per_mol;
    if (!std::isfinite(energy)) { throw std::domain_error("nonfinite MBX energy"); }

    const auto q = matrix3::transpose(frame.qt);
    if (!result.gradient.empty()) {
        rotate(q, native.GetRealGrads(), result.gradient, units::au_2_ang / units::au_2_kcal_per_mol);
    }
    if (!result.virial.empty()) {
        const auto w      = matrix3::from_view(native.GetVirial());
        const auto tensor = matrix3::multiply(matrix3::multiply(q, w), frame.qt);
        for (int k = 0; k < 9; ++k) {
            if (!std::isfinite(tensor[k])) { throw std::domain_error("nonfinite MBX virial"); }
            result.virial[k] = -tensor[k] / units::au_2_kcal_per_mol;
        }
    }
    result.energy = energy;
}

}  // namespace psiqmd::pimd
