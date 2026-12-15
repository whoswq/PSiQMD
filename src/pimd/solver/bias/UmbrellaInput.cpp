#include "solver/bias/UmbrellaInput.h"

#include <cmath>
#include <stdexcept>

namespace psiqmd::pimd::bias {

UmbrellaInput read_umbrella(const input::Json& section, const System& system, std::size_t beads, bool periodic,
                            bool isotropic_npt) {
    using namespace input;
    fields(section, "solver.umbrella", {"window_id", "coordinate_layout", "reaction_coordinate", "bias", "placement"});
    integer(section.at("window_id"), "umbrella.window_id");
    const auto layout = name(section.at("coordinate_layout"), "umbrella.coordinate_layout");
    if (layout != "cartesian_atoms" && layout != "generalized_coordinates") {
        throw std::invalid_argument("unknown umbrella.coordinate_layout " + layout);
    }
    if (periodic && (system.dimension != 3 || layout != "cartesian_atoms")) {
        throw std::invalid_argument("periodic umbrella requires 3D cartesian_atoms");
    }

    UmbrellaInput window{};
    window.coordinate =
        cv::make_coordinate(section.at("reaction_coordinate"), layout, system.dimension, system.ndof(), periodic);
    const auto& coordinate = *window.coordinate;
    if (isotropic_npt && !coordinate.supports_affine()) {
        throw std::invalid_argument("NPT umbrella requires an isotropic affine derivative");
    }
    const auto& potential = section.at("bias");
    fields(potential, "umbrella.bias", {"type", "center", "force_constant"});
    if (potential.at("type") != "harmonic") { throw std::invalid_argument("umbrella.bias.type must be harmonic"); }
    const auto kind  = coordinate.value_kind();
    window.center    = cv::quantity(potential.at("center"), kind, false);
    window.stiffness = cv::quantity(potential.at("force_constant"), kind, true);
    if (!std::isfinite(window.center) || !std::isfinite(window.stiffness) || window.stiffness < 0) {
        throw std::invalid_argument("umbrella requires finite center and nonnegative finite force_constant");
    }

    const auto& placement = section.at("placement");
    const auto  type      = name(placement.at("type"), "umbrella.placement.type");
    if (type == "single_bead_post_quantization") {
        fields(placement, "umbrella.placement", {"type", "bead_index"});
        const auto index = integer(placement.at("bead_index"), "umbrella.placement.bead_index");
        if (index >= beads) { throw std::invalid_argument("umbrella bead_index must be less than nbead"); }
        window.bead = index;
    } else if (type == "cyclic_single_insertion_marginal") {
        fields(placement, "umbrella.placement", {"type"});
    } else {
        throw std::invalid_argument("unknown umbrella.placement.type " + type);
    }
    window.definition                           = section;
    window.definition["reaction_coordinate"]    = coordinate.definition();
    window.definition["bias"]["center"]         = window.center;
    window.definition["bias"]["force_constant"] = window.stiffness;
    window.metadata                             = {
        {"schema_version", window.bead ? 1 : 2                        },
        {"value_kind",     kind                                       },
        {"topology",       coordinate.period() ? "periodic" : "linear"},
        {"period",         coordinate.period()                        },
        {"cv_type_id",     coordinate.type_id()                       },
        {"input",          section                                    }
    };
    return window;
}
}  // namespace psiqmd::pimd::bias
