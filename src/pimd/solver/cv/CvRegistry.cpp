#include <algorithm>
#include <cmath>
#include <iterator>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "core/math/constants.h"
#include "core/math/physics.h"
#include "solver/cv/ScalarCollectiveVariable.h"

namespace psiqmd::pimd::cv {

namespace {
using input::Json;
using Coordinate = std::shared_ptr<const ScalarCollectiveVariable>;

void check_kind(const std::string& kind) {
    if (kind != "length" && kind != "angle" && kind != "dimensionless") {
        throw std::invalid_argument("unknown CV value_kind " + kind);
    }
}

Real coordinate_unit(const std::string& kind, std::string_view symbol) {
    if (symbol == "au") { return 1; }
    if (kind == "length") { return to_atomic(1, units::Unit(units::Quantity::length, symbol)); }
    if (kind == "angle" && symbol == "rad") { return 1; }
    if (kind == "angle" && symbol == "deg") { return units::pi / 180; }
    if (kind == "dimensionless" && symbol == "1") { return 1; }
    throw std::invalid_argument("incompatible CV unit for " + kind);
}

// Strip only the trailing squared coordinate unit. Energy symbols such as
// kcal/mol can themselves contain a slash.
Real spring_unit(const std::string& kind, std::string_view symbol) {
    if (symbol == "au") { return 1; }
    Real scale = 1;
    if (symbol.size() >= 2 && symbol.substr(symbol.size() - 2) == "^2") {
        symbol.remove_suffix(2);
        const auto slash = symbol.rfind('/');
        if (slash == std::string_view::npos) { throw std::invalid_argument("missing energy unit in force_constant"); }
        scale  = coordinate_unit(kind, symbol.substr(slash + 1));
        symbol = symbol.substr(0, slash);
    } else if (kind == "length") {
        throw std::invalid_argument("force_constant requires energy per squared length");
    }
    return to_atomic(1, units::Unit(units::Quantity::energy, symbol)) / (scale * scale);
}

std::size_t index(const Json& value, std::size_t size) {
    if (!value.is_number_integer() || value < 0 || value.get<std::uint64_t>() >= size) {
        throw std::invalid_argument("CV index must be an in-range nonnegative integer");
    }
    return value.get<std::size_t>();
}
}  // namespace

Real quantity(const Json& value, const std::string& kind, bool force_constant) {
    check_kind(kind);
    Real result;
    if (value.is_string()) {
        std::istringstream in(value.get<std::string>());
        in.imbue(std::locale::classic());
        std::string symbol;
        std::string extra;
        if (!(in >> result >> symbol) || in >> extra) {
            throw std::invalid_argument("expected a CV number and one unit");
        }
        result *= force_constant ? spring_unit(kind, symbol) : coordinate_unit(kind, symbol);
    } else {
        result = input::number(value, force_constant ? "force_constant" : "CV quantity");
    }
    if (!std::isfinite(result)) { throw std::invalid_argument("nonfinite CV quantity"); }
    if (force_constant && result < 0) { throw std::invalid_argument("force_constant must be nonnegative"); }
    return result;
}

/// Resolve layout, topology, units and derivative support once for a complete CV tree.
class CvRegistry {
   public:
    CvRegistry(bool cartesian, std::size_t ndof, bool periodic)
        : cartesian_(cartesian), ndof_(ndof), periodic_(periodic) {}

    Coordinate parse(const Json& node, unsigned depth = 0) const {
        if (depth > 16) { throw std::invalid_argument("CV nesting exceeds 16"); }
        const auto type   = input::name(node.at("type"), "reaction_coordinate.type");
        auto       result = std::shared_ptr<ScalarCollectiveVariable>(new ScalarCollectiveVariable);
        auto&      cv     = *result;
        cv.ndof_          = ndof_;
        cv.periodic_      = periodic_;
        cv.definition_    = {
            {"type",                   type},
            {"implementation_version", 1   }
        };

        if (type == "coordinate_component") {
            component(node, cv);
        } else if (type == "linear_combination") {
            combination(node, depth, cv);
        } else {
            geometry(type, node, cv);
        }
        return result;
    }

   private:
    using Type = ScalarCollectiveVariable::Type;

    void component(const Json& node, ScalarCollectiveVariable& cv) const {
        input::fields(node, "coordinate_component", {"type", "coordinate_index", "value_kind"});
        if (cartesian_ && periodic_) {
            throw std::invalid_argument("absolute Cartesian CV is undefined under periodic boundaries");
        }
        cv.type_       = Type::component;
        cv.capacity_   = 1;
        cv.affine_     = cartesian_;
        cv.indices_[0] = index(node.at("coordinate_index"), ndof_);
        cv.kind_       = node.value("value_kind", "length");
        check_kind(cv.kind_);
        cv.definition_["coordinate_index"] = cv.indices_[0];
        cv.definition_["value_kind"]       = cv.kind_;
    }

    void combination(const Json& node, unsigned depth, ScalarCollectiveVariable& cv) const {
        input::fields(node, "linear_combination", {"type", "offset", "terms"});
        const auto& terms = node.at("terms");
        if (!terms.is_array() || terms.empty()) {
            throw std::invalid_argument("linear_combination requires nonempty terms");
        }
        cv.type_ = Type::combination;
        for (const auto& term : terms) {
            input::fields(term, "CV term", {"coefficient", "coordinate"});
            const Real coefficient = quantity(term.at("coefficient"), "dimensionless", false);
            auto       child       = parse(term.at("coordinate"), depth + 1);
            if (child->period() != 0) { throw std::invalid_argument("periodic child in linear_combination"); }
            if (cv.terms_.empty()) { cv.kind_ = child->value_kind(); }
            if (cv.kind_ != child->value_kind()) {
                throw std::invalid_argument("incompatible CV value kinds in linear_combination");
            }
            cv.affine_ &= child->supports_affine();
            cv.capacity_ += std::min(child->capacity(), ndof_ - cv.capacity_);
            cv.definition_["terms"].push_back({
                {"coefficient", coefficient        },
                {"coordinate",  child->definition()}
            });
            cv.terms_.push_back({coefficient, std::move(child)});
        }
        if (node.contains("offset")) { cv.offset_ = quantity(node.at("offset"), cv.kind_, false); }
        cv.definition_["offset"]     = cv.offset_;
        cv.definition_["value_kind"] = cv.kind_;
    }

    void geometry(const std::string& type, const Json& node, ScalarCollectiveVariable& cv) const {
        struct Registration {
            const char* name;
            Type        id;
            std::size_t count;
            const char* kind;
            bool        check_sine;
        };
        constexpr Registration types[] = {
            {"distance",              Type::distance,   2, "length", false},
            {"distance_difference",   Type::difference, 3, "length", false},
            {"angle",                 Type::angle,      3, "angle",  true },
            {"dihedral",              Type::dihedral,   4, "angle",  true },
            {"signed_plane_distance", Type::plane,      4, "length", true }
        };
        const auto* entry =
            std::find_if(std::begin(types), std::end(types), [&](const auto& item) { return type == item.name; });
        if (entry == std::end(types)) { throw std::invalid_argument("unknown CV type " + type); }
        if (!cartesian_) { throw std::invalid_argument(type + " requires cartesian_atoms"); }
        cv.type_     = entry->id;
        cv.kind_     = entry->kind;
        cv.capacity_ = 3 * entry->count;
        if (cv.type_ == Type::dihedral) { cv.period_ = units::two_pi; }
        if (entry->check_sine) {
            input::fields(node, entry->name, {"type", "atoms", "geometry_epsilon", "sine_epsilon"});
            if (node.contains("sine_epsilon")) {
                cv.sine_epsilon_ = quantity(node.at("sine_epsilon"), "dimensionless", false);
            }
            if (!(cv.sine_epsilon_ > 0 && cv.sine_epsilon_ < 1)) {
                throw std::invalid_argument("sine_epsilon outside (0,1)");
            }
            cv.definition_["sine_epsilon"] = cv.sine_epsilon_;
        } else {
            input::fields(node, entry->name, {"type", "atoms", "geometry_epsilon"});
        }
        const auto& atoms = node.at("atoms");
        if (!atoms.is_array() || atoms.size() != entry->count) {
            throw std::invalid_argument("incorrect CV atoms count");
        }
        for (std::size_t i = 0; i < atoms.size(); ++i) {
            cv.indices_[i] = index(atoms[i], ndof_ / 3);
            for (std::size_t j = 0; j < i; ++j) {
                if (cv.indices_[j] == cv.indices_[i]) { throw std::invalid_argument("CV atoms must be distinct"); }
            }
        }
        if (node.contains("geometry_epsilon")) { cv.epsilon_ = quantity(node.at("geometry_epsilon"), "length", false); }
        if (!(cv.epsilon_ > 0)) { throw std::invalid_argument("geometry_epsilon must be positive"); }
        cv.definition_["atoms"]            = atoms;
        cv.definition_["geometry_epsilon"] = cv.epsilon_;
    }

    bool        cartesian_;
    std::size_t ndof_;
    bool        periodic_;
};

Coordinate make_coordinate(const Json& node, const std::string& layout, std::size_t dimension, std::size_t ndof,
                           bool periodic) {
    const bool cartesian = layout == "cartesian_atoms";
    if (!cartesian && layout != "generalized_coordinates") {
        throw std::invalid_argument("unknown coordinate_layout " + layout);
    }
    if (!dimension || !ndof || ndof % dimension || ((cartesian || periodic) && dimension != 3)) {
        throw std::invalid_argument("incompatible CV dimension or layout");
    }
    return CvRegistry(cartesian, ndof, periodic).parse(node);
}
}  // namespace psiqmd::pimd::cv
