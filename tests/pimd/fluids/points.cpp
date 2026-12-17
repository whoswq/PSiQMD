// Atomic-unit test driver. Each request reuses one model across a sequence of geometries.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

#include "../check.h"
#include "model/ModelFactory.h"

namespace {
using namespace psiqmd::pimd;
using input::Json;

Json evaluate(AbstractModel& model, const Array& r, const Array& h) {
    const Real missing = std::numeric_limits<Real>::quiet_NaN();
    Real       energy  = missing;
    Array      g(r.size(), missing);
    Array      d(h.empty() ? 0 : 9, missing);

    const auto same  = [](Real a, Real b) { return std::abs(a - b) <= 1e-12 * (1 + std::abs(b)); };
    Real       value = missing;
    model.evaluate({r, h}, {value, {}, {}, {}, {}});
    model.evaluate({r, h}, {energy, g, {}, d, {}});
    check(same(value, energy), "energy-only call");
    Array gradient(r.size(), missing);
    model.evaluate({r, h}, {value, gradient, {}, {}, {}});
    check(same(value, energy) && std::equal(g.begin(), g.end(), gradient.begin(), same), "gradient-only call");
    Array derivative(d.size(), missing);
    model.evaluate({r, h}, {value, {}, {}, derivative, {}});
    check(same(value, energy) && std::equal(d.begin(), d.end(), derivative.begin(), same), "virial-only call");
    return {
        {"energy",   energy},
        {"gradient", g     },
        {"virial",   d     }
    };
}

Json run(const Json& request) {
    const auto& section = request.at("model");
    auto        model   = create_model(section);
    const Json  reader  = {
        {"reader", section.at("type")}
    };
    const auto system  = read_model_system(request.value("system", reader), *model);
    const auto initial = model->reference_position();
    const auto cell    = model->reference_cell();
    model->validate_layout({
        system.ndof(), 3, !cell.empty(), {true, false, !cell.empty()}
    });
    Json results = Json::array();
    for (const auto& point : request.at("points")) {
        if (point.value("reset", false)) { model->reset_evaluation_cache(); }
        const auto h = point.value("cell", cell);
        model->validate_cell(h);
        results.push_back(evaluate(*model, point.value("position", initial), h));
    }
    return {
        {"cutoff",      model->parameters().at("r_cutoff")  },
        {"points",      results                             },
        {"mass",        system.physical_mass                },
        {"cell",        cell                                },
        {"position",    initial                             },
        {"coefficient", model->cutoff_pressure_coefficient()}
    };
}
}  // namespace

int main() {
    Json requests;
    std::cin >> requests;
    Json output = Json::array();
    for (const auto& request : requests) {
        try {
            output.push_back(run(request));
        } catch (const std::exception& e) {
            output.push_back({
                {"error", e.what()}
            });
        }
    }
    std::cout << output.dump() << '\n';
}
