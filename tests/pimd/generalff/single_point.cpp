// Test-only JSON driver for cross-code checks of the production single-configuration interface.
#include <iostream>
#include <stdexcept>

#include "core/math/constants.h"
#include "model/ModelFactory.h"

int main() {
    using namespace psiqmd::pimd;
    using input::Json;
    try {
        Json requests;
        std::cin >> requests;
        Json records = Json::array();
        for (const auto& request : requests) {
            auto       model    = create_model(request.at("model"));
            auto       position = model->reference_position();
            const auto cell     = model->reference_cell();
            const Real nm       = 0.1 * units::au_2_ang;
            const Real kj       = 0.001 * units::au_2_j_per_mol;
            if (request.contains("position_nm")) {
                const auto x = request.at("position_nm").get<Array>();
                if (x.size() != position.size()) { throw std::invalid_argument("wrong coordinate count"); }
                for (std::size_t i = 0; i < x.size(); ++i) { position[i] = x[i] / nm; }
            }
            Real  energy = 0;
            Array gradient(position.size());  // [N,3] positive derivative in hartree/bohr
            Array virial(9);                  // [3,3] affine derivative in hartree
            model->evaluate({position, cell}, {energy, gradient, {}, virial, {}});
            for (Real& value : gradient) { value *= -kj / nm; }
            for (Real& value : virial) { value *= kj; }
            for (Real& value : position) { value *= nm; }
            records.push_back({
                {"position_nm", position   },
                {"energy",      energy * kj},
                {"force",       gradient   },
                {"virial",      virial     }
            });
        }
        std::cout << records << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
