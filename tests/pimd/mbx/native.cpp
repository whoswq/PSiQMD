// Use the MBX filename overload to check the adapter's in-memory configuration.
#include "native.h"

#include <bblock/system.h>
#include <io_tools/read_nrg.h>

Reference native_reference(const std::string& nrg, std::string json) {
    std::vector<bblock::System> systems;
    tools::ReadNrg(nrg.c_str(), systems);
    auto& system = systems.at(0);
    system.SetUpFromJson(json.data());
    Reference result;
    result.twobody_cutoff = system.GetJsonConfig().at("MBX").at("twobody_cutoff").get<double>();
    result.position       = system.GetRealXyz();
    result.box            = system.GetBox();
    result.energy         = system.Energy(true);
    result.gradient       = system.GetRealGrads();
    result.virial         = system.GetVirial();
    return result;
}
