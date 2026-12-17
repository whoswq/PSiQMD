// Exercise the factory, subprocess and result parser in one process across successive calls.
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "../check.h"
#include "core/math/constants.h"
#include "core/math/element.h"
#include "model/ModelFactory.h"

namespace {
using namespace psiqmd::pimd;
namespace fs = std::filesystem;

class Workspace {
   public:
    Workspace() {
        auto pattern = (fs::temp_directory_path() / "psipimd qm's test XXXXXX").string();
        if (!mkdtemp(pattern.data())) { throw std::runtime_error("cannot make test directory"); }
        path = pattern;
    }
    ~Workspace() {
        std::error_code ec;
        fs::remove_all(path, ec);
    }
    fs::path path;
};
}  // namespace

int main() {
    Workspace  test;
    const auto source = test.path / "source";
    fs::create_directories(source);
    fs::copy_file(QM_FIXTURE "/init/QM.in.MNDO", test.path / "template.in");
    fs::create_symlink("../template.in", source / "QM.in.MNDO");
    std::ofstream(test.path / "exec.log") << "original";
    fs::create_symlink(test.path / "exec.log", source / "exec.log");
    fs::copy_file(QM_FIXTURE "/init/init.xyz", test.path / "original.xyz");
    fs::create_symlink(test.path / "original.xyz", source / "init.xyz");
    const input::Json section{
        {"type",         "on-the-fly-QM"},
        {"input_folder", source.string()}
    };
    unsetenv("PSND_PYTHON");
    reject("PSND_PYTHON", [&] { create_model(section); });
    setenv("PSND_PYTHON", QM_FIXTURE, 1);
    fs::copy_file(test.path / "original.xyz", source / "other.xyz");
    auto mismatched      = section;
    mismatched["qm_xyz"] = "other.xyz";
    reject("GEOM.read_xyz", [&] { create_model(mismatched); });
    std::ofstream(source / "inline.in") << "[GEOM]\nread_xyz='init.xyz'\nxyz='1\\ncomment\\nH 0 0 0'\n";
    mismatched             = section;
    mismatched["qm_input"] = "inline.in";
    reject("GEOM.xyz", [&] { create_model(mismatched); });
    auto       model  = create_model(section, {test.path.string(), 3});
    const auto system = read_model_system(
        {
            {"reader", "on-the-fly-QM"}
    },
        *model);
    check(system.ndof() == 3 && system.atom_types.at(0) == "H", "QM atom order");
    for (const auto mass : system.physical_mass) {
        check(std::abs(mass * units::au_2_amu - element("H").average_mass_amu) < 1e-14, "QM isotope average");
    }
    const auto initial = model->reference_position();
    check(std::abs(initial[0] - 1) < 1e-14 && std::abs(initial[2] + 2) < 1e-14, "XYZ units");
    auto wrong    = section;
    wrong["rdim"] = 6u;
    reject("dimensions", [&] { create_model(wrong); });
    wrong["qm_xyz"] = "../original.xyz";
    reject("qm_xyz", [&] { create_model(wrong); });
    reject("outside", [&] { create_model(section, {source.string()}); });

    Real              energy = 0;
    Array             gradient(3);
    Array             x{0.25, -1.5, 3};
    ConfigurationView geometry{x, {}, 0, 7, CacheUse::path};
    ModelResult       result{energy, gradient, {}, {}, {}};
    reject("only isolated", [&] { model->evaluate(geometry, {energy, gradient, gradient, {}, {}}); });
    check(!fs::exists(test.path / "qm"), "invalid request started QM");
    model->begin_trajectory(5);
    model->evaluate(geometry, result);
    check(std::abs(energy - 5.65625) < 1e-14 && std::abs(gradient[1] + 1.5) < 1e-14, "QM gradient or energy");
    const auto rank = test.path / "qm/rank_3";
    const auto work = fs::directory_iterator(rank)->path() / "trajectory_5/bead_7/path";
    check(fs::exists(work / "output/interface.ds"), "missing first result");
    check(!fs::is_symlink(work / "input/init.xyz"), "wrote through XYZ symlink");
    check(!fs::is_symlink(work / "input/QM.in.MNDO") && !fs::is_symlink(work / "input/exec.log"),
          "shared template or log symlink");
    check(fs::file_size(test.path / "exec.log") == 8, "modified source log");
    check(create_model(section)->reference_position() == initial, "modified input fixture");

    const auto fail = [&](const char* mode, const char* message) {
        setenv("TEST_QM_MODE", mode, 1);
        energy = 62;
        gradient.assign(3, 57);
        reject<std::runtime_error>(message, [&] { model->evaluate(geometry, {energy, gradient, {}, {}, {}}); });
        check(energy == 62 && gradient == Array(3, 57), "published partial QM fields");
    };
    fail("fail", "status 17");
    fail("missing", "missing or unreadable");
    check(!fs::exists(work / "output/interface.ds"), "old result reused");
    const std::string              ok = "interface.eig psnd_real 1 2.5\ninterface.dE psnd_real 3 1 2 3\n";
    const std::vector<std::string> invalid{"interface.eig psnd_real 1 3.5",
                                           "interface.dE psnd_real 3 1 2 3",
                                           "interface.eig psnd_real 2 1 2",
                                           "interface.eig psnd_int 1 1",
                                           "interface.eig psnd_real 1 nan",
                                           ok + "interface.stat psnd_int 1 1",
                                           ok + ok,
                                           ok + "4",
                                           ok + "interface.dE psnd_real 3 1 2 3",
                                           "interface.eig psnd_real 1 1\ninterface.dE psnd_real 3 1 2",
                                           "interface.eig psnd_real 1 1\ninterface.dE psnd_real 3.0 1 2 3",
                                           "interface.eig psnd_real 1 1\ninterface.dE psnd_real 3 1 2 3garbage",
                                           "interface.eig psnd_real 1 1\ninterface.dE psnd_real 3 1 inf 3"};
    for (const auto& payload : invalid) {
        setenv("TEST_QM_PAYLOAD", payload.c_str(), 1);
        fail("payload", "QM evaluation failed");
    }
    setenv("TEST_QM_PAYLOAD", "interface.eig kids_real 1 2.5", 1);
    model->evaluate(geometry, {energy, {}, {}, {}, {}});
    check(energy == 2.5 && gradient == Array(3, 57), "energy-only changed gradient");
    setenv("TEST_QM_PAYLOAD", "interface.eig kids_real 1 7\ninterface.dE kids_real 3 4 5 6", 1);
    model->evaluate(geometry, {energy, gradient, {}, {}, {}});
    check(energy == 7 && gradient == Array{4, 5, 6}, "legacy result");
}
