#include <gflags/gflags.h>

#include <chrono>
#include <cstdio>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>

#include "cpprun/Simulation.h"
#include "version.h"

DECLARE_bool(help);
DEFINE_string(p, "param.json", "JSON input file");
DEFINE_string(d, "default", "Output directory for the snapshot, log and trajectory files");
DEFINE_bool(w, false, "Allow reuse of a directory (must be empty for calculations)");
DEFINE_bool(verbose, false, "Log each rank's trajectory group and bead interval");
DEFINE_bool(timing, false, "Report initialization time in seconds");
DEFINE_string(para_flag, "", "no_para, traj_para, calc_para or hybrid_para (default depends on MPI size)");

namespace {
using psiqmd::pimd::Options;

// Help returns before MPI starts. gflags handles version and invalid flag exits.
std::optional<Options> parse_options(int& argc, char**& argv) {
    gflags::SetVersionString(repo_version);
    gflags::SetUsageMessage(
        "[-p param.json] [-d directory] [-para_flag=mode] [-w] [-verbose] [-timing]\n"
        "Run a calculation with solver.method, or check the parallel layout.");
    gflags::ParseCommandLineNonHelpFlags(&argc, &argv, true);
    if (FLAGS_help) {
        gflags::ShowUsageWithFlagsRestrict(argv[0], __FILE__);
        return std::nullopt;
    }
    gflags::HandleCommandLineHelpFlags();
    if (argc != 1) { throw std::invalid_argument(std::string("unexpected argument ") + argv[1]); }
    Options options{FLAGS_p, FLAGS_d, std::nullopt, FLAGS_w, FLAGS_verbose, FLAGS_timing};
    if (!gflags::GetCommandLineFlagInfoOrDie("para_flag").is_default) { options.mode = FLAGS_para_flag; }
    return options;
}

}  // namespace

int main(int argc, char* argv[]) {
    const auto start = std::chrono::steady_clock::now();
    try {
        const auto options = parse_options(argc, argv);
        if (!options) { return 0; }
        const psiqmd::pimd::MpiSession session(argc, argv);
        psiqmd::pimd::Simulation       simulation;
        if (!simulation.initialize(session, *options, start)) { return 1; }
        const bool success = simulation.execute();
        return simulation.finalize(success) ? 0 : 1;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "psipimd: %s\n", error.what());
        return 1;
    }
}
