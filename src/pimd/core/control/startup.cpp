#include "core/control/startup.h"

#include <glog/logging.h>

#include <array>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <stdexcept>

#include "core/io/input.h"
#include "core/io/snapshot.h"
#include "version.h"

namespace psiqmd::pimd {

namespace {
namespace fs = std::filesystem;

// Validated values shared by all ranks. Ranks per trajectory determines the group layout.
struct RunConfig {
    int  ntraj                = 1;
    int  nbead                = 1;
    int  ranks_per_trajectory = 1;
    bool verbose              = false;
    bool calculation          = false;
};

int ranks_per_trajectory(std::optional<int> ranks, const std::string& mode, int world_size) {
    if (mode == "hybrid_para") {
        if (!ranks) { throw std::invalid_argument("hybrid_para requires ranks_per_trajectory"); }
        return *ranks;
    }
    if (ranks) { throw std::invalid_argument("ranks_per_trajectory is only valid with hybrid_para"); }
    if (mode == "calc_para") { return world_size; }
    if (mode == "no_para" && world_size != 1) { throw std::invalid_argument("no_para requires one MPI process"); }
    if (mode != "no_para" && mode != "traj_para") { throw std::invalid_argument("unknown -para_flag '" + mode + "'"); }
    return 1;
}

RunConfig read_input(const Options& options, int world_size, std::string& snapshot, std::string& mode) {
    try {
        snapshot          = read_snapshot(options.input);
        mode              = options.mode.value_or(world_size == 1 ? "no_para" : "calc_para");
        const auto counts = parse_layout(snapshot);
        const int  ranks  = ranks_per_trajectory(counts.ranks_per_trajectory, mode, world_size);
        checked_group_count(world_size, ranks, counts.ntraj);
        if (counts.calculation && (snapshot.size() > std::numeric_limits<int>::max() ||
                                   options.directory.size() > std::numeric_limits<int>::max())) {
            throw std::invalid_argument("calculation input or directory exceeds MPI count range");
        }
        return {counts.ntraj, counts.nbead, ranks, options.verbose, counts.calculation};
    } catch (const std::exception& error) { throw std::runtime_error(options.input + ": " + error.what()); }
}

// Layout probes retain their root-only snapshot. Calculation ranks parse identical bytes and use
// the same root-selected output path, even if their local command lines differ.
void broadcast_config(RunConfig& config) {
    int values[] = {config.ntraj, config.nbead, config.ranks_per_trajectory, config.verbose, config.calculation};
    MPI_Bcast(values, 5, MPI_INT, 0, MPI_COMM_WORLD);
    config = {values[0], values[1], values[2], values[3] != 0, values[4] != 0};
}

bool prepare_calculation(const Options& options, const MpiSession& session, std::string& snapshot,
                         std::optional<PreparedCalculation>& calculation, PrepareCalculation prepare) {
    std::string directory;
    int         lengths[2]{};
    if (session.rank() == 0) {
        lengths[0] = static_cast<int>(snapshot.size());
        lengths[1] = static_cast<int>(options.directory.size());
    }
    MPI_Bcast(lengths, 2, MPI_INT, 0, MPI_COMM_WORLD);
    if (!on_each_rank(MPI_COMM_WORLD, "calculation input allocation", [&] {
            snapshot.resize(lengths[0]);
            if (session.rank() == 0) {
                directory = options.directory;
            } else {
                directory.resize(lengths[1]);
            }
        })) {
        return false;
    }
    MPI_Bcast(snapshot.data(), lengths[0], MPI_CHAR, 0, MPI_COMM_WORLD);
    MPI_Bcast(directory.data(), lengths[1], MPI_CHAR, 0, MPI_COMM_WORLD);
    return on_each_rank(MPI_COMM_WORLD, "calculation setup", [&] {
        if (!prepare) { throw std::invalid_argument("missing calculation factory"); }
        calculation.emplace(prepare(snapshot, directory));
    });
}

// Five MPI_INT elements per WORLD rank in group, local rank, leader, begin, end order.
using RankLayout = std::array<int, 5>;
static_assert(sizeof(RankLayout) == 5 * sizeof(int));

bool prepare_layout(const MpiSession& session, const RunConfig& config, const TrajectoryGroups& groups,
                    std::vector<RankLayout>& layouts) {
    RankLayout local;
    const bool ready = on_each_rank(MPI_COMM_WORLD, "bead partition", [&] {
        const BeadPartition partition(config.nbead, config.ranks_per_trajectory);
        const auto [begin, end] = partition.range(groups.bead_rank());
        local                   = {groups.group(), groups.bead_rank(), groups.is_leader(), begin, end};
        if (config.verbose && session.rank() == 0) { layouts.resize(session.size()); }
    });
    if (ready && config.verbose) {
        MPI_Gather(local.data(), local.size(), MPI_INT, layouts.data(), local.size(), MPI_INT, 0, MPI_COMM_WORLD);
    }
    return ready;
}

// Own glog on WORLD rank zero until the final output status has been broadcast.
class StartupLog {
   public:
    StartupLog() { google::InitGoogleLogging("psipimd"); }
    ~StartupLog() { google::ShutdownGoogleLogging(); }
    StartupLog(const StartupLog&)            = delete;
    StartupLog& operator=(const StartupLog&) = delete;

    void open(const fs::path& directory) {
        info_             = directory / "psipimd.INFO";
        const auto status = fs::symlink_status(info_);
        if (fs::exists(status) && !fs::is_symlink(status)) {
            throw std::runtime_error("cannot create log link " + info_.string());
        }
        // glog otherwise inherits GLOG_log_link and can replace a file outside -d.
        FLAGS_log_link.clear();
        FLAGS_minloglevel               = google::GLOG_INFO;
        FLAGS_stop_logging_if_full_disk = false;
        FLAGS_alsologtostderr           = false;
        FLAGS_logtostderr               = false;
        FLAGS_logtostdout               = false;
        FLAGS_logbufsecs                = 0;
        FLAGS_timestamp_in_logfile_name = true;
        google::SetLogDestination(google::GLOG_INFO, (directory / "").string().c_str());
        google::SetLogFilenameExtension(".log");
        google::SetStderrLogging(google::GLOG_INFO);
    }

    void flush() const {
        // glog does not propagate file or symlink creation failures through LOG().
        google::FlushLogFiles(google::GLOG_INFO);
        const auto bytes = google::base::GetLogger(google::GLOG_INFO)->LogSize();
        if (!bytes || !fs::is_symlink(info_) || fs::file_size(info_) != bytes) {
            throw std::runtime_error("cannot write startup log " + info_.string());
        }
    }

   private:
    fs::path info_;
};

void log_layout(const MpiSession& session, const std::string& mode, const RunConfig& config,
                const TrajectoryGroups& groups, const std::vector<RankLayout>& layouts) {
    LOG(INFO) << "PSiQMD - Path Integral Molecular Dynamics";
    LOG(INFO) << "Executable                psipimd";
    LOG(INFO) << "Version                   " << repo_version;
    LOG(INFO) << "Parallel mode             " << mode;
    LOG(INFO) << "MPI processes             " << session.size();
    LOG(INFO) << "Trajectory groups         " << groups.groups();
    LOG(INFO) << "Ranks per trajectory      " << config.ranks_per_trajectory;
    LOG(INFO) << "Number of trajectories    " << config.ntraj;
    LOG(INFO) << "Number of beads           " << config.nbead;
    LOG(INFO) << "Trajectory batches        " << groups.batches();
    for (std::size_t rank = 0; rank < layouts.size(); ++rank) {
        const auto& [group, bead_rank, leader, begin, end] = layouts[rank];
        LOG(INFO) << "World rank " << rank << " group " << group << " bead rank " << bead_rank << " leader "
                  << (leader ? "yes" : "no") << " beads [" << begin << ", " << end << ")";
    }
}
}  // namespace

bool initialize(const MpiSession& session, const Options& options, std::chrono::steady_clock::time_point start,
                PrepareCalculation prepare) {
    RunConfig   config;
    std::string snapshot;
    std::string mode;
    if (!on_root(MPI_COMM_WORLD, "input", [&] { config = read_input(options, session.size(), snapshot, mode); })) {
        return false;
    }
    broadcast_config(config);
    std::optional<PreparedCalculation> calculation;
    if (config.calculation && !prepare_calculation(options, session, snapshot, calculation, prepare)) { return false; }

    const TrajectoryGroups  groups(session, config.ranks_per_trajectory, config.ntraj);
    std::vector<RankLayout> layouts;  // [WORLD size] on the verbose root, empty otherwise
    if (!prepare_layout(session, config, groups, layouts)) { return false; }
    if (!on_root(MPI_COMM_WORLD, "snapshot", [&] {
            // Protect previous histories and input snapshots even when a startup probe allows reuse.
            if (calculation && fs::exists(options.directory) && !fs::is_empty(options.directory)) {
                throw std::invalid_argument("calculation requires a new or empty output directory " +
                                            options.directory);
            }
            write_snapshot(options.directory, options.overwrite, snapshot);
        })) {
        return false;
    }

    std::optional<StartupLog> log;
    const bool                ready = on_root(MPI_COMM_WORLD, "log initialization", [&] {
        log.emplace();
        log->open(options.directory);
        log_layout(session, mode, config, groups, layouts);
        if (options.timing) {
            const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
            LOG(INFO) << "Initialization time       " << elapsed.count() << " s";
        }
        log->flush();
    });
    if (!ready) { return false; }
    if (calculation && !calculation->run(groups)) { return false; }
    return on_root(MPI_COMM_WORLD, "log completion", [&] {
        // Announce success on the terminal only after verifying the final file write.
        const char* message = calculation ? calculation->completion_message.c_str()
                                          : "Runtime initialization completed.\nPIMD solver integration pending.";
        google::SetStderrLogging(google::GLOG_ERROR);
        LOG(INFO) << message;
        log->flush();
        std::fprintf(stderr, "%s\n", message);
    });
}

}  // namespace psiqmd::pimd
