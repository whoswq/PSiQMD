#include "model/qm/QmModel.h"

#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <toml.hpp>
#include <vector>

#include "core/math/constants.h"
#include "core/math/element.h"

namespace psiqmd::pimd {

namespace {
namespace fs = std::filesystem;

std::string option(const input::Json& section, const char* key, const char* fallback) {
    const auto value = input::name(section.value(key, input::Json(fallback)), key);
    if (value.find('\0') != std::string::npos) { throw std::invalid_argument(std::string("NUL in ") + key); }
    return value;
}

std::string filename(const input::Json& section, const char* key, const char* fallback) {
    const auto value = option(section, key, fallback);
    if (value != fs::path(value).filename() || value == "." || value == "..") {
        throw std::invalid_argument(std::string(key) + " must be a file name inside input_folder");
    }
    return value;
}

void read_geometry(const fs::path& path, System& system, Array& position) {
    std::ifstream file(path);
    std::string   line;
    std::getline(file, line);
    std::istringstream header(line);
    int                atoms = 0;
    std::string        extra;
    if (!(header >> atoms) || atoms <= 0 || (header >> extra) || !std::getline(file, line)) {
        throw std::invalid_argument("invalid QM XYZ header in " + path.string());
    }
    system.dimension = 3;
    for (int i = 0; i < atoms; ++i) {
        if (!std::getline(file, line)) { throw std::invalid_argument("truncated QM XYZ " + path.string()); }
        std::istringstream row(line);
        std::string        symbol;
        row >> symbol;
        const auto& atom = element(symbol);
        system.atom_types.emplace_back(atom.symbol);
        system.physical_mass.insert(system.physical_mass.end(), 3, atom.average_mass_amu / units::au_2_amu);
        for (int j = 0; j < 3; ++j) {
            Real x;
            if (!(row >> x) || !std::isfinite(x / units::au_2_ang)) {
                throw std::invalid_argument("invalid QM XYZ coordinate in row " + std::to_string(i + 1));
            }
            position.push_back(x / units::au_2_ang);
        }
    }
    if (file >> extra) { throw std::invalid_argument("extra rows in QM XYZ " + path.string()); }
    system.validate();
}

void write_geometry(const fs::path& path, const System& system, ConstView position) {
    std::ofstream file(path);
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file << system.atom_types.size() << "\nPSiQMD (angstrom)\n"
         << std::setprecision(std::numeric_limits<Real>::max_digits10);
    for (std::size_t i = 0; i < system.atom_types.size(); ++i) {
        file << system.atom_types[i];
        for (int j = 0; j < 3; ++j) { file << ' ' << position[3 * i + j] * units::au_2_ang; }
        file << '\n';
    }
    file.close();
}

// Set the child's working directory without changing the MPI process or invoking a shell.
void launch(const fs::path& directory, std::vector<std::string> arguments) {
    std::vector<char*> argv;
    for (auto& argument : arguments) { argv.push_back(argument.data()); }
    argv.push_back(nullptr);

    posix_spawn_file_actions_t actions;
    int                        error = posix_spawn_file_actions_init(&actions);
    if (error) { throw std::system_error(error, std::generic_category(), "spawn setup"); }
    error = posix_spawn_file_actions_addchdir_np(&actions, directory.c_str());
    pid_t pid;
    if (!error) { error = posix_spawn(&pid, argv.front(), &actions, nullptr, argv.data(), environ); }
    posix_spawn_file_actions_destroy(&actions);
    if (error) { throw std::system_error(error, std::generic_category(), "launch QM.py"); }

    int status;
    while (waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR) { throw std::system_error(errno, std::generic_category(), "wait for QM.py"); }
    }
    if (!WIFEXITED(status)) { throw std::runtime_error("QM.py terminated abnormally"); }
    if (WEXITSTATUS(status)) {
        throw std::runtime_error("QM.py exited with status " + std::to_string(WEXITSTATUS(status)));
    }
}

template <class T>
T read_value(std::istream& input, const std::string& key) {
    std::string token;
    input >> token;
    std::istringstream field(token);
    T                  value;
    if (!(field >> value) || !field.eof() || !std::isfinite(value)) {
        throw std::runtime_error("invalid or truncated " + key);
    }
    return value;
}

void read_result(const fs::path& path, std::size_t ndof, ModelResult result) {
    std::ifstream file(path);
    if (!file) { throw std::runtime_error("missing or unreadable interface.ds"); }
    bool        have_status    = false;
    bool        have_energy    = false;
    bool        have_gradient  = false;
    bool        in_extra_block = false;
    Real        energy         = 0;
    Array       gradient;
    std::string key;
    while (file >> key) {
        // The common driver can also emit unrelated electronic observables.
        if (key != "interface.eig" && key != "interface.dE" && key != "interface.stat") {
            if (key.rfind("interface.", 0) == 0) { in_extra_block = true; }
            if (!in_extra_block) { throw std::runtime_error("unexpected data in interface.ds"); }
            std::string rest;
            std::getline(file, rest);
            continue;
        }
        in_extra_block = false;
        std::string type;
        file >> type;
        const auto count = read_value<std::size_t>(file, key);
        if (key == "interface.stat") {
            if (have_status || (type != "psnd_int" && type != "kids_int") || count != 1 ||
                read_value<int>(file, key) != 0) {
                throw std::runtime_error("invalid or failed interface.stat");
            }
            have_status = true;
            continue;
        }
        const bool scalar = key == "interface.eig";
        if (scalar ? have_energy : have_gradient) { throw std::runtime_error("duplicate " + key); }
        if ((type != "psnd_real" && type != "kids_real") || count != (scalar ? 1 : ndof)) {
            throw std::runtime_error("invalid type or length for " + key);
        }
        if (scalar) {
            energy      = read_value<Real>(file, key);
            have_energy = true;
        } else {
            gradient.resize(ndof);
            for (auto& x : gradient) { x = read_value<Real>(file, key); }
            have_gradient = true;
        }
    }
    if (file.bad() || !have_energy || (!result.gradient.empty() && !have_gradient)) {
        throw std::runtime_error("incomplete energy or gradient in interface.ds");
    }
    // Publish neither field until all required blocks and the process status are valid.
    result.energy = energy;
    if (!result.gradient.empty()) { std::copy(gradient.begin(), gradient.end(), result.gradient.begin()); }
}

const char* purpose(CacheUse use) {
    switch (use) {
        case CacheUse::shared:
            return "shared";
        case CacheUse::path:
            return "path";
        case CacheUse::probe:
            return "probe";
        case CacheUse::measurement:
            return "measurement";
    }
    throw std::logic_error("unknown QM evaluation purpose");
}

std::string read_text(const fs::path& path) {
    std::ifstream file(path);
    if (!file) { throw std::runtime_error("cannot read " + path.string()); }
    file.exceptions(std::ios::badbit);
    return {std::istreambuf_iterator<char>(file), {}};
}

// The QM.py reader gives inline xyz precedence over read_xyz. Either an inline
// geometry or a different file can produce plausible forces at the wrong point.
void validate_template(const std::string& text, const std::string& xyz) {
    const auto config = toml::parse_str(text);
    if (config.contains("GEOM") && config.at("GEOM").is_table()) {
        const auto& geometry = config.at("GEOM");
        if (!geometry.contains("xyz") && geometry.contains("read_xyz") && geometry.at("read_xyz").is_string()) {
            const fs::path file(geometry.at("read_xyz").as_string());
            if (file == xyz || file == fs::path(".") / xyz) { return; }
        }
    }
    throw std::invalid_argument("QM input must use GEOM.read_xyz matching qm_xyz and omit inline GEOM.xyz");
}

// Dereference regular file links into independent copies. Never allow a linked
// directory to alias another bead's inputs or make the traversal recursive.
void copy_template(const fs::path& source, const fs::path& target) {
    fs::create_directory(target);
    for (const auto& item : fs::directory_iterator(source)) {
        const auto copy = target / item.path().filename();
        if (item.is_regular_file()) {
            fs::copy_file(item.path(), copy);
        } else if (!item.is_symlink() && item.is_directory()) {
            copy_template(item.path(), copy);
        } else {
            throw std::invalid_argument("unsupported QM template entry " + item.path().string());
        }
    }
}
}  // namespace

QmModel::QmModel(const input::Json& section, const ModelContext& context) {
    input::fields(section, "model",
                  {"type", "qm_type", "qm_input", "input_folder", "qm_xyz", "try_level", "rdim", "Ndim"});
    const char* scripts = std::getenv("PSND_PYTHON");
    if (!scripts || !*scripts || !fs::is_regular_file(fs::path(scripts) / "QM.py")) {
        throw std::invalid_argument("PSND_PYTHON must point to a directory containing QM.py");
    }
    script_          = fs::canonical(fs::path(scripts) / "QM.py");
    source_          = fs::canonical(option(section, "input_folder", "./init"));
    input_           = filename(section, "qm_input", "QM.in.MNDO");
    xyz_             = filename(section, "qm_xyz", "init.xyz");
    solver_          = option(section, "qm_type", "mndo");
    const auto level = input::interval(section, "try_level");
    level_           = std::to_string(level);
    if (input_ == xyz_ || !fs::is_regular_file(source_ / input_) || !fs::is_regular_file(source_ / xyz_)) {
        throw std::invalid_argument("qm_input and qm_xyz must be distinct files in input_folder");
    }
    parent_ = fs::weakly_canonical(
        fs::absolute(fs::path(context.directory) / "qm" / ("rank_" + std::to_string(context.rank))));
    if (std::mismatch(source_.begin(), source_.end(), parent_.begin(), parent_.end()).first == source_.end()) {
        throw std::invalid_argument("QM workspace must be outside input_folder");
    }
    read_geometry(source_ / xyz_, system_, reference_);
    if ((section.contains("rdim") && input::count(section.at("rdim"), "rdim") != system_.ndof()) ||
        (section.contains("Ndim") && input::count(section.at("Ndim"), "Ndim") != 3)) {
        throw std::invalid_argument("QM dimensions must match the XYZ geometry");
    }
    const auto text = read_text(source_ / input_);
    validate_template(text, xyz_);
    parameters_ = {
        {"type",         "on-the-fly-QM" },
        {"qm_type",      solver_         },
        {"qm_input",     input_          },
        {"qm_xyz",       xyz_            },
        {"try_level",    level           },
        {"input_folder", source_.string()},
        {"script",       script_.string()},
        {"input_text",   text            }
    };
}

input::Json QmModel::ensemble_parameters() const {
    auto data      = parameters_;
    data["driver"] = read_text(script_);
    return data;
}

void QmModel::validate_layout(const EvaluationLayout& layout) const {
    if (layout.dimension != 3 || layout.ndof != system_.ndof() || layout.has_cell) {
        throw std::invalid_argument("QM requires the isolated XYZ system");
    }
}

void QmModel::validate_system(const System& system) const {
    system.validate();
    if (system.dimension != 3 || system.atom_types != system_.atom_types || system.ndof() != system_.ndof()) {
        throw std::invalid_argument("QM requires the XYZ atom order");
    }
}

fs::path QmModel::workspace(const ConfigurationView& configuration) {
    if (run_.empty()) {
        fs::create_directories(parent_);
        auto pattern = (parent_ / "run_XXXXXX").string();
        if (!mkdtemp(pattern.data())) {
            throw std::system_error(errno, std::generic_category(), "create QM workspace");
        }
        run_ = pattern;
    }
    const auto work = run_ / ("trajectory_" + std::to_string(trajectory_)) /
                      ("bead_" + std::to_string(configuration.bead)) / purpose(configuration.use);
    if (fs::create_directories(work)) {
        copy_template(source_, work / "input");
        if (read_text(work / "input" / input_) != parameters_.at("input_text")) {
            throw std::runtime_error("QM template changed during this run");
        }
        fs::create_directory(work / "output");
    }
    return work;
}

void QmModel::evaluate(ConfigurationView configuration, ModelResult result) {
    if (configuration.position.size() != system_.ndof() || !configuration.cell.empty() ||
        (!result.gradient.empty() && result.gradient.size() != system_.ndof()) || !result.virial.empty() ||
        !result.hessian.empty() || !result.cell_derivative.empty()) {
        throw std::invalid_argument("QM supports only isolated single-state energy and gradient");
    }
    for (Real value : configuration.position) {
        if (!std::isfinite(value)) { throw std::invalid_argument("nonfinite QM coordinate"); }
    }
    const auto work   = workspace(configuration);
    const auto output = work / "output";
    const auto file   = output / "interface.ds";
    try {
        fs::remove(file);
        // A previous invocation may have replaced the local geometry or made it read-only.
        fs::remove(work / "input" / xyz_);
        write_geometry(work / "input" / xyz_, system_, configuration.position);
        launch(work / "input", {PSIPIMD_QM_PYTHON, script_.string(), "-t", level_, "-d", output.string(), "-i", input_,
                                "-qm", solver_});
        read_result(file, system_.ndof(), result);
    } catch (const std::exception& error) {
        throw std::runtime_error("QM evaluation failed at " + file.string() + ": " + error.what());
    }
}

}  // namespace psiqmd::pimd
