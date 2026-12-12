#include "parameters.h"

#include <gflags/gflags.h>

#include <algorithm>
#include <fstream>
#include <iterator>
#include <limits>
#include <stdexcept>

#include "configor/json.hpp"
#include "version.h"

DECLARE_bool(help);
DEFINE_string(p, "param.json", "JSON input file");
DEFINE_string(d, "default", "Directory for input.json and the startup log");
DEFINE_bool(w, false, "Allow reuse of an existing directory and update input.json");
DEFINE_bool(verbose, false, "Log each rank's trajectory group and bead interval");
DEFINE_bool(timing, false, "Report initialization time in seconds");
DEFINE_string(para_flag, "", "no_para, traj_para, calc_para or hybrid_para (default depends on MPI size)");

namespace psiqmd::pimd {

std::optional<Options> parse_options(int& argc, char**& argv) {
    gflags::SetVersionString(repo_version);
    gflags::SetUsageMessage(
        "[-p param.json] [-d directory] [-para_flag=mode] [-w] [-verbose] [-timing]\n"
        "Initialize PIMD and report the planned layout. No trajectories are propagated.");
    gflags::ParseCommandLineNonHelpFlags(&argc, &argv, true);
    if (FLAGS_help) {
        gflags::ShowUsageWithFlagsRestrict(argv[0], "parameters.cpp");
        return std::nullopt;
    }
    gflags::HandleCommandLineHelpFlags();
    if (argc != 1) { throw std::invalid_argument(std::string("unexpected argument ") + argv[1]); }
    Options options{FLAGS_p, FLAGS_d, std::nullopt, FLAGS_w, FLAGS_verbose, FLAGS_timing};
    if (!gflags::GetCommandLineFlagInfoOrDie("para_flag").is_default) { options.mode = FLAGS_para_flag; }
    return options;
}

namespace {
using Json = configor::json;

bool digit(char c) { return c >= '0' && c <= '9'; }

void read_digits(const std::string& text, std::size_t& pos) {
    if (!digit(text[pos])) { throw std::invalid_argument("expected digits in JSON number"); }
    while (digit(text[pos])) { ++pos; }
}

// The bundled reader accumulates digits in a signed integer before reading the exponent.
// It can overflow and also rejects valid exponents such as 0e-1. In the count-only copy,
// mark these tokens as non-integers. Never use this copy for scientific data or output.
void read_count_token(std::string& text, std::size_t& pos) {
    const auto start = pos;
    if (text[pos] == '-') { ++pos; }
    const auto integer = pos;
    read_digits(text, pos);
    const auto length = pos - integer;
    if (length > 1 && text[integer] == '0') { throw std::invalid_argument("leading zero in JSON number"); }
    if (text[pos] == '.') {
        ++pos;
        read_digits(text, pos);
    }
    const bool exponent = text[pos] == 'e' || text[pos] == 'E';
    if (exponent) {
        ++pos;
        if (text[pos] == '+' || text[pos] == '-') { ++pos; }
        read_digits(text, pos);
    }
    if (exponent || length > std::numeric_limits<int>::digits10 + 1) {
        text.replace(start, 3, "0.0");
        std::fill(text.begin() + start + 3, text.begin() + pos, ' ');
    }
}

void skip_string(const std::string& text, std::size_t& pos) {
    ++pos;
    while (pos < text.size() && text[pos] != '"') {
        if (text[pos] == '\\') { ++pos; }
        ++pos;
    }
    if (pos >= text.size()) { throw std::invalid_argument("unterminated JSON string"); }
    ++pos;
}

// Reject configor extensions, including comments whose unterminated form can hang the reader.
Json count_input(std::string text) {
    constexpr auto spaces   = " \t\r\n";
    char           previous = 0;
    std::size_t    pos      = text.find_first_not_of(spaces);
    while (pos != std::string::npos) {
        const char c = text[pos];
        if (c == '"') {
            skip_string(text, pos);
        } else if (c == '-' || digit(c)) {
            read_count_token(text, pos);
        } else {
            if (c == '/' || c == '+' || ((c == '}' || c == ']') && previous == ',')) {
                throw std::invalid_argument("invalid JSON token at byte " + std::to_string(pos));
            }
            ++pos;
        }
        pos = text.find_first_not_of(spaces, pos);
        if (c == '"' && (previous == '{' || previous == ',') && pos != std::string::npos && text[pos] == '}') {
            throw std::invalid_argument("JSON key requires a value");
        }
        previous = c;
    }
    return Json::parse(text);
}

// The startup path understands both layouts but only these three counts.
// Legacy opendf inputs can use a string for "solver".
std::optional<int> layout_count(const Json& input, const char* section, const char* key) {
    const bool legacy     = input.count("solver_parm");
    const bool structured = input.count(section) && input.at(section).is_object() && input.at(section).count(key);
    if (legacy && structured) {
        throw std::invalid_argument(std::string("cannot combine solver_parm with ") + section + "." + key);
    }
    if (legacy) {
        section = "solver_parm";
        if (!input.at(section).count(key)) { return std::nullopt; }
    } else if (!structured) {
        return std::nullopt;
    }
    const auto& value = input.at(section).at(key);
    if (!value.is_integer() || value.as_integer() <= 0 || value.as_integer() > std::numeric_limits<int>::max()) {
        throw std::invalid_argument(std::string(section) + "." + key + " must be a positive integer in MPI int range");
    }
    return static_cast<int>(value.as_integer());
}

int ranks_per_trajectory(std::optional<int> ranks, const std::string& mode, int world_size) {
    if (mode == "hybrid_para") {
        if (!ranks) { throw std::invalid_argument("hybrid_para requires ranks_per_trajectory"); }
        if (world_size % *ranks != 0) {
            throw std::invalid_argument("ranks_per_trajectory must divide the MPI process count");
        }
        return *ranks;
    }
    if (ranks) { throw std::invalid_argument("ranks_per_trajectory is only valid with hybrid_para"); }
    if (mode == "calc_para") { return world_size; }
    if (mode == "no_para" && world_size != 1) { throw std::invalid_argument("no_para requires one MPI process"); }
    if (mode != "no_para" && mode != "traj_para") { throw std::invalid_argument("unknown -para_flag '" + mode + "'"); }
    return 1;
}

RunConfig parse_config(const std::string& text, const std::string& mode, int world_size, bool verbose) {
    const auto input = count_input(text);
    if (!input.is_object()) { throw std::invalid_argument("expected a JSON object"); }
    if (input.count("solver_parm") && !input.at("solver_parm").is_object()) {
        throw std::invalid_argument("solver_parm must be a JSON object");
    }
    const int ntraj = layout_count(input, "control", "ntraj").value_or(1);
    const int nbead = layout_count(input, "solver", "nbead").value_or(1);
    const int ranks = ranks_per_trajectory(layout_count(input, "parallel", "ranks_per_trajectory"), mode, world_size);
    if (ntraj < world_size / ranks) {
        throw std::invalid_argument("ntraj must be at least the trajectory group count (" +
                                    std::to_string(world_size / ranks) + ")");
    }
    return {ntraj, nbead, ranks, verbose};
}
}  // namespace

RunConfig read_input(const Options& options, int world_size, std::string& snapshot, std::string& mode) {
    std::ifstream input(options.input, std::ios::binary);
    if (!input) { throw std::runtime_error("cannot open " + options.input); }
    try {
        snapshot.assign(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
        mode = options.mode.value_or(world_size == 1 ? "no_para" : "calc_para");
        return parse_config(snapshot, mode, world_size, options.verbose);
    } catch (const std::exception& error) { throw std::runtime_error(options.input + ": " + error.what()); }
}

}  // namespace psiqmd::pimd
