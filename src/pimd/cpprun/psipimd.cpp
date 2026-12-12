#include <chrono>
#include <cstdio>
#include <exception>

#include "startup.h"

int main(int argc, char* argv[]) {
    const auto start = std::chrono::steady_clock::now();
    try {
        const auto options = psiqmd::pimd::parse_options(argc, argv);
        if (!options) { return 0; }
        const psiqmd::pimd::MpiSession session(argc, argv);
        return psiqmd::pimd::initialize(session, *options, start) ? 0 : 1;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "psipimd: %s\n", error.what());
        return 1;
    }
}
