// Standalone release-build checks shared by the PIMD contract tests.
#pragma once

#include <iostream>
#include <stdexcept>
#include <string>

namespace {
inline void check(bool condition, const char* what) {
    if (!condition) { throw std::runtime_error(what); }
}

template <class Exception = std::invalid_argument, class F>
void reject(const char* diagnostic, F operation) {
    try {
        operation();
    } catch (const Exception& e) {
        if (std::string(e.what()).find(diagnostic) != std::string::npos) { return; }
        throw;
    }
    throw std::runtime_error(std::string("expected rejection for ") + diagnostic);
}
}  // namespace
