// Native build probe for MBX. Keep this translation unit separate from the kernel.
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#if PSIQMD_PIFS_BODY == 2
#include "potential/2b/mbnrg_2b_A1B2Z2_A1B2Z2_deg4_v1.cpp"
using namespace pifs_2body;
#elif PSIQMD_PIFS_BODY == 3
#include "potential/3b/mbnrg_3b_A1B2_A1B2_A1B2_deg4_v2.cpp"
using namespace pifs_3body;
#else
#include "potential/3b/poly-3b-v2x.h"
#endif
namespace {
using Clock = std::chrono::steady_clock;
#if PSIQMD_PIFS_BODY
double a[3792]{};
std::vector<std::array<double, nsites>> x(16), g(16);
std::vector<double> e(16);
constexpr int group_size = PSIQMD_PIFS_BODY == 2 ? 1 : 4;
void call_gradient() { evaluate<true>(x, g, e, 16, a); }
#else
constexpr int group_size = 8;
alignas(128) double x[36*8], g[36*8], scratch[1457*4], a[1163];

void call_gradient() {
    auto energy = x2o::poly_3b_v2x::eval(a, x, scratch, g);
    if (energy.size() != 8) std::abort();
}

#endif

double measure(int repeats, std::vector<unsigned char>& eviction) {
    // Displace data before the first call of a group. Do not time the displacement.
    volatile unsigned char* data = eviction.data();
    double ns = 0;
    for (int group = 0; group < 48; ++group) {
        for (size_t i = 0; i < eviction.size(); i += 64) data[i] = group;
        const auto start = Clock::now();
        for (int i = 0; i < repeats; ++i) call_gradient();
        ns += std::chrono::duration<double, std::nano>(Clock::now() - start).count();
    }
    return ns / (48 * repeats);
}
}  // namespace

int main(int argc, char** argv) {
    std::cout << std::setprecision(17);
#if PSIQMD_PIFS_BODY
    for (int j = 3789; j < 3792; ++j) a[j] = std::sin(j);
    for (int k = 0; k < 16; ++k)
        for (int j = 0; j < nsites; ++j) x[k][j] = 0.5 + 0.45 * std::cos(j * 0.73 + k);
    for (size_t valid : {1, 13, 16}) {
        evaluate<false>(x, g, e, valid, a);
        if (argc == 1)
            for (size_t k = 0; k < valid; ++k) std::cout << e[k] << '\n';
        evaluate<true>(x, g, e, valid, a);
        if (argc == 1) {
            for (size_t k = 0; k < valid; ++k) {
                std::cout << e[k] << '\n';
                for (double value : g[k]) std::cout << value << '\n';
            }
        }
    }
#else
    for (int frame = 0; frame < 5; ++frame) {
        for (int i = 0; i < 1163; ++i) a[i] = std::sin(i + 0.31 * frame);
        for (int i = 0; i < 36 * 8; ++i)
            x[i] = frame ? 0.5 + 0.45 * std::cos(i * 0.73 + frame) : 0;
        auto energy = x2o::poly_3b_v2x::eval(a, x, scratch, g);
        if (energy.size() != 8) return 1;
        if (argc == 1) {
            for (double value : energy) std::cout << value << '\n';
            for (double value : g) std::cout << value << '\n';
        }
    }
#endif
    if (argc == 1) return 0;
    std::vector<unsigned char> eviction(std::stoul(argv[1]));
    for (int i = 0; i < 16; ++i) call_gradient();
    // Calibrate with groups of one and sixteen calls. Check the actual group separately.
    for (int repeat : {1, 16, group_size}) std::cout << measure(repeat, eviction) << '\n';
}
