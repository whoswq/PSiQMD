#include "psnd/Kernel_Random.h"

#include <cstdint>

#include "psnd/hash_fnv1a.h"
#include "psnd/macro_utils.h"
#include "psnd/vars_list.h"

namespace PROJECT_NS {

Kernel_Random::rng_t                      Kernel_Random::rand_rng;
int                                       Kernel_Random::run_seed = 0;
std::uniform_int_distribution<int>        Kernel_Random::rand_uid{0, 1};     ///< catalog distribution
std::uniform_real_distribution<psnd_real> Kernel_Random::rand_udd{0, 1};     ///< uniform distribution
std::normal_distribution<psnd_real>       Kernel_Random::rand_nd{0.0, 1.0};  ///< normal distribution
std::poisson_distribution<int>            Kernel_Random::rand_pd{1.0};       ///< possion distribution

const std::string Kernel_Random::getName() { return "Kernel_Random"; }

void Kernel_Random::setSeed(int* seed) {
    run_seed = seed[0];
    beginTrajectory(0);
}

void Kernel_Random::beginTrajectory(int trajectory) {
    if (trajectory == 0) {
        // Keep the stream used by existing single-trajectory calculations.
        std::minstd_rand linear(run_seed);
        std::vector<int> seeds(rng_t::state_size);
        for (auto& value : seeds) value = linear();
        std::seed_seq stream(seeds.begin(), seeds.end());
        rand_rng.seed(stream);
    } else {
        std::seed_seq stream{static_cast<std::uint32_t>(run_seed), static_cast<std::uint32_t>(trajectory)};
        rand_rng.seed(stream);
    }
    // A normal distribution can retain a second draw from the previous trajectory.
    rand_nd.reset();
    rand_pd.reset();
    rand_uid.param(uid_range{0, 1});
}

int Kernel_Random::getType() const { return utils::hash(FUNCTION_NAME); }

int Kernel_Random::rand_catalog(int* res_arr, int N, bool reset, int begin, int end) {
    if (reset) rand_uid.param(uid_range{begin, end});
    for (int i = 0; i < N; ++i) { res_arr[i] = rand_uid(rand_rng); }
    return 0;
}

int Kernel_Random::rand_uniform(psnd_real* res_arr, int N, psnd_real sigma) {
    for (int i = 0; i < N; ++i) { res_arr[i] = sigma * rand_udd(rand_rng); }
    return 0;
}

int Kernel_Random::rand_gaussian(psnd_real* res_arr, int N, psnd_real sigma,
                                 psnd_real mu) {  // parse mu after sigma !!!
    for (int i = 0; i < N; ++i) { res_arr[i] = mu + sigma * rand_nd(rand_rng); }
    return 0;
}

int Kernel_Random::rand_exponent(psnd_real* res_arr, int N) {
    psnd_real randu;
    for (int i = 0; i < N; ++i) {
        rand_uniform(&randu);
        res_arr[i] = -std::log(1.0 - randu);
    }
    return 0;
}

int Kernel_Random::rand_poisson(int* res_arr, int N, psnd_real lambda) {
    // when lambda > 10, it can be approximated by rand_gaussian(res_arr, N, sqrt(lambda), lambda);
    rand_pd.param(pd_range{lambda});
    for (int i = 0; i < N; ++i) res_arr[i] = rand_pd(rand_rng);
    return 0;
}

int Kernel_Random::rand_simplex(psnd_real* res_arr, int N, psnd_real constr) {
    for (int i = 1; i < N; ++i) res_arr[i] = rand_udd(rand_rng);
    res_arr[0] = 0;
    std::qsort(res_arr, N, sizeof(*res_arr), [](const void* a, const void* b) {
        psnd_real arg1 = *static_cast<const psnd_real*>(a);
        psnd_real arg2 = *static_cast<const psnd_real*>(b);

        if (arg1 < arg2) return -1;
        if (arg1 > arg2) return 1;
        return 0;
    });
    for (int i = 0; i < N - 1; ++i) { res_arr[i] = res_arr[i + 1] - res_arr[i]; }
    res_arr[N - 1] = 1.0 - res_arr[N - 1];

    if (constr != 1.0)
        for (int i = 1; i < N; ++i) res_arr[i] *= constr;
    return 0;
}

int Kernel_Random::rand_sphere(psnd_real* res_arr, int N, psnd_real constr) {
    psnd_real norm = 0.0;
    for (int i = 0; i < N; ++i) {
        res_arr[i] = rand_nd(rand_rng);
        norm += res_arr[i] * res_arr[i];
    }
    norm = std::sqrt(norm);
    for (int i = 0; i < N; ++i) { res_arr[i] /= norm; }

    if (constr != 1.0)
        for (int i = 0; i < N; ++i) res_arr[i] *= constr;
    return 0;
}

void Kernel_Random::setInputDataSet_impl(std::shared_ptr<DataSet> DS) {
    seed = DS->def(DATA::random::seed);
    if (_param->get_string({"load", "solver.load"}, LOC(), "").find(":continue") !=
        std::string::npos) {  // @TODO! not exactly same!!! @bug?
        if (_param->has_key("seed")) {
            seed[0] = _param->get_int({"seed"}, LOC());
        } 
    }else{
        // 如果指定seed 就用指定的，否则用随机设备生成一个随机seed
        bool user_provided_seed = _param->has_key("seed");
        if (user_provided_seed) {
            seed[0] = _param->get_int({"seed"}, LOC());
        } else {
            std::random_device source;
            seed[0] = source();
        }
    }
    Kernel_Random::setSeed(seed.data());
}

Status& Kernel_Random::initializeKernel_impl(Status& stat) { return stat; }

};  // namespace PROJECT_NS
