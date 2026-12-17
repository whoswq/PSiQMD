# PSiQMD 模块与构建目标

[项目地图](../../../PSiQMD.md)按任务列出源码和验证入口。顶层 [CMake](../../../CMakeLists.txt) 负责选择模块和设置输出路径。NAD 和 PIMD 共用第三方依赖和仓库版本信息，各自管理输入、MPI、随机流、物理模型、求解器和文件格式，互不包含头文件或链接实现库。

## 程序入口

| 入口所在目录 | 使用 `cmake -S . -B build` 时的可执行文件 |
| --- | --- |
| `src/nad/cpprun/` | `build/psinad`、`build/psidyn`、`build/psisamp` |
| `src/nad/cpprun/` | `build/psinad_mpi`、`build/psidyn_mpi`、`build/psisamp_mpi` |
| `src/pimd/cpprun/` | `build/psipimd` |

示例使用的构建目录为 `build/`，也可用 `cmake -B` 指定。程序安装到前缀下的 `bin/`。默认启用两个模块。[只构建 NAD](../../modules/nad/doc_guide/installation.md) 时设 `PSIPIMD_BUILD=OFF`。[单独安装 PIMD](../../modules/pimd/doc_guide/startup.md#build-and-install) 时使用 `--component pimd`。

## 源码与依赖

### NAD

[构建目标](../../../src/nad/CMakeLists.txt)使用 `src/nad/` 下的 `core/`、`kernels/`、`models/`、`solvers/` 和 `cpprun/`。模型由[模型工厂](../../../src/nad/models/src/ModelFactory.cpp)选择。使用 [MPI 入口](../../../src/nad/cpprun/psinad_mpi.cpp)时，请按 [NAD 的并行和随机流约定](../../modules/nad/doc_design/overview.md#mpi-and-trajectory-state)判断不同进程数下的结果能否比较。

### PIMD

| 目录 | 当前内容 |
| --- | --- |
| [cpprun/](../../../src/pimd/cpprun/psipimd.cpp) | 主程序解析命令行并创建 MPI 会话。Simulation 负责初始化、执行和结束计算 |
| [core/](../../../src/pimd/core/) | 提供布局校验、并行运行、体系、状态、输入、求值、轨迹控制、随机流和文件读写接口 |
| [model/](../../../src/pimd/model/ModelFactory.cpp) | 绑定六种小分子势、GeneralFF、周期对势、柔性水、解析势和可选外部势，按需计算导数 |
| [solver/](../../../src/pimd/solver/SolverFactory.cpp) | 组装单珠经典 MD 轨迹，实现 NVE、NVT 和 NPT 更新。闭合路径支持 NVT 和 NPT，与经典 MD 共用调度、热浴、压浴和 [NVT](../../../src/pimd/solver/integrator/NvtSplitting.h)、[NPT](../../../src/pimd/solver/integrator/NptSplitting.h) 分裂模板 |

[势能接口](../../../src/pimd/core/evaluation/AbstractModel.h)和[求解器执行接口](../../../src/pimd/core/control/AbstractSolver.h)属于 `core/`。各实现自行解析专用参数并管理状态。注册方式见[模块分工](../../modules/pimd/doc_design/architecture-zh.md)，可运行的模型与方法见[迁移进度](../../modules/pimd/doc_design/migration-zh.md)。`psipimd` 支持[四种并行布局](../../modules/pimd/doc_guide/startup.md#choose-a-layout)和[经典 MD](../../modules/pimd/doc_guide/md.md)。[MD 文件](../../modules/pimd/doc_design/md-files.md)按轨迹选择格式。普通定盒模拟使用版本 3，NPT 模拟以及固定其导入晶胞的模拟使用版本 4。每个轨迹组的组根独立读写串行 HDF5。

### PIMD 的构建目标

[PIMD 构建文件](../../../src/pimd/CMakeLists.txt)单独管理 Fortran 后端和串行 HDF5 依赖。构建 `psipimd` 无需 NAD。`pimd` 安装组件包含 `bin/psipimd`、[nlohmann JSON 许可](../../../thirdpart/nlohmann_json/LICENSE.MIT)、[内嵌 Abseil 代码的许可](../../../thirdpart/nlohmann_json/LICENSE.Apache-2.0)和 [HighFive 许可](../../../thirdpart/HighFive/LICENSE)。

| 目标 | 职责 | 主要依赖 |
| --- | --- | --- |
| `psipimd` | Simulation 构造模型和求解器 | `pimd_evaluation`、`pimd_models`、`pimd_solvers`、gflags、glog 和仓库版本信息 |
| `pimd_solvers`、`pimd_models` | 分别按方法名和模型名登记工厂 | 各自目录中的实现目标 |
| `pimd_md` | 组装经典 MD 轨迹 | `pimd_md_io` |
| `pimd_md_io` | 解析 MD 参数，管理 MD 文件格式、轨迹和检查点 | `pimd_md_dynamics`、`pimd_initialization`，私有依赖 `pimd_io` |
| `pimd_md_dynamics` | [MD 参数与轨迹状态](../../../src/pimd/solver/md/MdSolverState.h)的准备和检查，velocity Verlet、BAOAB、OBABO 和[经典 NPT](../../modules/pimd/doc_design/solvers/npt.md) 整步更新 | `pimd_barostat` |
| `pimd_barostat` | 压力估计、活塞、晶胞与粒子的耦合传播 | `pimd_thermostat` |
| `pimd_initialization`、`pimd_thermostat` | 笛卡尔初态与调度参数、Langevin 参数与动量更新 | `pimd_core` |
| `pimd_pathintegral` | 组装[闭合路径轨迹](../../modules/pimd/doc_design/solvers/pathintegral.md) | `pimd_pathintegral_io` |
| `pimd_pathintegral_io` | 解析路径积分参数，导入初态并写出版本 5 文件 | `pimd_pathintegral_dynamics`、`pimd_initialization`，私有依赖 `pimd_io` |
| `pimd_pathintegral_dynamics` | 路径表示、作用量、积分器、压力与估计量 | `pimd_barostat`、`pimd_bias`，非均匀简正模使用仓库内 Eigen |
| `pimd_bias` | [单插入伞形偏置](../../modules/pimd/doc_design/solvers/umbrella.md)及物理力投影 | `pimd_cv` |
| `pimd_cv` | [标量集体变量](../../modules/pimd/doc_design/solvers/cv.md)及其导数 | `pimd_core` |
| `pimd_pair`、`pimd_water` | [周期对势、双盒 LJ 和柔性水](../../modules/pimd/doc_design/model/builtins.md) | `pimd_core`、`pimd_periodic`，水还使用 `pimd_electrostatics` |
| `pimd_analytic` | 一维多项式势、余弦势和 OHO 势 | `pimd_core` |
| `pimd_generalff` | [GeneralFF](../../modules/pimd/doc_design/model/generalff.md) 拓扑读取、成键项与非键项 | `pimd_core`、`pimd_periodic`、`pimd_electrostatics` |
| `pimd_periodic` | 周期体系邻居表 | `pimd_core` |
| `pimd_mbx`、`pimd_pace`、`pimd_python`、`pimd_qm` | [可选外部势](../../modules/pimd/doc_guide/external.md)，由各自的构建选项启用 | MBX 使用外部安装，PACE 默认使用仓库中的 libpace。Python 回调与 PyOpenMM 共用嵌入式解释器，QM 使用独立子进程 |
| `pimd_electrostatics` | 直接 Ewald 和可选的压缩 PME | `pimd_core`、`pimd_periodic`。启用 `PSIPIMD_ENABLE_HELPME` 时使用仓库内的 [helPME](../../../thirdpart/helpme/)、系统 FFTW 和 OpenMP，并安装 [helPME 许可](../../../thirdpart/helpme/LICENSE) |
| `pimd_pes` | 小分子势能、梯度和 Hessian 适配 | `pimd_core` 和 Fortran 静态库 `pimd_molecular_kernels` |
| `pimd_io` | 串行文件、属性、数据集和序列读写 | `pimd_core`、HighFive 和串行 HDF5 |
| `pimd_parallel` | `core/parallel/MpiRuntime.cpp` 管理 MPI 会话、通信域和珠子分片 | MPI |
| `pimd_core` | 通用输入和布局解析、快照、体系、周期晶胞几何、最近像搜索、本地求值和轨迹控制 | 输入接口使用[仓库内的 nlohmann JSON 3.12.0](../../../thirdpart/nlohmann_json/include/nlohmann/json.hpp)，可独立于 MPI、HDF5 和具体实现编译 |
| `pimd_evaluation` | [Simulation](../../../src/pimd/cpprun/Trajectories.cpp) 按批分配轨迹，协调组内求值 | `pimd_core`、`pimd_parallel` |

## 验证入口

[测试目录](../../../tests/CMakeLists.txt)按模块组织。启用 `BUILD_TESTS` 后，可分别查阅 [NAD 验证流程](../../modules/nad/doc_develop/runbooks/validation.md)和 [PIMD 构建与检查命令](../../modules/pimd/doc_design/runtime.md#failure-handling-and-checks)。
