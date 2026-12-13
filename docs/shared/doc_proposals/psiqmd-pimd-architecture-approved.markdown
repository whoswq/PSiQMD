# PSiQMD 模块与目录架构

**截至 2026-12-13，NAD 已完成目录迁移和 MPI 恢复，PIMD 已支持小分子经典 MD 和文件续算。** 本文记录各模块的目录、依赖和构建产物。[迁移记录](psiqmd-pimd-migration-zh.md)列出源码对照、验收结果和剩余工作。查找具体入口与测试可用[项目地图](../../../PSiQMD.md)。

## 一、模块边界

PSiQMD 在同一仓库中维护多个独立模块。每个模块在 `src/` 下各有一个一级目录，管理自己的源码、程序入口和运行环境。当前仓库包含两个模块。

| 模块 | 当前实现 | 迁移范围 |
| --- | --- | --- |
| [NAD](../../modules/nad/README.md) | 六个程序支持采样与非绝热动力学 | 原有源码及测试已整体搬移，保留内部组织，恢复原分支创建时的 MPI 和采样行为 |
| [PIMD](../../modules/pimd/README.md) | `psipimd` 检查并行布局或执行经典 MD | 六种分子势能面、两种积分器、HDF5 输出与恢复 |

全同粒子路径积分（identical-particle PIMD）和多电子态 PIMD 暂不纳入 `pimd`。两者的模块归属以后再定，当前不预建目录、适配器或耦合目标。这个范围调整不影响 NAD 已有的多电子态计算。

### 代码依赖

**两个模块各自实现运行逻辑，共用第三方依赖和仓库版本信息。** 两个模块都使用 gflags 和 glog，分别注册命令行选项并配置日志。NAD 沿用原有输入实现，PIMD 使用 nlohmann JSON。

```mermaid
flowchart LR
    N["src/nad/cpprun"] --> NC["NAD 自己的实现"]
    P["src/pimd/cpprun"] --> PC["PIMD 自己的实现"]
    NC --> T["thirdpart/"]
    PC --> T
```

数学工具、物理常数、单位换算、数据容器、MPI 封装、随机数、模型与求解器、输出及重启都留在各模块内。即使功能相近，也先各自维护。等所有功能稳定后，再评估哪些逻辑值得合并。目前不设 `src/common/`，也不设模块之间的 `interface/` 或 `interfaces/` 目录。

顶层 CMake 负责组织构建和指定输出位置。各模块按需链接外部依赖，例如使用 MPI 的目标分别链接 MPI。模块之间不包含对方的头文件，也不链接对方的实现库。`docs/shared/` 仅存放开发规范和跨模块文档。

## 二、迁移后的目录

以下列出前四个阶段涉及的目录和主要接口。`build/` 表示配置时指定的构建目录，图中省略了与迁移无关的现有文件。

```text
PSiQMD/
├── CMakeLists.txt
├── cmake/
├── thirdpart/
├── generate/
├── src/
│   ├── nad/
│   │   ├── core/
│   │   ├── kernels/
│   │   ├── models/
│   │   ├── solvers/
│   │   └── cpprun/
│   └── pimd/
│       ├── solver/          update.h、md/ 和 thermostat/
│       ├── model/           potential.h 和 molecular_pes/
│       ├── core/
│       │   ├── types/       标量、连续数组和视图
│       │   ├── math/        通用数学工具与随机引擎
│       │   ├── state/       体系、初始构型、传播状态、力计算结果和运行进度
│       │   ├── io/          输入解析、原始快照、轨迹文件、检查点、续算和初态导入
│       │   ├── control/     启动、组件选择、时间表和单条轨迹的控制流程
│       │   ├── parallel/    MPI 会话、轨迹分组、批次与珠子分片
│       │   └── evaluation/  本地求值与组内求值调度
│       └── cpprun/
│           └── psipimd.cpp
├── tests/
│   ├── CMakeLists.txt
│   ├── nad/
│   └── pimd/
├── scripts/
│   ├── pimd/
│   └── …                   现有文件和目录原位保留
├── docs/
│   ├── shared/
│   └── modules/
│       ├── nad/
│       └── pimd/
├── wrappers/
│   └── python/
└── build/                  本地构建产物
```

### NAD 保留现有结构

原有 NAD 源码已整体下移一级。例如，模型工厂位于 [ModelFactory.cpp](../../../src/nad/models/src/ModelFactory.cpp)，MPI 入口之一位于 [psinad_mpi.cpp](../../../src/nad/cpprun/psinad_mpi.cpp)。保留现有目录名、文件名、头文件层次和 `PROJECT_NS`。入口使用的辅助文件也随整个 `cpprun/` 目录一起移动。

搬移后已撤销原分支首个提交 `4ed0fb9` 引入的 NAD MPI 改动及相关适配，恢复分支创建时（`6dd5a32`）的实现。恢复范围见[迁移记录](psiqmd-pimd-migration-zh.md)第三节。即使恢复后 NAD 单元测试失败，也不为通过测试重新引入这些改动。

### PIMD 的四个一级目录

| 目录 | 当前内容 |
| --- | --- |
| [cpprun/](../../../src/pimd/cpprun/psipimd.cpp) | 只存放主程序。解析命令行、创建 MPI 会话并调用启动接口 |
| [core/](../../../src/pimd/core/) | 提供通用启动、布局校验、并行运行、体系、状态、输入、求值、轨迹控制、随机流和文件读写接口 |
| [model/](../../../src/pimd/model/registry.cpp) | 绑定单构型势能与导数函数，包含六种小分子力场 |
| [solver/](../../../src/pimd/solver/registry.cpp) | 组装经典 MD 轨迹，实现完整更新与 Langevin 恒温器 |

PIMD 的 `solver/` 和 `model/` 用单数。NAD 沿用原来的 `solvers/` 和 `models/`。PIMD 内部如何分配状态所有权、求值时机和采样职责，见[设计原则](../../modules/pimd/doc_design/architecture-zh.md)。

### 新增模块

新增模块直接放在 `src/<模块名>/`，与 `nad/` 和 `pimd/` 同级。程序入口放在该模块的 `cpprun/`，测试放在 `tests/<模块名>/`。模块内部根据自身需要组织，无须套用另一个模块的目录结构。

## 三、程序入口与构建产物

每个模块维护自己的 `main()`。当前不再保留顶层 `src/cpprun/`。CMake 沿用 C++17，按各模块的入口路径注册程序，将所有可执行文件输出到构建目录根部。

| 入口所在目录 | 使用 `cmake -S . -B build` 时的可执行文件 |
| --- | --- |
| `src/nad/cpprun/` | `build/psinad`、`build/psidyn`、`build/psisamp` |
| `src/nad/cpprun/` | `build/psinad_mpi`、`build/psidyn_mpi`、`build/psisamp_mpi` |
| `src/pimd/cpprun/` | `build/psipimd` |

源码移动后，原有六个 NAD 程序的调用路径保持不变。单独构建 `psipimd` 时只编译 PIMD 及其所需依赖。选用其他构建目录时同样直接在该目录下生成程序。安装时仍使用安装前缀下的 `bin/`。默认同时启用两个模块。[仅构建 NAD](../../modules/nad/doc_guide/installation.md) 时可设 `PSIPIMD_BUILD=OFF`。[单独安装 PIMD](../../modules/pimd/doc_guide/startup.md#build-and-install) 时使用 `--component pimd`。

### PIMD 的构建目标

[PIMD 构建文件](../../../src/pimd/CMakeLists.txt)单独管理 Fortran 后端和串行 HDF5 依赖。构建 `psipimd` 无需 NAD。`pimd` 安装组件包含 `bin/psipimd`、[nlohmann JSON 许可](../../../thirdpart/nlohmann_json/LICENSE.MIT)和 [HighFive 许可](../../../thirdpart/HighFive/LICENSE)。

| 目标 | 职责 | 主要依赖 |
| --- | --- | --- |
| `psipimd` | 主程序将求解器准备函数传给通用启动流程 | `pimd_solvers`、gflags、glog 和仓库版本信息 |
| `pimd_solvers`、`pimd_models` | 分别按方法名和模型名登记工厂 | 各自目录中的实现目标 |
| `pimd_md` | 组装经典 MD 轨迹 | `pimd_evaluation`、`pimd_md_io` |
| `pimd_md_io` | 解析 MD 参数，管理 MD 文件格式、轨迹和检查点 | `pimd_md_dynamics`、`pimd_initialization`、`pimd_io`、`pimd_models` |
| `pimd_pes` | 小分子势能、梯度和 Hessian 适配 | `pimd_core` 和 Fortran 静态库 `pimd_molecular_kernels` |
| `pimd_io` | 串行文件、属性、数据集和序列读写 | `pimd_core`、HighFive 和串行 HDF5 |
| `pimd_parallel` | `core/parallel/runtime.cpp` 管理 MPI 会话、通信域和珠子分片 | MPI |
| `pimd_core` | 通用输入和布局解析、快照、体系、本地求值和轨迹控制 | 输入接口使用[仓库内的 nlohmann JSON 3.11.3](../../../thirdpart/nlohmann_json/include/nlohmann/json.hpp)，可独立于 MPI、HDF5 和具体实现编译 |
| `pimd_evaluation` | `core/evaluation/group.cpp` 按批调度轨迹，协调组根与工作进程 | `pimd_core`、`pimd_parallel` |

## 四、测试与脚本

- `tests/` 下的子目录与 `src/` 的模块一一对应。现有 NAD 测试、样例输入及辅助文件归入 `tests/nad/`。各模块自行组织端到端测试。顶层 `tests/CMakeLists.txt` 负责注册，不另建公共测试或集成测试目录。
- 启用 `BUILD_TESTS` 后，[pimd_tests](../../../tests/pimd/CMakeLists.txt) 汇总构建启动、分片、并行求值和本地接口测试所需的程序。测试替身保留在 `tests/pimd/`，验收命令见[运行时设计](../../modules/pimd/doc_design/runtime.md#failure-handling-and-checks)。
- `scripts/` 只新增 `scripts/pimd/` 存放 PIMD 脚本。其他脚本及子目录保持原有路径、名称和内容，不集中搬入 `scripts/nad/`。

## 五、迁移范围

NAD 的工作限于整体搬移、恢复分支创建时的 MPI 行为，以及必要的构建和路径调整。PIMD 的并行方案独立保留。`psipimd` 对布局输入只执行启动检查，对完整输入执行[经典 MD](../../modules/pimd/doc_design/solvers/md.md)。

同一个 `psipimd` 入口支持串行（`no_para`）、轨迹并行（`traj_para`）、单条轨迹内并行（`calc_para`）和混合并行（`hybrid_para`）。已验证的用法见[启动指南](../../modules/pimd/doc_guide/startup.md)。第三阶段的库沿用相同的分组和分片规则，由测试程序组装和调用。

下图表示迁移进度。实线连接已完成的工作，虚线指向待迁入的功能。

```mermaid
flowchart TD
    N1["NAD 整体移入 src/nad"] --> N2["恢复分支创建时的 MPI 实现和配套行为"]
    N2 --> N3["核对六个 NAD 程序的构建位置"]
    P1["阶段 1 启动与 MPI 分组"] --> P2["阶段 3.1 至 3.5 数据、函数绑定、控制与输入"]
    P2 --> P3["阶段 3.6 至 3.7 组内求值、随机流、输出进度与内存恢复"]
    P3 --> F["HDF5 输出与文件续算"]
    P3 --> P4["阶段 4 经典 MD 与基础力场"]
    P4 -.-> P5["阶段 5 常规 PIMD"]
    P5 -.-> P6["阶段 6 MT-PIMD、Gibbs 等方法"]
```

对照[第三阶段批准方案原文](../../modules/pimd/doc_proposals/solvers/stage-3-approved-zh.md)时，可按阶段编号在[接口与验证范围](../../modules/pimd/doc_design/contracts-zh.md)中查找实现和测试。启动流程、并行布局、输入输出示例与测试矩阵见[迁移记录](psiqmd-pimd-migration-zh.md)第五至八节。

原始批准稿保存在提交 `fc96932`。要对照修订前的完整目录树和设计图，可在仓库根目录运行以下命令。

```bash
git show fc96932:docs/shared/doc_proposals/psiqmd-pimd-architecture-approved.markdown
```
