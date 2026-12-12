
# PSiQMD 项目统一与 PIMD 模块迁移计划

## 1. 长期架构与迁移目标

将当前 PSiNad 项目逐步发展为统一的 **PSiQMD 分子动力学模拟软件平台**，支持以下四个研究方向。

| 研究方向 | 模块归属 | 长期目标 |
|---|---|---|
| 非绝热动力学（NAD） | NAD | 现有非绝热动力学方法、电子态与核自由度耦合 |
| 路径积分分子动力学（PIMD） | PIMD | Classical MD、PIMD、MT-PIMD、Gibbs 等 |
| 非绝热路径积分分子动力学（NA-PIMD） | PIMD + NAD 接口 | 多电子态体系的核量子效应与非绝热耦合 |
| 全同粒子路径积分分子动力学 | PIMD | 玻色子、费米子的置换对称性及交换统计 |

采用**统一仓库、模块独立、有限共享、显式耦合**的架构。

本阶段只迁移主程序及其运行基础设施，包括已经确认的四种 MPI 并行布局。后续科学计算模块按独立阶段逐步迁移。

### 1.1 长期模块关系

```mermaid
flowchart TB
    APP["PSiQMD"]

    APP --> NAD["NAD"]
    APP --> PIMD["PIMD"]

    NAD --> NM["Electronic Models"]
    NAD --> NS["NAD Solvers"]
    NAD --> NR["NAD Runtime & MPI"]

    PIMD --> PM["Physical Models"]
    PIMD --> PS["Path Integral Solvers"]
    PIMD --> PR["PIMD Runtime & MPI"]
    PIMD --> PT["Path Topology & Statistics"]

    PS --> BO["Classical MD / BO-PIMD"]
    PS --> NA["Nonadiabatic PIMD"]
    PS --> EX["Identical-particle PIMD"]

    NA --> AD["Electronic Model Adapter"]
    AD -.-> NM

    EX --> PT
    NA --> PT

    NAD --> COM["Common Utilities"]
    PIMD --> COM

    COM --> LIB["Third-party Libraries"]

    style NAD fill:#dbeafe,stroke:#2563eb,color:#172554
    style PIMD fill:#dcfce7,stroke:#16a34a,color:#14532d
    style NA fill:#f3e8ff,stroke:#9333ea,color:#581c87
    style EX fill:#fef3c7,stroke:#d97706,color:#78350f
```

NAD 和 PIMD 分别维护自己的运行环境。未来通过明确的模型接口组合两者的计算能力。

---

## 2. 最终目录架构

以下作为长期迁移的目标目录。每个目录在对应功能开始实施时建立，避免提前创建大量空目录和占位类。

```text
PSiQMD/
├── CMakeLists.txt
├── PSiQMD.md
├── README.md
├── AGENTS.md
│
├── cmake/
├── thirdpart/
├── generate/
│
├── src/
│   ├── common/
│   │   ├── CMakeLists.txt
│   │   ├── math/
│   │   ├── units/
│   │   ├── utility/
│   │   └── logging/
│   │
│   ├── nad/
│   │   ├── CMakeLists.txt
│   │   ├── core/
│   │   ├── kernels/
│   │   ├── models/
│   │   ├── solvers/
│   │   ├── parallel/
│   │   ├── runtime/
│   │   └── io/
│   │
│   ├── pimd/
│   │   ├── CMakeLists.txt
│   │   ├── core/
│   │   │   ├── state/
│   │   │   ├── topology/
│   │   │   ├── action/
│   │   │   ├── transforms/
│   │   │   └── estimators/
│   │   │
│   │   ├── parallel/
│   │   ├── runtime/
│   │   ├── io/
│   │   │
│   │   ├── models/
│   │   │   ├── forcefields/
│   │   │   ├── electronic/
│   │   │   ├── thermostat/
│   │   │   └── barostat/
│   │   │
│   │   ├── solvers/
│   │   │   ├── classical/
│   │   │   ├── nvt/
│   │   │   ├── npt/
│   │   │   ├── gibbs/
│   │   │   ├── mtpimd/
│   │   │   ├── nonadiabatic/
│   │   │   └── exchange/
│   │   │
│   │   └── interfaces/
│   │       ├── nad/
│   │       └── external/
│   │
│   └── cpprun/
│       ├── psinad.cpp
│       ├── psinad_mpi.cpp
│       ├── psidyn.cpp
│       ├── psidyn_mpi.cpp
│       ├── psisamp.cpp
│       ├── psisamp_mpi.cpp
│       └── psipimd.cpp
│
├── tests/
│   ├── common/
│   ├── nad/
│   ├── pimd/
│   └── integration/
│
├── scripts/
│   ├── common/
│   ├── nad/
│   └── pimd/
│
├── docs/
│   ├── shared/
│   └── modules/
│       ├── nad/
│       └── pimd/
│
└── wrappers/
    └── python/
```

### 2.1 模块职责

| 模块 | 职责 |
|---|---|
| `common` | 已验证具有相同语义的数学、单位和基础工具 |
| `nad` | 非绝热动力学的完整运行及计算环境 |
| `pimd` | 经典动力学与路径积分动力学的完整运行及计算环境 |
| `pimd/core/topology` | 路径连接关系、边界条件和粒子置换 |
| `pimd/core/action` | 路径积分作用量及相关计算 |
| `pimd/interfaces/nad` | NAD 电子模型和 PIMD 求解器之间的适配 |
| `cpprun` | 各可执行程序入口 |
| `integration` | 跨模块和完整执行流程的验证 |

### 2.2 源码组织规范

新增模块统一使用 C++17，遵循当前仓库的编码规范。

每个需要独立编译的模块采用以下内部组织。

```text
module/
├── CMakeLists.txt
├── include/
│   └── psiqmd/
│       └── module/
│           └── Component.h
└── src/
    └── Component.cpp
```

新增代码采用明确的命名空间。

```cpp
namespace psiqmd::common {}
namespace psiqmd::pimd {}
namespace psiqmd::pimd::parallel {}
namespace psiqmd::pimd::runtime {}
```

已有 NAD 的 `PROJECT_NS` 命名空间在独立迁移阶段处理，避免一次性修改整个项目的类型和符号。

---

## 3. 模块隔离与公共组件策略

### 3.1 共享边界

| 组件 | 处理方式 |
|---|---|
| CMake 构建系统 | 共享 |
| 第三方依赖管理 | 共享 |
| C++ 标准及编译器配置 | 共享 |
| 版本信息 | 共享 |
| Eigen、MKL、FFTW | 共享底层依赖 |
| gflags、glog | 共享第三方库 |
| JSON | 共享 `configor` 解析库 |
| 数学工具、物理常数、单位转换 | 验证后逐步共享 |
| MPI 封装 | 模块独立 |
| 参数管理 | 模块独立 |
| 随机数管理 | 模块独立 |
| 求解器和模型基类 | 模块独立 |
| 数据容器 | 模块独立 |
| 科学输出与重启 | 模块独立 |
| 科学计算异常恢复 | 模块独立 |

公共组件的提取需要满足三个条件。

1. 至少存在两个实际使用场景。
2. 数学定义、单位、精度、输入输出和异常行为一致。
3. 存在独立于具体求解器的回归测试。

### 3.2 CMake 长期目标

```text
psiqmd_common
    ├── 数学工具
    ├── 单位系统
    └── 通用工具

psiqmd_nad
    ├── psiqmd_common
    ├── NAD models
    ├── NAD kernels
    └── NAD runtime

psiqmd_pimd_parallel
    └── MPI

psiqmd_pimd
    ├── psiqmd_common
    ├── psiqmd_pimd_parallel
    ├── PIMD models
    └── PIMD solvers

psiqmd_pimd_nad_interface
    ├── PIMD electronic model interface
    └── NAD electronic model implementation
```

长期提供独立的模块构建开关。

```cmake
PSIQMD_BUILD_NAD
PSIQMD_BUILD_PIMD
PSIQMD_ENABLE_NAD_PIMD
```

这些开关随对应模块的独立构建能力逐步引入。本阶段复用已有 C++ 后端和 MPI 查找配置。

---

## 4. 第一阶段：迁移 `psipimd` 主程序

**这是本次实际实施的全部范围。**

### 4.1 新增文件

```text
src/
├── cpprun/
│   └── psipimd.cpp
│
└── pimd/
    ├── CMakeLists.txt
    │
    ├── parallel/
    │   ├── include/psiqmd/pimd/parallel/
    │   │   ├── Session.h
    │   │   ├── Communicator.h
    │   │   ├── Partition.h
    │   │   ├── ExecutionContext.h
    │   │   └── BeadPartition.h
    │   └── src/
    │       ├── Session.cpp
    │       ├── Communicator.cpp
    │       ├── Partition.cpp
    │       ├── ExecutionContext.cpp
    │       └── BeadPartition.cpp
    │
    └── runtime/
        ├── include/psiqmd/pimd/runtime/
        │   ├── Options.h
        │   ├── Parameters.h
        │   └── Logging.h
        └── src/
            ├── Options.cpp
            ├── Parameters.cpp
            └── Logging.cpp

tests/
└── pimd/
    ├── CMakeLists.txt
    ├── test_partition.cpp
    ├── test_mpi_execution.cpp
    └── test_startup.py
```

修改顶层 CMake、测试注册和相关文档索引。保留现有 NAD 目录结构和程序执行路径。

### 4.2 外部项目迁移映射

以 `/home/cbwang/resources/chemistry/softwares/opendf_dev/opendf` 为源项目。

| 外部项目文件 | 新项目位置 | 本阶段迁移内容 |
|---|---|---|
| `main.cc` | `cpprun/psipimd.cpp` | 启动流程、异常处理、资源释放 |
| `utils/commonflags.cpp` | `runtime/Options.cpp` | 并行模式和启动参数 |
| `utils/param_wrapper.h` | `runtime/Parameters.cpp` | JSON 读取和参数校验 |
| `utils/mpi_utils.cpp` | `parallel/Session.cpp` | MPI 生命周期管理 |
| `utils/mpi_utils.cpp` | `parallel/Partition.cpp` | 连续分片算法 |
| `solvers/pimd_execution_context.cpp` | `parallel/ExecutionContext.cpp` | 四种并行模式、两级通信域 |
| `common/pimd/bead_parallel_data.h` | `parallel/BeadPartition.cpp` | 珠子分片及通信计数 |
| `common/pimd/pimd_collective.h` | `parallel/Communicator` | 集合操作和错误同步 |
| `common/pimd/pimd_run_control.cpp` | `parallel/ExecutionContext.cpp` | 分批轨迹编号及活动组判断 |

采用语义迁移和重新组织的方式，去除这些基础组件对外部项目模型、求解器、HDF5 和全局 MPI 变量的依赖。

### 4.3 程序启动流程

```mermaid
flowchart TD
    A["psipimd"] --> B["解析命令行参数"]
    B --> C["初始化 MPI Session"]
    C --> D["WORLD root 读取 JSON"]
    D --> E["校验并行配置"]
    E --> F["广播配置与状态"]
    F --> G["创建 ExecutionContext"]
    G --> H["建立珠子通信域和组根通信域"]
    H --> I["计算轨迹与珠子分片"]
    I --> J["同步初始化结果"]
    J --> K["创建输出目录及参数快照"]
    K --> L["初始化日志并输出并行布局"]
    L --> M["释放通信域"]
    M --> N["结束 MPI"]
```

程序可以完整启动、完成运行环境准备、记录配置信息并正常退出。

`main()` 只负责编排，具体的 MPI 管理、参数处理和日志配置由相应组件完成。

### 4.4 可执行文件依赖

第一阶段的 `psipimd` 独立链接以下目标。

```cmake
add_executable(psipimd
    src/cpprun/psipimd.cpp
)

target_link_libraries(psipimd PRIVATE
    psiqmd_pimd
    gflags::gflags
    glog::glog
)
```

`psiqmd_pimd` 通过 `psiqmd_pimd_parallel` 获得 MPI 依赖。

验证单独构建 `psipimd` 时，编译依赖中无需构建 NAD 的模型、Kernel、求解器和 `PSiNaD_shared`。同时检查源码包含关系，避免通过全局 include 路径意外依赖 NAD 头文件。

---

## 5. 第一阶段 MPI 并行实现

PIMD 独立维护 MPI 基础组件，采用外部项目已有的并行模型。

### 5.1 组件职责

| 组件 | 职责 |
|---|---|
| `Session` | MPI 初始化所有权、WORLD 环境及最终释放 |
| `Communicator` | 通信域管理、rank、size、root、split、集合状态同步 |
| `Partition` | 连续区间分配、counts 和 displacements |
| `ExecutionContext` | 并行模式、轨迹组、组内通信域、组根通信域和批次调度 |
| `BeadPartition` | 珠子编号、本地范围、标量及向量分片 |

采用 RAII 管理 MPI 资源。允许借用已初始化的 MPI 环境，只有初始化所有者负责 `MPI_Finalize()`。

通信域显式传递，避免全局变量将 WORLD rank 与组内 rank 混淆。

### 5.2 四种并行模式

定义总 MPI 进程数 \(W\)，每条轨迹的进程数 \(R\)，轨迹组数 \(G=W/R\)。

| `-para_flag` | 功能 | \(R\) | \(G\) |
|---|---|---:|---:|
| `no_para` | 串行 | 1 | 1 |
| `traj_para` | 多轨迹并行 | 1 | \(W\) |
| `calc_para` | 单轨迹内部并行 | \(W\) | 1 |
| `hybrid_para` | 轨迹与珠子混合并行 | 用户指定 | \(W/R\) |

保留已经确认的默认行为。

- 单进程默认选择 `no_para`。
- 多进程默认选择 `calc_para`。
- 显式指定 `no_para` 时要求单进程。
- `hybrid_para` 要求 `ranks_per_trajectory` 为总进程数的正整数因子。
- `ntraj` 至少等于轨迹组数。
- 支持非均匀珠子分片和零珠子进程。

### 5.3 轨迹调度

沿用外部项目的静态分组算法。

\[
g=\left\lfloor\frac{r}{R}\right\rfloor,\qquad
r_{\mathrm{local}}=r\bmod R
\]

第 \(b\) 批的轨迹编号为

\[
i_{\mathrm{traj}}=bG+g
\]

以 8 个进程、每组 2 个进程、5 条轨迹为例。

```text
                Batch 0          Batch 1

Rank 0,1        Trajectory 0     Trajectory 4
Rank 2,3        Trajectory 1     Idle
Rank 4,5        Trajectory 2     Idle
Rank 6,7        Trajectory 3     Idle
```

建立三个通信层次。

```text
world
├── bead_comm 0    [0, 1]
├── bead_comm 1    [2, 3]
├── bead_comm 2    [4, 5]
├── bead_comm 3    [6, 7]
└── leaders_comm   [0, 2, 4, 6]
```

尾批空闲组继续参加全局状态协调。组内零珠子进程继续参加组内集合通信。

### 5.4 性能设计

- 通信域在执行上下文建立时完成划分。
- 缓存 rank、size 和分片表。
- 使用整数运算直接获得轨迹编号。
- 使用连续内存与 `MPI_Scatterv`、`MPI_Gatherv`。
- 在数据维度确定时一次性计算通信计数和偏移量。
- 通过明确的通信阶段实现错误协调，减少额外的全局屏障。

珠子分片只描述数据分布，后续物理算法独立管理位置、动量、力、电子态和其他工作数组。

---

## 6. 命令行、日志与输出接口

### 6.1 命令行

与 NAD 保持一致的通用命令行使用习惯，PIMD 独立注册自己的参数。

| 参数 | 默认值 | 作用 |
|---|---|---|
| `-p` | `param.json` | JSON 输入文件 |
| `-d` | `default` | 输出目录 |
| `-w` | `false` | 允许复用已有目录 |
| `-verbose` | `false` | 输出详细并行布局 |
| `-timing` | `false` | 输出初始化耗时 |
| `-para_flag` | 自动确定 | 并行模式 |
| `--version` | — | 显示仓库版本 |
| `--help` | — | 显示帮助 |

后续迁移科学输出和重启时，再加入外部项目的 `-s`、`-r`、`-read_seed` 等接口。

### 6.2 输入文件

首阶段采用 JSON，保留外部项目已有的参数结构。

最小输入：

```json
{}
```

混合并行输入：

```json
{
    "solver_parm": {
        "ntraj": 10,
        "nbead": 32,
        "ranks_per_trajectory": 2
    }
}
```

`ntraj` 和 `nbead` 均默认为 1，要求正整数。`ranks_per_trajectory` 仅在混合模式下提供。

对于已有 PIMD 输入文件中的 `model`、`model_parm`、`solver` 及其他科学参数，完整保留其内容，首阶段只解析运行环境所需字段。

### 6.3 运行方式

```bash
./build/psipimd -p param.json -d serial
```

```bash
mpirun -n 4 ./build/psipimd \
    -p param.json -d calc \
    -para_flag=calc_para
```

```bash
mpirun -n 8 ./build/psipimd \
    -p hybrid.json -d hybrid \
    -para_flag=hybrid_para \
    -verbose
```

### 6.4 日志和输出

使用 glog，沿用 NAD 的日志格式、立即刷新策略和输出目录约定。WORLD root 负责创建目录、写入参数快照及汇总启动信息。

```text
hybrid/
├── input.json
├── <timestamp>.<pid>.log
└── psipimd.INFO
```

预期启动信息：

```text
PSiQMD - Path Integral Molecular Dynamics

Executable                psipimd
Version                   <repo_version>
Parallel mode             hybrid_para
MPI processes             8
Trajectory groups         4
Ranks per trajectory      2
Number of trajectories    10
Number of beads           32
Trajectory batches        3

Runtime initialization completed.
PIMD solver integration pending.
```

详细模式下追加各进程实际的组编号、组内编号、组根身份及珠子区间。

### 6.5 异常处理

- 根进程解析输入后广播成功或失败状态。
- 配置校验成功后统一建立通信域。
- 各进程完成分片准备后进行状态归约。
- 根进程执行文件操作后同步结果。
- 所有正常可协调的错误以一致的非零状态退出。
- 释放顺序为组根通信域、组内通信域、MPI 会话。

特别验证单个进程发生异常、根进程输出失败、空闲组存在等场景下的退出行为。

---

## 7. 为未来两类路径积分方法预留架构

这是本次长期架构设计中需要提前考虑的重点。首阶段通过模块边界和数据分布设计保留扩展能力，相关物理接口在对应方法开始实施时定义。

### 7.1 非绝热路径积分分子动力学

长期采用电子模型适配器连接两个模块。

```mermaid
flowchart LR
    A["PIMD Solver"] --> B["PIMD Electronic Model Interface"]
    B --> C["NAD Model Adapter"]
    C --> D["NAD Electronic Model"]
    B --> E["External Electronic Structure"]
    A --> F["Nuclear Path State"]
    A --> G["Electronic State"]
    A --> H["PIMD Execution Context"]
```

当前 NAD 的 `Model` 继承 `Kernel`，并依赖 `Param`、`DataSet` 和 Kernel 生命周期。[现有模型接口](/home/cbwang/resources/chemistry/softwares/PSiNad/PSiNad/src/core/include/psnd/Model.h:34)

因此未来通过适配器提供 PIMD 所需的电子结构计算能力，具体接口根据所选择的非绝热路径积分方法确定。

可能需要的数据包括：

- 核坐标及对应珠子编号。
- 电子态数目与表象。
- 电子哈密顿矩阵。
- 哈密顿矩阵对核坐标的导数。
- 绝热能量及非绝热耦合。
- 电子态相关的辅助变量。

适配器转换数据布局、表示和单位。PIMD 求解器负责所选方法的作用量、采样、传播及估计量。

MPI 生命周期由最外层运行程序管理，电子模型根据需要借用指定通信域。

### 7.2 全同量子粒子的置换交换

这是独立于现有 Gibbs 粒子转移的一类路径积分问题。

外部项目的 Gibbs-PIMD 文档已经明确其当前实现针对可分辨粒子，置换及 worm sampling 仍属于待开发能力。[Gibbs-PIMD 当前实现范围](/home/cbwang/resources/chemistry/softwares/opendf_dev/opendf/doc/doc_design/solvers/gibbs/Gibbs-PIMD-Solvers.md:40)

建议将未来的路径连接关系统一交给 `pimd/core/topology/` 管理。

普通可分辨粒子的闭合路径可以表示为：

\[
\mathbf r_i^{(P+1)}=\mathbf r_i^{(1)}
\]

引入粒子置换 \(\pi\) 后，路径边界可以表示为：

\[
\mathbf r_i^{(P+1)}
=
\mathbf r_{\pi(i)}^{(1)}
\]

因此需要将以下职责分别组织。

| 组件 | 未来职责 |
|---|---|
| `topology` | 路径连接关系、置换、循环结构及粒子种类约束 |
| `action` | 给定路径连接和统计方法的作用量计算 |
| `estimators` | 对应统计权重下的物理量估计 |
| `solvers/exchange` | 所选交换采样或递推算法 |
| `parallel` | 分片、跨进程数据通信及状态协调 |
| `io` | 置换相关状态、统计状态及重启信息 |

考虑未来可能采用显式置换采样或交换权重递推方法，公共路径状态应允许方法自行决定是否需要保存显式置换。

玻色子和费米子对应的统计权重、符号处理及估计量需要分别建立理论依据和独立测试。

### 7.3 两种扩展可以组合

长期设计中，以下三个维度应相互独立。

| 维度 | 可扩展方向 |
|---|---|
| 电子结构 | 单势能面、多电子态、非绝热模型 |
| 路径及粒子统计 | 可分辨粒子、玻色子、费米子、开放路径 |
| 并行执行 | 串行、轨迹并行、珠子并行、混合并行 |

这种组织方式可以为未来同时涉及电子非绝热耦合和全同粒子交换的研究留下空间。

首阶段 MPI 分片仅依据计算任务编号和数据长度建立，避免提前假定每个粒子的路径都独立闭合，也避免将每个珠子的状态限定为固定的一套经典位置和动量。

---

## 8. 分阶段迁移路线

```mermaid
flowchart TD
    S1["Phase 1 · 主程序与 MPI"]
    S2["Phase 2 · 整理 NAD 目录和公共工具"]
    S3["Phase 3 · PIMD 状态、模型及 IO"]
    S4["Phase 4 · Classical MD"]
    S5["Phase 5 · 普通 PIMD"]
    S6["Phase 6 · 高级 PIMD 方法"]
    S7["Phase 7 · 非绝热 PIMD"]
    S8["Phase 8 · 全同粒子 PIMD"]

    S1 --> S2
    S1 --> S3
    S3 --> S4
    S4 --> S5
    S5 --> S6
    S5 --> S7
    S5 --> S8
    S2 --> S7

    style S1 fill:#dcfce7,stroke:#16a34a,color:#14532d
    style S7 fill:#f3e8ff,stroke:#9333ea,color:#581c87
    style S8 fill:#fef3c7,stroke:#d97706,color:#78350f
```

| 阶段 | 迁移内容 | 验收重点 |
|---|---|---|
| **Phase 1** | **主程序、参数、日志、MPI 基础组件** | **四种布局、通信及异常处理** |
| Phase 2 | 将已有 NAD 源码归入 `src/nad`，整理公共工具 | 现有六个程序与全部回归测试 |
| Phase 3 | PIMD 基础状态、模型接口、随机数、HDF5、Restart | 数据往返及重启一致性 |
| Phase 4 | Classical MD、基础力场、恒温器 | 能量、力、积分器及系综验证 |
| Phase 5 | NVT/NPT PIMD、坐标变换、弹簧项及估计量 | 可解析模型和原项目数值对照 |
| Phase 6 | MT-PIMD、Gibbs、NCMC、CFCMC 等高级功能 | 各方法独立科学验证 |
| Phase 7 | NAD 电子模型适配器与非绝热路径积分 | 明确方法定义，验证单态及相应解耦极限 |
| Phase 8 | 全同量子粒子的置换统计 | 少粒子显式置换求和、对称性和统计权重验证 |

Phase 6、7、8 在普通 PIMD 基础完成之后可以分别推进。

---

## 9. 第一阶段测试与验收

### 9.1 编译与依赖验证

在现有 GCC 和 Intel oneAPI 两套环境中验证。

```bash
cmake -S . -B build -DBUILD_TESTS=ON
cmake --build build --target psipimd -j4
```

验证独立目标构建、默认全项目构建以及安装目录中的 `bin/psipimd`。

### 9.2 MPI 测试矩阵

| 模式 | MPI 进程数 | 轨迹数 | 珠子数 | 每轨迹进程数 |
|---|---:|---:|---:|---:|
| `no_para` | 1 | 3 | 8 | 1 |
| `traj_para` | 4 | 10 | 8 | 1 |
| `calc_para` | 3 | 2 | 7 | 3 |
| `calc_para` | 4 | 1 | 3 | 4 |
| `hybrid_para` | 4 | 3 | 1 | 2 |
| `hybrid_para` | 8 | 5 | 7 | 2 |

通过真实 MPI 通信和确定性测试数据验证：

- 每条轨迹和每个珠子的分配正确。
- 非均匀分片及零珠子进程正常工作。
- `Scatterv` 和 `Gatherv` 数据往返逐元素一致。
- 不同轨迹组之间没有数据混淆。
- 非 WORLD 根的组根正确执行组内操作。
- 尾批空闲组正确参与全局同步。
- 单个工作进程或组根发生异常时，各进程能够可靠退出。

### 9.3 程序及兼容性检查

- 空 JSON 文件对象 `{}` 可以正常初始化。
- 参数快照正确保留原有 PIMD 输入字段。
- `-p`、`-d`、`-w`、`-verbose` 和 `-para_flag` 行为符合约定。
- 相对路径与绝对路径均可正常输出。
- 已存在目录、错误 JSON 和非法并行配置能够明确报错。
- 所有原有 NAD 测试继续通过。
- 对 MPI 生命周期、通信域所有权和错误同步进行独立代码审查。

此前已经通过的 GCC 和 oneAPI `mpi_trajectories` 测试作为现有 NAD 兼容性基线。

### 9.4 文档更新

根据仓库当前文档规范，补充：

- `PSiQMD.md` 中的 PIMD 源码与测试入口。
- PIMD 模块的运行与参数接口说明。
- PIMD 模块的 MPI 并行设计与验证说明。
- PIMD 用户的最小启动示例。
- 后续非绝热及全同粒子路径积分的架构规划与待验证边界。

完成后运行：

```bash
python3 docs/check_docs.py
```

---

## 10. 本阶段最终交付范围

| 功能 | 本阶段 |
|---|:---:|
| 独立的 `src/pimd` 模块 | ✓ |
| 独立的 `psipimd` 可执行文件 | ✓ |
| 独立的 MPI 生命周期管理 | ✓ |
| 四种 MPI 并行模式 | ✓ |
| 两级通信域 | ✓ |
| 轨迹调度与珠子分片 | ✓ |
| MPI 集合通信验证 | ✓ |
| 独立参数解析及日志配置 | ✓ |
| 输入快照及输出目录管理 | ✓ |
| 自动化测试与文档 | ✓ |
| NAD 现有目录整体搬迁 | Phase 2 |
| 公共数学工具提取 | Phase 2 |
| PIMD 模型、物理状态与求解器 | Phase 3–5 |
| HDF5、随机数及重启 | Phase 3 |
| 非绝热路径积分 | Phase 7 |
| 全同粒子置换路径积分 | Phase 8 |

**本阶段完成后，PSiQMD 将拥有两个独立的程序运行体系。** 已有 NAD 模块继续承担实际非绝热动力学计算，新加入的 PIMD 模块完成独立构建、启动、配置及多级并行环境验证，为后续科研功能迁移建立稳定的工程基础。

