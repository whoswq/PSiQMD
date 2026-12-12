# PSiQMD 项目统一与 PIMD 模块迁移方案

**架构依据**　[PSiQMD 项目统一与 PIMD 模块迁移计划（批准版原文）](psiqmd-pimd-architecture-approved.markdown)完整保留了 `approved-plan.md`。查阅模块关系、最终目录树和依赖边界，请看原文第 1 至 3 节。第 7 节说明两类路径积分方法的扩展方向，第 8 节给出阶段依赖图。后续实施进度与验收结果在本文第十节更新，批准版原文保留不变。

**当前进度（2026-12-12）**　已确定迁移目标和第一阶段范围，已核对两个仓库的相关调用路径。代码迁移尚未开始。下文的目标文件、命令、日志和测试结果示例均用于指导后续实施与验收。现有程序的使用说明见 [NAD 模块索引](../../modules/nad/README.md)。

## 一、迁移目标与完成标志

PSiQMD 将在同一仓库内维护非绝热动力学（NAD）和路径积分分子动力学（PIMD）两个模块。现有 PSiNaD 程序继续承担非绝热动力学计算。PIMD 模块从 opendf 分阶段迁入，先建立独立的运行环境，再逐项引入模型、状态、求解器和科学输出。两者共用构建工具和经过验证的基础组件，通过显式接口交换计算结果。

| 研究方向 | 主要职责归属 | 长期目标 |
| --- | --- | --- |
| 非绝热动力学 | NAD | 保留现有电子态与核运动耦合方法、程序入口和数据含义 |
| 经典与路径积分分子动力学 | PIMD | 支持经典 MD、常规 PIMD、质量张量 PIMD（MT-PIMD）及 Gibbs 系综等方法 |
| 非绝热路径积分分子动力学 | PIMD 求解器与 NAD 电子模型适配器 | 由 PIMD 管理路径与采样，按方法所需取得多电子态信息 |
| 全同粒子路径积分分子动力学 | PIMD 的路径拓扑、作用量和估计量 | 分别处理玻色子与费米子的置换对称性、统计权重及可观测量 |

**第一阶段的完成标志**是用户能单独构建并安装 `psipimd`，用一个 JSON 对象启动程序，在四种 MPI 布局下得到可核对的轨迹分组和珠子分片。程序写入输入快照和启动日志，释放通信域后退出。输入错误、单个进程准备失败或根进程写入失败时，所有仍能通信的进程应一致退出，并给出可定位的诊断。

此时即使输入中指定了模型和求解器，程序也只保存这些字段。它不计算势能和力，不推进轨迹，不生成物理样本、HDF5 文件或重启点。日志中的轨迹数和批次数表示计划分配的工作量，不能用来统计已完成的模拟。

## 二、迁移起点与需要保留的行为

本次核对以目标仓库 `PSiNad/PSiNad` 的 `cf2e3b4` 和源仓库 `opendf_dev/opendf` 的 `582c2bf` 为版本参照。文件路径均相对于各自仓库根目录。实施时若源项目已有更新，应重新核对下列入口及对应测试，记录影响迁移的差异。

批准版第 7 节的两个链接使用了原工作目录的绝对路径。在其他机器上，可直接查阅本仓库的 [NAD 模型接口](../../../src/core/include/psnd/Model.h#L34-L52)，以及 opendf 仓库中 `doc/doc_design/solvers/gibbs/Gibbs-PIMD-Solvers.md` 的第 2 节“当前定位”。

### 目标仓库

- [顶层构建文件](../../../CMakeLists.txt)已设置 C++17，生成[版本头文件](../../../version/version.h.in)，通过 [MPIMod](../../../cmake/FindMPIMod.cmake) 引入 MPI，并配置 gflags、glog 和测试。NAD 的多个头文件目录当前在目录级加入搜索路径。验证 PIMD 独立性时，既要检查链接依赖，也要检查实际包含的头文件。
- [NAD 串行入口](../../../src/cpprun/psinad.cpp)和[公共命令行定义](../../../src/cpprun/defined_gflags.cpp)给出了目录复用、输入快照、日志刷新和版本输出的惯例。PIMD 沿用这些用户习惯，独立注册选项，避免把 NAD 的 `Param` 和内核生命周期带入新程序。
- [NAD 的 MPI 入口](../../../src/cpprun/psinad_mpi.cpp)、[分组与归约逻辑](../../../src/cpprun/mpi_guard.cpp)及[轨迹回归测试](../../../tests/mpi_trajectories.py)是兼容性检查的依据。第一阶段保持 `psinad`、`psidyn`、`psisamp` 及其三个 `_mpi` 入口、目录结构和执行路径不变。

### 源仓库

opendf 的 `main.cc` 解析选项、启动 MPI、设置日志后构造 `TaskManager`。`Task.h` 读取输入并创建模型和求解器。对于采用轨迹分组的求解器，`solvers/solver.cpp` 中的 `Solver::run()` 会创建 `PIMDExecutionContext`、协调各进程的准备状态，并让组根打开文件。分批调度还涉及检查点提交和恢复。

迁移时应沿这条调用路径拆分职责。下表中 `common/pimd/` 以源仓库的 `solvers/solvers_statistics/` 为起点，目标组件均位于 `src/pimd/` 下，程序入口除外。

| 源文件 | 目标组件 | 要保留的行为 | 本阶段排除的依赖或行为 |
| --- | --- | --- | --- |
| `main.cc`、`Task.h` | `src/cpprun/psipimd.cpp` | 启动顺序、异常出口和资源释放 | `TaskManager`、模型与求解器工厂 |
| `utils/commonflags.cpp` | `runtime/Options` | 并行模式名称和参数文件入口 | 科学输出选择、重启和随机数选项 |
| `utils/param_wrapper.h` | `runtime/Parameters` | 用 configor 解析 JSON，按字段校验 | 源项目的物理类型、宏和单位系统 |
| `main.cc` 及 NAD 日志设置 | `runtime/Logging` | 及时刷新，记录有效配置 | 每个进程在 `./log` 单独建文件 |
| `utils/mpi_utils.cpp` | `parallel/Session`、`parallel/Partition` | 判断初始化所有权，连续分配整数区间 | 全局 rank、进程数、根标志和临时数组 |
| `solvers/pimd_execution_context.cpp` | `parallel/ExecutionContext` | 四种分组规则、两个派生通信域及释放次序 | 基础随机种子、文件布局和并行 HDF5 检查 |
| `common/pimd/bead_parallel_data.h` | `parallel/BeadPartition` | 标量与向量的计数、偏移和本地范围 | 坐标、力、梯度、维里及其他计算数组 |
| `common/pimd/pimd_collective.h` | `parallel/Communicator` | 在指定通信域内协调本地操作和根操作的结果 | HighFive 异常类型和数值回退策略 |
| `common/pimd/pimd_run_control.cpp` | `parallel/ExecutionContext` | 每批轨迹编号、活动组判断、尾批全局协调 | 积分、检查点提交及有效性标记 |

三处行为差异会直接影响用户或测试。

1. **默认并行模式。** 源项目在 `utils/commonflags.cpp` 把 `para_flag` 注册为 `no_para`。新入口要区分用户省略该选项和显式指定 `no_para`。前者根据进程数选择模式，后者在多进程下报错。
2. **多组与文件访问。** 源项目对多组运行检查并行 HDF5 支持。第一阶段没有共享科学文件，四种布局都只依赖 MPI。到第三阶段引入文件访问时，再按实际读写方式检查依赖和并行能力。
3. **失败退出。** 源入口在部分多进程失败路径调用 `MPI_Abort`。新入口对仍可协调的启动错误先同步状态，再按所有权释放资源。进程崩溃、通信失效等情形超出这一保证。

## 三、长期目录与依赖边界

下图给出各功能迁入后的归属。只在对应功能开始实施时建立目录。现有 NAD 代码归并到 `src/nad/` 的工作单列为第二阶段。

```text
PSiQMD/
├── cmake/  thirdpart/  generate/
├── src/
│   ├── common/        math/  units/  utility/  logging/
│   ├── nad/           core/  kernels/  models/  solvers/  parallel/  runtime/  io/
│   ├── pimd/
│   │   ├── parallel/  runtime/  io/
│   │   ├── core/        state/  topology/  action/  transforms/  estimators/
│   │   ├── models/      forcefields/  electronic/  thermostat/  barostat/
│   │   ├── solvers/     classical/  nvt/  npt/  gibbs/  mtpimd/  nonadiabatic/  exchange/
│   │   └── interfaces/  nad/  external/
│   └── cpprun/        六个 NAD 入口和 psipimd.cpp
├── tests/             common/  nad/  pimd/  integration/
├── scripts/           common/  nad/  pimd/
├── docs/              shared/  modules/nad/  modules/pimd/
└── wrappers/python/
```

新模块采用 C++17。公开头文件放在 `include/psiqmd/<模块路径>/`，实现放在相应的 `src/`。PIMD 并行和运行组件分别使用 `psiqmd::pimd::parallel` 和 `psiqmd::pimd::runtime`。未来公共组件使用 `psiqmd::common`。现有 NAD 的 `PROJECT_NS` 保持原状，待后续单独处理符号迁移。

| 层次 | 共享范围与判断依据 |
| --- | --- |
| 构建与依赖 | 统一管理编译器、C++ 标准、版本、MPI 查找以及 Eigen、MKL、FFTW、gflags、glog、configor 等第三方依赖。每个目标只链接实际需要的库 |
| 公共组件 | 数学、物理常数、单位转换和基础工具至少有两个实际使用场景，且定义、单位、精度、输入输出和异常行为一致，并有独立于求解器的回归测试，才迁入 `common` |
| 模块内部 | NAD 和 PIMD 分别管理 MPI 封装、运行参数、随机数、模型与求解器基类、数据容器、科学输出、重启和异常恢复 |
| 跨模块调用 | 未来由 `psiqmd_pimd_nad_interface` 连接 PIMD 的电子模型接口与 NAD 的具体实现。独立运行 PIMD 时无须加载 NAD 模型 |

长期构建目标中，`psiqmd_nad` 和 `psiqmd_pimd` 可分别依赖 `psiqmd_common`，PIMD 通过 `psiqmd_pimd_parallel` 取得 MPI 依赖。待各模块具备独立构建条件后，再引入 `PSIQMD_BUILD_NAD`、`PSIQMD_BUILD_PIMD` 和 `PSIQMD_ENABLE_NAD_PIMD`。第一阶段沿用 `PSINAD_BUILD_CXX_BACKENDS` 和现有 MPI 查找方式。

## 四、分阶段迁移路线

| 阶段 | 前置阶段 | 迁移内容 | 验收依据 |
| --- | --- | --- | --- |
| 1 | 现有 NAD 基线 | `psipimd`、参数、日志、MPI 和启动测试 | 独立构建与安装、四种布局、集合通信、错误退出、NAD 回归 |
| 2 | 1 | 整理 NAD 目录，提取已证明可共用的工具 | 六个原有入口、符号依赖和全部回归测试，另测公共组件 |
| 3 | 1 | PIMD 状态、模型接口、随机数、HDF5 和重启 | 核对字段、形状和单位，比较连续运行与分段恢复的状态、随机流和输出 |
| 4 | 3 | 经典 MD、基础力场、恒温器 | 固定构型的能量与力、单步积分、守恒量或目标系综 |
| 5 | 4 | NVT 与 NPT PIMD、坐标变换和弹簧项 | 解析模型、适用时的单珠极限、与源项目的同条件对照 |
| 6 | 5 | MT-PIMD、Gibbs、NCMC、CFCMC 等 | 逐方法校验采样分布、接受率定义、状态恢复与估计量 |
| 7 | 2、5 | 非绝热路径积分与电子模型适配 | 逐珠电子量、表象和单位，单态及适用的解耦极限 |
| 8 | 5 | 全同粒子置换与交换统计 | 少粒子显式置换求和、对称性、权重和归一化 |

阶段 2 和 3 可以分别推进。阶段 5 完成后，阶段 6、7、8 可独立开展，其中阶段 7 还需要阶段 2 提供稳定的 NAD 接口。后续科学方法在各自实施前按[独立验证要求](../scientific-computing.md#independent-checks)确定模型、参考值和容差。第一阶段的通信测试只能证明数据分配和启动行为符合预期。

## 五、第一阶段的实施顺序

### 预定文件

```text
src/
├── cpprun/psipimd.cpp
└── pimd/
    ├── CMakeLists.txt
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
    └── runtime/
        ├── include/psiqmd/pimd/runtime/
        │   ├── Options.h
        │   ├── Parameters.h
        │   └── Logging.h
        └── src/
            ├── Options.cpp
            ├── Parameters.cpp
            └── Logging.cpp
tests/pimd/
├── CMakeLists.txt
├── test_partition.cpp
├── test_mpi_execution.cpp
└── test_startup.py
```

### 从基线到集成

1. **保存兼容性基线。** 分别记录 GCC 与 Intel oneAPI 的编译器、MPI 启动器、配置选项和测试结果。已有的 `mpi_trajectories` 通过记录可作历史参照。实施前后使用相同输入和环境复测，避免把环境差异归因于迁移。
2. **划分构建依赖。** 顶层 CMake 在现有 C++ 后端和 MPI 条件下接入 `src/pimd`。`psiqmd_pimd_parallel` 依赖 `MPIMod::MPI`，`psiqmd_pimd` 依赖并行库并使用 configor、gflags、glog 和版本信息。`psipimd` 直接链接 `psiqmd_pimd`、`gflags::gflags`、`glog::glog`，安装到 `bin/`。限制各目标的头文件搜索范围。
3. **先验证数据分布。** 在无须启动 MPI 的测试中，用手算结果核对 `Partition` 和 `BeadPartition` 的区间、计数与偏移。再让 `Session` 和 `Communicator` 管理 MPI 所有权、派生通信域及集合操作。将四种模式的选择和批次调度集中在 `ExecutionContext`。
4. **接入运行参数和日志。** `Options` 负责命令行和选项是否显式给定。`Parameters` 保存原始输入与运行所需的有效字段。`Logging` 配置 glog 并汇总实际布局。`main()` 只组织各步骤、处理退出状态和资源作用域。
5. **接通真实入口。** 在[测试注册文件](../../../tests/CMakeLists.txt)中接入 `tests/pimd`。分别验证独立目标、默认全项目构建和安装后的程序。用真实 MPI 运行布局矩阵和异常用例，再跑全部 NAD 回归测试。
6. **核对后发布。** 独立审查 MPI 生命周期、通信域所有权、失败分支和输出行为。验收后在 [PIMD 索引](../../modules/pimd/README.md)发布运行指南、参数接口和 MPI 设计，向[项目地图](../../../PSiQMD.md)添加实际源码与测试入口，并在本文记录验收依据。

### 一次启动的调用顺序

| 顺序 | 参与者 | 操作及进入下一步的条件 |
| --- | --- | --- |
| 1 | 各进程 | 解析命令行。帮助和版本查询直接返回，不要求输入文件或输出目录 |
| 2 | 各进程 | `Session` 检查 MPI 状态，按需初始化，取得世界通信域 `MPI_COMM_WORLD`（下称 WORLD）的进程号与大小 |
| 3 | WORLD 根进程 | 读取 JSON，根据实际进程数解析模式并校验配置。先广播成功或失败状态，成功后再广播各进程所需的有效配置 |
| 4 | WORLD 全体 | 按相同顺序划分组内通信域和组根通信域，缓存成员身份，计算批次与本地珠子范围 |
| 5 | WORLD 全体 | 归约各进程的准备状态。若任一进程失败，全体走失败分支。详细模式还需收集各进程的实际布局 |
| 6 | WORLD 根进程 | 创建或按授权复用输出目录，写入并关闭 `input.json`，同步文件操作结果 |
| 7 | WORLD 根进程 | 初始化日志，输出配置、布局及可选计时。协调日志初始化结果，成功后才报告启动完成 |
| 8 | 各通信域成员 | 结束日志使用，先释放组根通信域，再释放组内通信域，最后由 MPI 初始化者结束会话 |

启动过程中只读一次输入文件。原始科学字段保留在根进程的快照中，其他进程只需取得本阶段要使用的配置。分片和通信表在维度确定后一次建立。批次切换只计算轨迹编号和活动状态，无须重新划分通信域。

## 六、并行布局与通信规则

### 四种模式如何确定进程组

设 WORLD 共有 $W$ 个进程，每条轨迹分配 $R$ 个进程，共 $G=W/R$ 个轨迹组。`ntraj` 表示轨迹总数 $N_{\mathrm{traj}}$，`nbead` 表示每条轨迹的珠子数 $N_{\mathrm{bead}}$。进程号、组号、批号、轨迹编号和用于分片的珠子编号都从 0 开始。

| `-para_flag` | 适用任务 | 每组进程数 $R$ | 组数 $G$ | 条件 |
| --- | --- | --- | --- | --- |
| `no_para` | 单进程依次处理轨迹 | 1 | 1 | 仅限 $W=1$，单进程默认 |
| `traj_para` | 不同进程处理不同轨迹 | 1 | $W$ | 每个进程持有该轨迹的全部珠子 |
| `calc_para` | 所有进程共同处理一条轨迹 | $W$ | 1 | 多进程默认，可分批处理多条轨迹 |
| `hybrid_para` | 多个轨迹组并行，每组再分配珠子 | 用户指定 | $W/R$ | `ranks_per_trajectory` 必须为 $W$ 的正整数因子 |

所有模式都要求 $N_{\mathrm{traj}}\ge G$，保证首批每组至少分到一条轨迹。珠子数只要求为正，允许小于组内进程数。后者使珠子很少的轨迹也能沿用同一通信布局。

### 轨迹归属与尾批

设 $r$ 是 WORLD 进程号。每组由连续的 $R$ 个进程组成。把 $r$ 除以 $R$，商给出组号 $g=\lfloor r/R\rfloor$，余数给出组内进程号 $\ell=r\bmod R$。

每批最多安排 $G$ 条轨迹，共需 $B=\lceil N_{\mathrm{traj}}/G\rceil$ 批。对于批号 $0\le b<B$，前面各批已分配 $bG$ 条轨迹，组 $g$ 在本批的候选轨迹编号为 $i_{\mathrm{traj}}=bG+g$。

只有 $i_{\mathrm{traj}}<N_{\mathrm{traj}}$ 的组在本批工作。反过来，任一合法轨迹编号除以 $G$ 的商和余数唯一确定批号与组号。测试应按组根统计每条轨迹恰好一次，避免把共同处理一条轨迹的多个进程重复计数。

例如 $W=8$、$R=2$、$N_{\mathrm{traj}}=5$ 时，$G=4$，共两批。每行左侧进程的组内编号为 0，是该组的根进程。

| 组号 | WORLD 进程号 | 第 0 批 | 第 1 批 |
| --- | --- | --- | --- |
| 0 | 0、1 | 轨迹 0 | 轨迹 4 |
| 1 | 2、3 | 轨迹 1 | 空闲 |
| 2 | 4、5 | 轨迹 2 | 空闲 |
| 3 | 6、7 | 轨迹 3 | 空闲 |

WORLD 全体依次调用两次 `MPI_Comm_split`。第一次按组号分色、组内编号排序，得到各组的 `bead_comm`。第二次只让 $\ell=0$ 的进程加入 `leaders_comm`，按组号排序。其余进程使用 `MPI_UNDEFINED`，得到 `MPI_COMM_NULL`。上例中的组根为 WORLD 进程 0、2、4、6，它们在组根通信域中的编号依次为 0、1、2、3。

组内分发和收集数据都以本组的 0 号进程为根。只有 WORLD 的 0 号进程写入全局快照。尾批空闲组跳过本组的轨迹工作，依然参加 WORLD 状态协调。若某步需要所有组根通信，空闲组的组根也必须参加。

### 珠子的连续分片

每个进程先分得 $q=\lfloor N_{\mathrm{bead}}/R\rfloor$ 个珠子。剩余的 $m=N_{\mathrm{bead}}\bmod R$ 个珠子逐一分给前 $m$ 个进程。

组内进程 $\ell$ 的珠子数记为 $c_\ell$。当 $\ell<m$ 时，$c_\ell=q+1$，其余进程取 $c_\ell=q$。在它之前已有 $\min(\ell,m)$ 个进程各多分得一个珠子，所以本地起点为 $o_\ell=\ell q+\min(\ell,m)$。

本地区间采用左闭右开形式 $[o_\ell,o_\ell+c_\ell)$，相邻区间首尾相接，计数之和等于珠子总数。若每个珠子有 $D$ 个连续分量，按珠子优先、分量连续的顺序存放，则标量表使用 $c_\ell$ 和 $o_\ell$，向量表使用 $Dc_\ell$ 和 $Do_\ell$。`MPI_Scatterv` 和 `MPI_Gatherv` 的偏移按对应数据类型的元素个数计算。

| 珠子数、组内进程数 | 标量计数 | 标量偏移 | 每珠 3 个分量时的计数 | 对应偏移 |
| --- | --- | --- | --- | --- |
| 7、3 | `[3, 2, 2]` | `[0, 3, 5]` | `[9, 6, 6]` | `[0, 9, 15]` |
| 3、4 | `[1, 1, 1, 0]` | `[0, 1, 2, 3]` | `[3, 3, 3, 0]` | `[0, 3, 6, 9]` |

第二行最后一个进程的区间是 `[3, 3)`。它在活动组中以零计数参加组内集合通信。尾批空闲则意味着整个组在该批没有轨迹，两种情况需要分别测试。第一阶段的向量长度来自通信测试数据，分片器本身不规定坐标、动量或电子态的具体形状。

### 资源所有权与失败处理

`Session` 采用 RAII 管理 MPI 的生命周期。MPI 尚未初始化时由会话初始化并负责最终释放。若外层已经初始化，当前会话借用 MPI，返回后外层仍能通信。若 MPI 已结束，应拒绝再次启动。`Communicator` 区分借用的 WORLD 与自身持有的派生通信域。只有持有者释放有效的派生句柄，非成员不得在空句柄上发起集合操作。

各进程在可能抛出异常的本地准备步骤结束后，先协调状态，再进入下一项集合操作。不能让一个进程提前返回，其他进程继续等待它参加广播或归约。同步点按数据依赖安排，避免用额外的全局屏障掩盖调用次序错误。

| 故障位置 | 协调方式 | 预期可观察结果 |
| --- | --- | --- |
| 根进程读入或校验失败 | WORLD 广播失败，跳过配置数据广播和通信域划分 | 指明文件或字段及约束，不创建本次输出 |
| 某进程分片准备失败 | 在 WORLD 归约本地状态，所有组停止后续准备 | 报告失败阶段和进程号，不进入输出步骤 |
| 某组根的组内操作失败 | 先向本组同步结果，再在约定的 WORLD 同步点汇合 | 其他组和空闲组都收到失败状态，无进程滞留 |
| 目录、快照或日志初始化失败 | 根进程向 WORLD 同步失败 | 指明路径，统一非零退出，不报告初始化完成。已经创建的目录或部分文件不能视为成功凭据 |

验收时应分别检查退出码、诊断和目录状态。不得为通过测试而自动切换并行模式、减少进程数、忽略写入失败或把超时当作正常失败。

## 七、预定的用户接口

### 命令行与输入

| 选项 | 默认值 | 预期行为 |
| --- | --- | --- |
| `-p` | `param.json` | 指定 JSON 文件，相对路径从运行目录解析 |
| `-d` | `default` | 指定输出目录，接受相对路径和绝对路径 |
| `-w` | `false` | 允许复用已有目录，允许更新本次输入快照。未指定时遇到已有目录应报错 |
| `-verbose` | `false` | 追加每个进程的 WORLD 编号、所属组、组内编号、是否为组根及珠子区间 |
| `-timing` | `false` | 报告初始化耗时，注明时间单位 |
| `-para_flag` | 根据 $W$ 选择 | 显式给定时按第六节校验，未知模式报错 |
| `--version`、`--help` | 按需查询 | 分别显示仓库版本和帮助 |

JSON 顶层必须是对象。`{}` 是合法的最小输入，空文件、语法错误和非对象输入应报错。若给出 `solver_parm`，其值应当是对象。第一阶段只从中解析下表所列字段。

| 字段 | 省略时的行为 | 校验条件 |
| --- | --- | --- |
| `ntraj` | 取 1 | 正整数，至少等于轨迹组数 |
| `nbead` | 取 1 | 正整数，允许少于组内进程数 |
| `ranks_per_trajectory` | 非混合模式由布局决定，混合模式缺失时报错 | 仅限 `hybrid_para`，应为正整数且整除 $W$ |

参数快照须保留 `model`、`model_parm`、`solver`、`solver_parm` 中的其他字段以及未知的嵌套内容。验证时按 JSON 的键、值、类型与数组顺序比较，检查科学参数没有被删改。有效默认值和实际并行布局从启动日志读取。`-s`、`-r` 和 `-read_seed` 留到科学输出、重启及随机数语义确定后再引入。

### 启动示例与预期输出

以下为程序实现后的试运行步骤。假设已在仓库根目录下的 `build/` 中构建程序，先记下可执行文件的绝对路径，再进入新的临时目录，避免覆盖已有输入。若使用第八节的构建目录，可将 `build` 换成 `build-gcc` 或 `build-intel`。

```bash
exe="$PWD/build/psipimd"
work=$(mktemp -d) && cd "$work" || exit 1
printf '{}\n' > param.json
"$exe" -p param.json -d serial
mpirun -n 4 "$exe" -p param.json -d calc -para_flag=calc_para

cat > hybrid.json <<'JSON'
{
    "solver_parm": {
        "ntraj": 10,
        "nbead": 32,
        "ranks_per_trajectory": 2
    }
}
JSON
mpirun -n 8 "$exe" -p hybrid.json -d hybrid -para_flag=hybrid_para -verbose -timing
```

串行示例应选 `no_para`。第二个示例只有一个珠子，4 个进程中有 3 个分到空区间。省略第二个示例的 `-para_flag` 并改用新目录时，应得到相同布局。混合示例有 4 组，每组两个进程分别持有 `[0, 16)` 和 `[16, 32)`。前两批安排轨迹 0 至 7，末批只有组 0、1 分别处理轨迹 8、9。

混合示例预期在 `hybrid/` 下产生 `input.json`、`<timestamp>.<pid>.log` 和 `psipimd.INFO`。日志沿用 NAD 的 glog 格式与立即刷新策略。省略日志前缀、详细布局和计时行后，汇总内容应与下例一致。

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

## 八、第一阶段验收方案

### 构建、安装与兼容性

在具备 CMake 3.17 或更高版本、C++17 编译器、Python 和配套 MPI 的环境中，从仓库根目录分别执行以下两组命令。使用新的构建目录，先单独构建 `psipimd`，再构建全部目标，避免已有 NAD 产物掩盖依赖问题。

```bash
# GCC
cmake -S . -B build-gcc -DBUILD_TESTS=ON -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++
cmake --build build-gcc --target psipimd --verbose -j4
cmake --build build-gcc -j4
cmake --install build-gcc --prefix "$PWD/build-gcc/stage"
./build-gcc/stage/bin/psipimd --version
(cd build-gcc && ctest --output-on-failure)
```

```bash
# Intel oneAPI，在已加载编译器和 MPI 环境的终端执行
cmake -S . -B build-intel -DBUILD_TESTS=ON -DCMAKE_C_COMPILER=icx -DCMAKE_CXX_COMPILER=icpx
cmake --build build-intel --target psipimd --verbose -j4
cmake --build build-intel -j4
cmake --install build-intel --prefix "$PWD/build-intel/stage"
./build-intel/stage/bin/psipimd --version
(cd build-intel && ctest --output-on-failure)
```

检查独立构建的编译和链接命令、实际头文件依赖及目标关系。不得编译 NAD 模型、Kernel 或求解器，不得构建或链接 `PSiNaD_shared`。安装后的 `bin/psipimd` 还要用最小输入启动一次。确认 CTest 实际注册并运行了 MPI 用例和 `mpi_trajectories`。缺少启动器、进程配额不足、跳过或未注册的用例均需记录为未验证。

### MPI 测试矩阵

下表给出明确的期望值。每组的珠子计数按组内进程号排列。末批只列活动组号，其余组应继续参加规定的全局协调。

| 模式 | $W$ | 轨迹数 | 珠子数 | $R$ | $G$ | 批次数 | 末批活动组 | 各组内的珠子计数 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `no_para` | 1 | 3 | 8 | 1 | 1 | 3 | 0 | `[8]` |
| `traj_para` | 4 | 10 | 8 | 1 | 4 | 3 | 0、1 | `[8]` |
| `calc_para` | 3 | 2 | 7 | 3 | 1 | 2 | 0 | `[3, 2, 2]` |
| `calc_para` | 4 | 1 | 3 | 4 | 1 | 1 | 0 | `[1, 1, 1, 0]` |
| `hybrid_para` | 4 | 3 | 1 | 2 | 2 | 2 | 0 | `[1, 0]` |
| `hybrid_para` | 8 | 5 | 7 | 2 | 4 | 2 | 0 | `[4, 3]` |

### 各项测试如何判定

- **`test_partition.cpp`** 用第六节的手算表直接检查计数、偏移和本地区间。检查首端、末端、无重叠、无遗漏及空区间。用多个分量长度检验从标量表到向量表的换算，并覆盖非法维度和索引。
- **`test_mpi_execution.cpp`** 用真实 MPI 进程核对 WORLD、组内和组根通信域的成员与顺序。按批收集活动组根报告的轨迹编号，排序后应恰为从 0 到 `ntraj - 1` 的全部整数。核对非 WORLD 根的组根能独立完成本组操作。
- **数据往返**可将轨迹编号、珠子编号和分量编号编码为可精确表示的小整数。每组根分别构造不同的数据，执行 `MPI_Scatterv`。每个进程根据预期全局珠子编号逐元素检查本地内容，再执行 `MPI_Gatherv` 并与原数组逐元素比较。仅检查往返结果可能漏掉分发和收集共用同一张错误偏移表的问题。
- **失败与生命周期**分别让单个工作进程和非 WORLD 根的组根抛出异常，覆盖存在空闲组的末批。为测试设置超时，并核对各进程观察到的失败状态。另测自行初始化、借用外层已初始化的 MPI 和结束后拒绝重入。借用会话销毁后，外层应仍能在 WORLD 上通信。
- **`test_startup.py`** 通过实际可执行文件核对第七节的选项、快照、日志和退出行为。用相对路径和绝对路径各运行一次。已有目录未给 `-w` 时应保留原文件，给出 `-w` 后应能复用。用普通文件占用输出路径或用目录占用 `input.json`，稳定触发根进程写入失败。
- **输入反例**包括文件缺失、错误 JSON、数组顶层、错误的 `solver_parm` 类型，以及用零、负数、布尔值、小数或字符串充当计数。另测未知模式、多进程显式 `no_para`、非混合模式误给组大小、混合模式缺少组大小或不能整除、轨迹数少于组数。每例均要求明确诊断和非零退出。
- **回归与审查**要求两套环境的原有 NAD 测试继续通过。独立审查者沿正常和异常路径核对每次集合操作的参与者与顺序、句柄所有权、日志和快照的唯一写入者，以及释放顺序。发现差异时，记录位置、影响、复现输入与复测结果。

## 九、后续科学接口的设计边界

### 非绝热路径积分

现有 [NAD 模型接口](../../../src/core/include/psnd/Model.h#L34-L53)继承 `Kernel`，需要 `Param`、`DataSet` 和内核的初始化、执行与结束流程。未来由 `pimd/interfaces/nad/` 负责适配，PIMD 求解器通过自己的电子模型接口发出请求。最外层程序持有 MPI 会话，电子模型按需借用明确指定的通信域。

适配器要说明输入的核坐标、珠子编号、单位和数组顺序。根据所选方法，还可能需要电子态数及表象、电子哈密顿矩阵及其核坐标导数、绝热能量、非绝热耦合或电子辅助变量。作用量、采样、传播和估计量由 PIMD 方法定义。确定方法后，先在固定构型上逐珠比较适配前后的电子量，再检查单态和适用的解耦极限。第一阶段不预设这些接口的具体字段和维度。

### 全同粒子与路径连接

源项目 `doc/doc_design/solvers/gibbs/Gibbs-PIMD-Solvers.md` 描述的是可分辨粒子的双盒 Gibbs 采样。盒间转移改变各盒粒子数。全同粒子的置换涉及虚时间路径两端如何连接，两者应分别设计和验收。

以闭合路径为例，令 $\mathbf{R}_i^{[s]}$ 表示粒子 $i$ 在第 $s$ 个珠子上的位置向量，各位置使用相同的长度单位。这里沿用[科学记号](../symbols.md)，珠子下标从 1 开始，程序中的分片编号为 $s-1$。若 $\pi$ 表示同种粒子之间的置换，则端点连接条件为 $\mathbf{R}_i^{[N_{\mathrm{bead}}+1]}=\mathbf{R}_{\pi(i)}^{[1]}$。

恒等置换给出每个粒子回到自身的闭合条件。非平凡置换可以让多个粒子的路径接成一个循环。分片器只须知道数据长度和编号，不应据此假定路径如何闭合。若采用递推计算交换权重的方法，也应允许求解器省去显式置换表。

| 未来组件 | 需要定义和验证的内容 |
| --- | --- |
| `core/topology` | 端点连接、置换循环、粒子种类限制和开放路径边界 |
| `core/action`、`core/estimators` | 所选路径连接下的作用量、统计权重、符号和估计量归一化 |
| `solvers/exchange` | 置换采样或权重递推方法，分别给出玻色子与费米子的少粒子参考结果 |
| `parallel`、`io` | 跨进程连接所需的数据交换、统计状态、置换状态及重启一致性 |

电子结构、路径连接与粒子统计、并行布局应能分别选择。未来组合多电子态与交换统计时，还需单独验证组合后的采样分布和估计量。两个模块分别通过测试不能证明组合方法正确。

## 十、进度与验收记录

下表用于区分已核对的设计依据、待实施工作和实际验收结果。每次更新记录日期、对应版本、环境、命令、预期与实测差异，以及尚未覆盖的条件。按[文档维护规则](../../README.md#documentation-maintenance)将完整审查记录留在所属模块，本文保留结论并链接已发布的设计页和测试入口。

| 事项 | 当前状态 | 后续应补充的证据 |
| --- | --- | --- |
| 迁移范围与源代码对照 | 2026-12-12 已核对 | 第二节记录了两个版本、调用路径及三处行为差异 |
| 原有 NAD 兼容性 | 已有历史基线，本次未复测 | 两套环境下迁移前后的 `mpi_trajectories` 和完整 CTest 结果 |
| 独立程序、编译依赖和安装 | 待实施 | 两套环境的独立构建、全项目构建与安装后启动结果 |
| 分片与 MPI 调度 | 待实施 | 六组布局的实测成员、计数、轨迹覆盖和逐元素对照 |
| 启动、输出与失败路径 | 待实施 | 输入快照、实际日志、失败诊断、退出状态及残留文件检查 |
| 独立审查和第一阶段验收 | 待实施 | 所有权与同步审查结论、复测结果、指南和设计页链接 |
| 阶段 2 至 8 | 仅规划 | 按各阶段前置条件和科学验证要求单独记录 |

第一阶段通过验收后，运行行为以 PIMD 模块的已验证设计页为准。本文保留迁移决策、阶段依赖和验收记录，便于后续追溯。
