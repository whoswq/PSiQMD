# PSiQMD 项目统一与 PIMD 模块迁移记录

**截至 2026-12-13，第四阶段已完成小分子经典 MD 和文件恢复。** 第一、二阶段对应提交 `65c5c42`。第三阶段的通用接口和核心目录调整分别基于 `c47785b` 和 `cc530f5`。第四阶段从 `5ee8513` 迁入 opendf `d26e2b6e` 的小分子势能与单珠传播。验收环境和结果见第九节。

- **运行 NAD** 时仍可使用原来的六个程序。样例和测试已迁到 [tests/nad/](../../../tests/nad/)。MPI、随机流和采样行为已恢复到 `6dd5a32`，多进程运行前请查看[已知限制](../../modules/nad/doc_design/overview.md#mpi-and-trajectory-state)。
- **运行 [psipimd](../../modules/pimd/doc_guide/startup.md)** 可检查新旧两种输入的并行布局，或按[水分子示例](../../modules/pimd/doc_guide/md.md)执行经典 MD，保存轨迹和检查点。
- **开发 PIMD** 可从[第三阶段通用接口](../../modules/pimd/doc_design/contracts-zh.md)和[设计原则](../../modules/pimd/doc_design/architecture-zh.md)入手。经典 MD 已接入这些接口，环聚合物传播留待第五阶段。

## 一、迁移目标与阶段安排

NAD 保留现有内部结构，整体移入 `src/nad/`。PIMD 在 `src/pimd/` 下分阶段迁入 opendf 的功能。两个模块共用第三方依赖和仓库版本信息，各自维护运行逻辑。全同粒子路径积分和多电子态 PIMD 暂不在此次迁移范围内。

| 阶段 | 当前进度 | 验收依据或待完成的验证 |
| --- | --- | --- |
| 1 | 已完成 `psipimd` 启动、日志和 MPI 分组 | 独立构建与安装、四种并行模式、集合通信、错误退出 |
| 2 | 已完成 NAD 目录迁移与 MPI 恢复 | 核对原路径、恢复范围和六个程序的位置。既有单测失败记录见第九节 |
| 3.1 至 3.5 | 已实现数据结构、模型与更新接口、控制流程和结构化输入 | 两个无继承关系的模型替身和两个更新函数分别验证绑定、数据所有权、调用顺序及不兼容组合的拒绝 |
| 3.6 | 串行及 MPI 求值调度已通过验证 | 六组布局核对逐珠结果、组根独立推进、零珠子进程、尾批空闲与异常退出 |
| 3.7 | 已验证随机流、样本进度、内存续算和初态导入 | 对照完整状态、样本和随机流 |
| 4 | 已迁入六种小分子势能、经典 MD、Langevin 热浴、轨迹和检查点 | 固定构型与导数、NVE 守恒、NVT 协方差、真实输入与跨布局续算 |
| 5 | 待迁入 NVT 与 NPT PIMD、坐标变换与弹簧项 | 解析模型、适用时的单珠极限、与源项目的同条件对照 |
| 6 | 待迁入 MT-PIMD、Gibbs、NCMC、CFCMC 等 | 逐方法校验采样分布、接受率定义、状态恢复与估计量 |

第三阶段沿用批准方案第十三节的细分编号。原迁移方案中的 HDF5 输出和文件续算归入第四阶段。后续迁入物理方法时，须按[独立验证要求](../scientific-computing.md#independent-checks)另行确定模型、参考值和容差。

## 二、目录迁移与构建调整

[架构文档](psiqmd-pimd-architecture-approved.markdown)列出迁移后的目录树。下表对照新旧路径。程序入口随所属模块移动，可执行文件仍直接生成在构建目录根部。

| 迁移对象 | 目标位置 | 处理方式 |
| --- | --- | --- |
| 原有 `src/core/`、`src/kernels/`、`src/models/`、`src/solvers/` | `src/nad/` 下的同名目录 | 整体移动，保留头文件层次、文件名和命名空间 |
| 原有 `src/cpprun/` | `src/nad/cpprun/` | 六个程序的入口、命令行定义和辅助文件一起移动 |
| PIMD | `src/pimd/solver/`、`src/pimd/model/`、`src/pimd/core/`、`src/pimd/cpprun/` | [程序入口](../../../src/pimd/cpprun/psipimd.cpp)调用 `core/` 中的启动与并行代码 |
| 原有 NAD 测试 | `tests/nad/` | 测试代码、样例输入、恢复用例和辅助文件一并归入，保留内部相对路径 |
| PIMD 测试 | `tests/pimd/` | 覆盖启动、分片、组内求值、数据、模型绑定、控制流程和内存恢复 |
| PIMD 脚本 | `scripts/pimd/` | 目前仅含占位文件，`scripts/` 中的其他脚本保留原路径 |

以后新增模块时，`src/<模块名>/cpprun/` 存放该模块的 `main()`，`tests/<模块名>/` 存放它的测试。`tests/` 下只设与源码模块对应的子目录。保留[顶层测试注册文件](../../../tests/CMakeLists.txt)及仓库的 `documentation` 检查。各模块的完整运行测试也归本模块管理。

### CMake 构建边界

[顶层 CMake](../../../CMakeLists.txt)配置版本和依赖，分别进入两个模块。[NAD 构建文件](../../../src/nad/CMakeLists.txt)从 `core/src/vars_list.cpp` 生成变量声明，收集四个子目录的源码，配置线性代数编译选项和六个程序入口。[Python 包装层](../../../wrappers/python/CMakeLists.txt)的包含路径也已更新。

[PIMD 构建文件](../../../src/pimd/CMakeLists.txt)通过 [MPIMod](../../../cmake/FindMPIMod.cmake)取得 MPI。可执行程序通过 `pimd_evaluation` 使用核心与并行库，通过 `pimd_pes` 和 `pimd_io` 调用 Fortran 势能与串行 HDF5，目标依赖见[模块架构](psiqmd-pimd-architecture-approved.markdown)第三节。两个模块的可执行文件都放在顶层构建目录，安装到前缀下的 `bin/`。单独安装 PIMD 使用 `--component pimd`。测试由[顶层注册文件](../../../tests/CMakeLists.txt)分发，实际路径见[项目地图](../../../PSiQMD.md)。

## 三、NAD 整体搬移与 MPI 恢复

### 恢复依据

独立仓库 PSiQMD 的 `main` 分支继承了原 PSiNad 仓库 `wcb-merge-pimd` 分支截至 `8031e36` 的历史。原分支从 `6dd5a32` 创建。分支的首个提交 `4ed0fb9` 同时修改了 MPI 启动、轨迹分配与归约、随机数和采样，并加入配套测试。恢复的目标是这次改动之前的行为。可用以下命令复核父提交与改动清单。

```bash
git rev-parse --short 4ed0fb9^
git diff --name-status 6dd5a32 4ed0fb9
```

### 处理顺序与范围

迁移时先将五个源码目录移入 `src/nad/`，把 NAD 测试归入 `tests/nad/`，核对路径后再在新位置撤销 `4ed0fb9` 的修改。下表列出原提交涉及的 17 个文件，路径按搬移前的仓库结构书写。

| 原路径或文件 | 数量 | 恢复范围 |
| --- | --- | --- |
| `src/cpprun/defined_gflags.{h,cpp}` 和 `mpi_guard.{h,cpp}` | 4 | 命令行参数同步、目录与快照写入、MPI 初始化、分组及归约 |
| `src/cpprun/` 下三个串行和三个 MPI 入口 | 6 | 还原 `psinad`、`psidyn`、`psisamp` 及其 MPI 版本的启动、轨迹循环和输出处理 |
| `src/kernels/` 下 `Kernel_Random` 和 `Kernel_Elec_Functions` 的头文件与实现 | 4 | 撤销按轨迹重新设置种子的改动，恢复原有随机数流初始化方式及电子初值记录时机 |
| `src/solvers/src/Sampling_Kernel.cpp` | 1 | 采样与电子初值记录的调用顺序 |
| `tests/mpi_trajectories.py` 和 `tests/CMakeLists.txt` | 2 | 撤销该提交新增的轨迹对照脚本及其 CTest 注册，保留后来加入的文档检查 |

仅撤销表中属于 `4ed0fb9` 的改动，保留后续独立修改、目录调整和其他模块的工作。例如，`tests/CMakeLists.txt` 中的 `documentation` 测试由后续提交 `be15f01` 加入，不能用旧版本覆盖整个文件。六个 NAD 程序继续构建，包括三个 `_mpi` 目标。

### 恢复后的判断

按新旧路径逐项比较搬移后的实现与 `6dd5a32`，区分必要的路径调整和行为变化。此前 `mpi_trajectories` 的通过记录只反映 `4ed0fb9` 引入的实现。恢复后不再据此承诺不同进程数下的轨迹随机流或输出一致。

**NAD 单元测试即使失败，也不阻塞恢复和后续迁移。** 如有失败，记录用例和现象即可，不为通过测试重新引入已撤销的适配，也不调整其他测试来掩盖差异。PIMD 的四种并行布局和验收条件独立保留。

## 四、PIMD 源码对照

第一阶段以 `opendf_dev/opendf` 的 `582c2bf` 为对照。第三阶段按 `4844e5b` 核对状态、控制流程与随机流。下表将源项目的 `solvers/solvers_statistics/common/pimd/` 简写为 `common/pimd/`。表中的对应关系按职责列出，PSiQMD 不要求沿用原项目的类层次或输入格式。

### 启动程序

源项目的 `main.cc` 设置运行环境后构造 `TaskManager`，由 `Task.h` 读取输入、创建模型和求解器。当前 [psipimd.cpp](../../../src/pimd/cpprun/psipimd.cpp) 解析命令行并调用启动接口，第五节列出它的实际执行顺序。从 `582c2bf` 到 `4844e5b`，下表所列文件以及 `Task.h`、`solvers/solver.cpp` 和 `common/pimd/pimd_run_control.cpp` 均未改动。

| opendf 对照位置 | PSiQMD 入口 | 当前行为 |
| --- | --- | --- |
| `utils/commonflags.cpp`、`utils/param_wrapper.h` | [psipimd.cpp](../../../src/pimd/cpprun/psipimd.cpp)、[startup.cpp](../../../src/pimd/core/control/startup.cpp)、[原始快照](../../../src/pimd/core/io/snapshot.cpp)和[输入解析](../../../src/pimd/core/io/input.cpp) | 入口解析命令行，启动程序读取原始 JSON 并确定并行模式，`parse_layout` 提取布局计数 |
| `utils/mpi_utils.cpp`、`solvers/pimd_execution_context.cpp`、`common/pimd/bead_parallel_data.h` | [runtime.cpp](../../../src/pimd/core/parallel/runtime.cpp) | 校验分组，管理 MPI 会话和派生通信域，计算批次、轨迹编号与珠子区间 |
| `main.cc` 中的日志设置、`common/pimd/pimd_collective.h` | [startup.cpp](../../../src/pimd/core/control/startup.cpp) 与[集合操作](../../../src/pimd/core/parallel/runtime.h) | 各进程协调准备状态，WORLD 根进程写入快照并核验日志 |

### 第三阶段的库接口

在 opendf 中，`Solver::run()` 创建执行环境并协调轨迹运行。PSiQMD 将相应工作分给输入、状态、求值、控制与恢复接口。下表所列路径在第三阶段由测试程序组装。第四阶段通过 [run.cpp](../../../src/pimd/solver/md/run.cpp) 接入实际计算。

| opendf 对照位置 | PSiQMD 入口 | 已核对的行为 |
| --- | --- | --- |
| `Task.h`、`common/pimd/pimd_state.h` | [MD 输入](../../../src/pimd/solver/md/input.cpp)、[体系](../../../src/pimd/core/state/system.h)与[组件选择](../../../src/pimd/core/control/setup.h) | 从原始输入解析方法参数和单位，独立读取体系与初始构型，汇总所需导数并检查模型能力 |
| `common/pimd/pimd_state.h`、`common/pimd/bead_parallel_data.h` | [传播状态](../../../src/pimd/core/state/phase_space.h)、[力计算结果](../../../src/pimd/core/state/force_frame.h)与[本地求值](../../../src/pimd/core/evaluation/local.cpp) | 分别保存传播坐标、实空间坐标、原始物理梯度、采样梯度和传播梯度。单构型接口只写入请求的输出 |
| `solvers/pimd_execution_context.cpp`、`common/pimd/pimd_collective.h` | [run_trajectories](../../../src/pimd/core/evaluation/group.cpp) | 库内执行批次循环，组根推进轨迹，工作进程按请求计算本地分片。各组在批次结束时协调状态 |
| `solvers/solver.cpp`、`common/pimd/pimd_run_control.cpp` | [run_trajectory](../../../src/pimd/core/control/trajectory.cpp) 与[完整更新接口](../../../src/pimd/core/control/update.h) | 安排准备、完整更新、检查、采样、交换和检查点。具体更新函数决定内部子步及求值时刻 |
| `utils/random_utils.cpp`、`common/pimd/pimd_lifecycle.cpp` | [随机引擎](../../../src/pimd/core/math/random.h)和[运行进度](../../../src/pimd/core/state/run_state.h) | 沿用 `trajectory_seeded_engine` 的播种顺序，由运行种子和全局轨迹编号决定初始随机流 |
| `common/pimd/pimd_output.cpp`、`common/pimd/pimd_checkpoint.cpp` | [样本写出回调](../../../src/pimd/core/control/trajectory.h)与[恢复入口](../../../src/pimd/core/io/restart.h) | 写入成功后才更新样本进度。完整续算核对状态和已有输出，初态导入按指定字段创建新段 |

### 与源项目的行为差异

1. **默认并行模式。** 源项目在 `utils/commonflags.cpp` 把 `para_flag` 注册为 `no_para`。新入口区分用户省略该选项和显式指定 `no_para`。前者根据进程数选择模式，后者在多进程下报错。
2. **多组与文件访问。** 源项目对多组运行检查并行 HDF5 支持。PSiQMD 由各组根按全局轨迹编号分别读写文件，四种模式均可使用串行 HDF5。
3. **失败退出。** 源入口在部分多进程失败路径调用 `MPI_Abort`。新入口对仍可协调的启动错误先同步状态，再按所有权释放资源。进程崩溃、通信失效等情形超出这一保证。

### 第四阶段的实际计算

- **文件恢复。** [轨迹与检查点](../../modules/pimd/doc_design/md-files.md)由组根读写。续算核对原有输出和检查点后向新目录复制有效前缀。初态导入重新建立随机流和求力结果。启动快照 `input.json` 只保存输入。
- **物理计算。** [小分子适配器](../../../src/pimd/model/molecular_pes/smallmol.cpp)调用 opendf 的六种 Fortran 势能。[传播子](../../../src/pimd/solver/md/dynamics.cpp)沿用单珠的两次半步漂移，连接[热浴](../../../src/pimd/solver/thermostat/langevin.cpp)与[显式随机引擎](../../../src/pimd/core/math/random.cpp)。

## 五、psipimd 的启动流程

| 顺序 | 参与者 | 操作及进入下一步的条件 |
| --- | --- | --- |
| 1 | 各进程 | 解析命令行。帮助和版本查询直接返回，不要求输入文件或输出目录 |
| 2 | 各进程 | 检查 MPI 状态，按需初始化，取得世界通信域 `MPI_COMM_WORLD`（下称 WORLD）的进程号与大小 |
| 3 | WORLD 根进程 | 读取 JSON，根据实际进程数解析模式并校验配置。先广播成功或失败状态，成功后再广播各进程所需的有效配置 |
| 4 | WORLD 全体 | 按相同顺序划分组内通信域和组根通信域，缓存成员身份，计算批次与本地珠子范围 |
| 5 | WORLD 全体 | 归约各进程的准备状态。若任一进程失败，全体走失败分支。详细模式还需收集各进程的实际布局 |
| 6 | WORLD 根进程 | 创建或按授权复用输出目录，写入并关闭 `input.json`，同步文件操作结果 |
| 7 | WORLD 根进程 | 初始化日志，输出配置、布局及可选计时。协调日志初始化结果，成功后才报告启动完成 |
| 8 | 各轨迹组 | 仅完整计算执行批次。每组组根管理状态、随机流和文件。批次结束协调结果，全部成功后核对完成日志 |
| 9 | 各通信域成员 | 结束日志使用，先释放组根通信域，再释放组内通信域，最后由 MPI 初始化者结束会话 |

启动过程中只读一次输入文件。根进程向 WORLD 广播五个整数，依次为轨迹数、珠子数、每条轨迹的进程数、详细日志开关和计算开关。执行 MD 时还要在划分通信域前分发原始输入和输出路径，由各进程解析并准备本地模型。[运行时设计](../../modules/pimd/doc_design/runtime.md)说明了字段范围、资源归属和失败后可能留下的文件。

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

第二行最后一个进程的区间是 `[3, 3)`。它在活动组中以零计数参加组内集合通信。尾批空闲则意味着整个组在该批没有轨迹，两种情况需要分别测试。分片器只计算元素数与偏移。第三阶段的[组内求值服务](../../modules/pimd/doc_design/runtime.md#evaluation-service)按坐标、能量和各类导数的分量数分别准备分片表。完整传播状态与随机引擎只由组根持有。

### 资源所有权与失败处理

PIMD 在 `core/` 中采用 RAII 管理 MPI 的生命周期。MPI 尚未初始化时由会话初始化并负责最终释放。若外层已经初始化，当前会话借用 MPI，返回后外层仍能通信。若 MPI 已结束，应拒绝再次启动。管理通信域时应区分借用的 WORLD 与自身持有的派生通信域。只有持有者释放有效的派生句柄，非成员不得在空句柄上发起集合操作。

各进程在可能抛出异常的本地准备步骤结束后，先协调状态，再进入下一项集合操作。不能让一个进程提前返回，其他进程继续等待它参加广播或归约。同步点按数据依赖安排，避免用额外的全局屏障掩盖调用次序错误。

| 故障位置 | 协调方式 | 预期可观察结果 |
| --- | --- | --- |
| 根进程读入或校验失败 | WORLD 广播失败，跳过配置数据广播和通信域划分 | 指明文件或字段及约束，不创建本次输出 |
| 某进程分片准备失败 | 在 WORLD 归约本地状态，所有组停止后续准备 | 报告失败阶段和进程号，不进入输出步骤 |
| 本地求值失败 | 在 `bead_comm` 内归约状态，失败时跳过结果收集 | 组根收到错误，即使回调捕获异常并返回，本批仍失败 |
| 组根在求值前后异常退出 | 组根通知工作进程结束服务，各组在批次末尾参加 WORLD 状态归约 | 空闲组也收到失败状态，后续批次不会启动 |
| 目录、快照或日志初始化失败 | 根进程向 WORLD 同步失败 | 指明路径，统一非零退出，不报告初始化完成。已经创建的目录或部分文件不能视为成功凭据 |

验收时应分别检查退出码、诊断和目录状态。不得为通过测试而自动切换并行模式、减少进程数、忽略写入失败或把超时当作正常失败。

## 七、已实现的启动接口

### 命令行与输入

| 选项 | 默认值 | 行为 |
| --- | --- | --- |
| `-p` | `param.json` | 指定 JSON 文件，相对路径从运行目录解析 |
| `-d` | `default` | 指定输出目录，接受相对路径和绝对路径 |
| `-w` | `false` | 允许复用已有目录。布局检查可更新快照，MD 要求目录为空。未指定时遇到已有目录应报错 |
| `-verbose` | `false` | 追加每个进程的 WORLD 编号、所属组、组内编号、是否为组根及珠子区间 |
| `-timing` | `false` | 报告初始化耗时，注明时间单位 |
| `-para_flag` | 根据 $W$ 选择 | 显式给定时按第六节校验，未知模式报错 |
| `--version`、`--help` | 按需查询 | 分别显示仓库版本和帮助 |

JSON 顶层必须是对象。`{}` 是合法的最小输入。启动程序支持两种计数写法，详见[启动指南](../../modules/pimd/doc_guide/startup.md#choose-a-layout)。若提供 `solver_parm`，其值必须是对象，且不能同时在 `control`、`solver` 或 `parallel` 中指定下表的布局计数。所有计数均须为 MPI `int` 范围内的正整数。

| opendf 写法 | 分区写法 | 省略时的行为与约束 |
| --- | --- | --- |
| `solver_parm.ntraj` | `control.ntraj` | 默认 1，至少等于轨迹组数 |
| `solver_parm.nbead` | `solver.nbead` | 默认 1，可少于组内进程数 |
| `solver_parm.ranks_per_trajectory` | `parallel.ranks_per_trajectory` | 仅 `hybrid_para` 要求提供，且必须整除 $W$。其他模式由布局决定，显式提供时报错 |

`input.json` 逐字节保留原文件。启动程序用 `parse_layout` 提取布局计数。[求解器注册表](../../../src/pimd/solver/registry.cpp)复用布局解析并调用所选方法的输入读取器。两个接口均拒绝重复键和解析时溢出的数字，详见[输入契约](../../modules/pimd/doc_design/runtime.md#input-and-output)。仅检查布局时不绑定模型与求解器。命令行仍不支持 `-s`、`-r` 和 `-read_seed`。

### 启动示例与预期输出

以下步骤用于检查启动结果。假设已在仓库根目录下的 `build/` 中构建程序，先记下可执行文件的绝对路径，再进入新的临时目录，避免覆盖已有输入。使用 Intel 示例时，将 `build` 换成 `build-intel`。请使用与构建时 MPI 配套的启动器，可从构建目录的 `CMakeCache.txt` 读取 `MPIEXEC_EXECUTABLE`。

```bash
exe="$PWD/build/psipimd"
launcher=$(sed -n 's/^MPIEXEC_EXECUTABLE:FILEPATH=//p' build/CMakeCache.txt)
work=$(mktemp -d) && cd "$work" || exit 1
printf '{}\n' > param.json
"$exe" -p param.json -d serial
test -x "$launcher" || exit 1
"$launcher" -n 4 "$exe" -p param.json -d calc -para_flag=calc_para

cat > hybrid.json <<'JSON'
{
    "solver_parm": {
        "ntraj": 10,
        "nbead": 32,
        "ranks_per_trajectory": 2
    }
}
JSON
"$launcher" -n 8 "$exe" -p hybrid.json -d hybrid -para_flag=hybrid_para -verbose -timing
cmp hybrid.json hybrid/input.json
cat hybrid/psipimd.INFO
```

串行示例应选 `no_para`。第二个示例只有一个珠子，4 个进程中有 3 个分到空区间。省略第二个示例的 `-para_flag` 并改用新目录时，应得到相同布局。混合示例有 4 组，每组两个进程分别持有 `[0, 16)` 和 `[16, 32)`。前两批安排轨迹 0 至 7，末批只有组 0、1 分别处理轨迹 8、9。

混合示例预期在 `hybrid/` 下产生 `input.json`、`<timestamp>.<pid>.log` 和 `psipimd.INFO`。PIMD 自行配置 glog，沿用 NAD 用户熟悉的日志格式和立即刷新策略。省略日志前缀、详细布局和计时行后，汇总内容应与下例一致。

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

## 八、构建与验收

### 复核当前 PIMD 迁移进度

在已递归初始化子模块、用 `-DBUILD_TESTS=ON` 配置好 `build/` 的仓库根目录执行以下命令。完整测试还需 Eigen 子模块、NumPy 和 h5py。首次配置可参照[构建指南](../../modules/pimd/doc_guide/startup.md#build-and-install)。

```bash
cmake --build build --target pimd_tests --parallel 4
ctest --test-dir build -R '^(pimd_|documentation$)' --output-on-failure --no-tests=error
```

有 MPI 启动器且能运行 8 个进程时，应通过 [25 项 PIMD 测试](../../../tests/pimd/CMakeLists.txt)和 1 项文档检查。原有 13 项覆盖分片、启动、布局和本地接口，新增 12 项覆盖数学工具、势能、动力学、文件与程序执行。缺少启动器时须核对实际测试清单。单独检查文档可执行 `python3 docs/check_docs.py`。

### 复核两个模块的程序位置和依赖

使用当前 glog 子模块时，在具备 CMake 3.22 或更高版本、C、C++17 和 Fortran 编译器、HDF5 C 库、Python 3 和配套 MPI 的环境中，从仓库根目录分别执行以下两组命令。使用新的构建目录，先单独构建 `psipimd`，再构建全部目标，避免已有 NAD 产物掩盖依赖问题。

```bash
# GCC
cmake -S . -B build -DBUILD_TESTS=ON -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ -DCMAKE_Fortran_COMPILER=gfortran
cmake --build build --target psipimd --verbose -j4
./build/psipimd --version
cmake --build build -j4
cmake --install build --prefix "$PWD/build/stage"
./build/stage/bin/psipimd --version
(cd build && ctest --output-on-failure)
```

```bash
# Intel oneAPI，在已加载编译器和 MPI 环境的终端执行
cmake -S . -B build-intel -DBUILD_TESTS=ON -DCMAKE_C_COMPILER=icx -DCMAKE_CXX_COMPILER=icpx -DCMAKE_Fortran_COMPILER=ifx
cmake --build build-intel --target psipimd --verbose -j4
./build-intel/psipimd --version
cmake --build build-intel -j4
cmake --install build-intel --prefix "$PWD/build-intel/stage"
./build-intel/stage/bin/psipimd --version
(cd build-intel && ctest --output-on-failure)
```

检查独立构建的编译和链接命令、实际头文件依赖及目标关系。`psipimd` 不得编译 NAD 模型、Kernel 或求解器，不得构建或链接 `PSiNaD_shared`。安装后的 `bin/psipimd` 还要用最小输入启动一次。

从仓库根目录核对七个程序的位置。以下以 `build/` 为例，Intel 构建用 `build-intel/` 做相同检查。

```bash
(
    for program in psinad psidyn psisamp psinad_mpi psidyn_mpi psisamp_mpi psipimd
    do
        test -f "build/$program" && test -x "build/$program" || exit 1
    done
)
```

按[运行时设计](../../modules/pimd/doc_design/runtime.md#failure-handling-and-checks)单独运行 PIMD 测试，分开记录 PIMD、NAD 和文档检查的结果。确认 CTest 实际运行了以下 PIMD 并行用例。缺少启动器、进程配额不足、跳过或未注册的用例均需记录为未验证。NAD 恢复后的测试按第三节处理。

### PIMD 的 MPI 测试矩阵

四种并行模式共测六组布局。`pimd_calc_empty` 和 `pimd_hybrid_empty` 分别覆盖 `calc_para` 和 `hybrid_para` 下有进程分到零个珠子的情况。每组的珠子计数按组内进程号排列。末批只列活动组号，其余组应继续参加规定的全局协调。

| CTest 用例 | $W$ | 轨迹数 | 珠子数 | $R$ | $G$ | 批次数 | 末批活动组 | 各组内的珠子计数 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `pimd_no_para` | 1 | 3 | 8 | 1 | 1 | 3 | 0 | `[8]` |
| `pimd_traj_para` | 4 | 10 | 8 | 1 | 4 | 3 | 0、1 | `[8]` |
| `pimd_calc_para` | 3 | 2 | 7 | 3 | 1 | 2 | 0 | `[3, 2, 2]` |
| `pimd_calc_empty` | 4 | 1 | 3 | 4 | 1 | 1 | 0 | `[1, 1, 1, 0]` |
| `pimd_hybrid_empty` | 4 | 3 | 1 | 2 | 2 | 2 | 0 | `[1, 0]` |
| `pimd_hybrid_para` | 8 | 5 | 7 | 2 | 4 | 2 | 0 | `[4, 3]` |

### 各项测试如何判定

- **分片测试**用第六节的手算表直接检查计数、偏移和本地区间。检查首端、末端、无重叠、无遗漏及空区间。用多个分量长度检验从标量表到向量表的换算，并覆盖非法维度和索引。
- **并行测试**用真实 MPI 进程核对 WORLD、组内和组根通信域的成员与顺序。按批收集活动组根报告的轨迹编号，排序后应恰为从 0 到 `ntraj - 1` 的全部整数。核对非 WORLD 根的组根能独立完成本组操作。
- **[组内求值](../../../tests/pimd/group_evaluation.cpp)**让不同轨迹发出不同次数的请求，按全局轨迹编号核对随机流，逐珠核对能量与各类导数的标记值。分到零个珠子的进程不得调用模型。若组根捕获了求值异常，本批仍须失败，后续批次不得启动。
- **[本地接口](../../modules/pimd/doc_design/contracts-zh.md)**分别用 `pimd_data`、`pimd_evaluation`、`pimd_control` 和 `pimd_restart` 核对数据所有权、模型绑定、更新与采样顺序、完整续算和初态导入。
- **数据往返**可将轨迹编号、珠子编号和分量编号编码为可精确表示的小整数。每组根分别构造不同的数据，执行 `MPI_Scatterv`。每个进程根据预期全局珠子编号逐元素检查本地内容，再执行 `MPI_Gatherv` 并与原数组逐元素比较。仅检查往返结果可能漏掉分发和收集共用同一张错误偏移表的问题。
- **失败与生命周期**分别让单个工作进程和非 WORLD 根的组根抛出异常，覆盖存在空闲组的末批。为测试设置超时，并核对各进程观察到的失败状态。另测自行初始化、借用外层已初始化的 MPI 和结束后拒绝重入。借用会话销毁后，外层应仍能在 WORLD 上通信。
- **启动测试**通过实际可执行文件核对第七节的选项、快照、日志和退出行为。用相对路径和绝对路径各运行一次。已有目录未给 `-w` 时应保留原文件，给出 `-w` 后应能复用。用普通文件占用输出路径或用目录占用 `input.json`，稳定触发根进程写入失败。
- **输入反例**包括文件缺失、错误 JSON、重复键、数字溢出、新旧布局混用、数组顶层、错误的 `solver_parm` 类型，以及用零、负数、布尔值、小数或字符串充当计数。另测未知模式、多进程显式 `no_para`、非混合模式误给组大小、混合模式缺少组大小或不能整除、轨迹数少于组数。每例均要求明确诊断和非零退出。
- **PIMD 独立审查**沿正常和异常路径核对每次集合操作的参与者与顺序、句柄所有权、日志和快照的唯一写入者，以及释放顺序。发现差异时，记录位置、影响、复现输入与复测结果。

## 九、进度与验收记录

每次更新记录日期、对应版本、环境、命令、预期与实测差异，以及尚未覆盖的条件。按[文档维护规则](../../README.md#documentation-maintenance)将完整审查记录留在所属模块，本文保留结论并链接已发布的设计页和测试入口。

| 事项 | 当前状态 | 核对依据或待补充的证据 |
| --- | --- | --- |
| 架构与迁移范围 | 2026-12-13 已修订 | [当前目录与构建依赖](psiqmd-pimd-architecture-approved.markdown)，原架构批准稿保存在 `fc96932` |
| 分支历史与 opendf 源码对照 | 已核对 | NAD 的 `6dd5a32` 与 `4ed0fb9` 差异，opendf 的启动路径（`582c2bf`）与第三阶段接口对照（`4844e5b`） |
| NAD 整体搬移与 MPI 恢复 | 已完成 | 先核对 1390 个路径的纯搬移，再反向应用 `4ed0fb9` 的变更。15 个源码文件与 `6dd5a32` 的差别仅为两处后续 GPL 声明。移除了轨迹对照脚本和注册，保留文档测试 |
| PIMD 独立程序、构建和安装 | 已通过 | 两套工具链均可独立构建、按组件安装并用 `{}` 启动。编译、头文件依赖及链接命令均未引入 NAD 实现 |
| PIMD 分片与 MPI 调度 | 已通过 | [手算分片](../../../tests/pimd/partition.cpp)与[六组真实 MPI 布局](../../../tests/pimd/parallel.cpp)覆盖进程归属、轨迹覆盖、标量与向量往返、空区间、尾批和会话所有权 |
| PIMD 启动、输出与失败路径 | 已通过 | [串行与 MPI 启动用例](../../../tests/pimd/startup.py)核对快照、日志、拒绝输入、目录保护和写入错误 |
| 测试与脚本归属 | 已完成 | `tests/nad/`、`tests/pimd/` 分属两模块，`scripts/` 只新增 `pimd/` |
| PIMD 第一阶段验收 | 已通过 | 独立审查确认通信顺序与所有权。已禁用额外日志链接并在尾写核验后向终端报告完成。见[启动指南](../../modules/pimd/doc_guide/startup.md)和[运行时设计](../../modules/pimd/doc_design/runtime.md) |
| 阶段 3.1 至 3.7 | 通用接口通过测试替身验证 | [接口与验收用例](../../modules/pimd/doc_design/contracts-zh.md)覆盖结构化输入、数据、绑定、轨迹控制、组内求值、随机流及内存恢复 |
| 阶段 4 | 已完成 | 六种势能和经典 MD 的独立验收、HDF5 输出、文件续算和初态导入见下文 |
| 阶段 5 至 6 | 仅规划 | 后续按各方法的科学验证要求单独记录 |

### 2026-12-12 首次验收环境与结果

基于 `ba96e89` 的工作树，使用 Linux、CMake 3.22.1、Python 3.11 和 Release 构建。GCC 11.4 配 Open MPI 4.1.2，icx/icpx 2026.2.1 配 Intel MPI 2021.19.2。GCC 配置在第八节命令上显式指定 `-DMPI_C_COMPILER=/usr/bin/mpicc.openmpi -DMPI_CXX_COMPILER=/usr/bin/mpic++.openmpi -DMPIEXEC_EXECUTABLE=/usr/bin/mpiexec.openmpi`。两套环境均核对了构建目录和安装目录中七个程序的 `--version`。另在新目录关闭 NAD 程序和共享库，单独执行[构建与安装步骤](../../modules/pimd/doc_guide/startup.md#build-and-install)。

- 在两个构建目录内分别执行 `ctest -R '^pimd_' --output-on-failure`，均通过 9 项。文档检查另行执行 `python3 docs/check_docs.py`。
- NAD 各有 37 项单测通过、27 项失败，与[既有审查记录](../../modules/nad/doc_develop/notes/dynamics_architecture_review_zh.md)的统计一致。其中 `DataSet Information Retrieval` 和 `Einsum handles edge cases correctly` 发生段错误。[串行 FMO 续算对照](../../modules/nad/doc_develop/runbooks/validation.md#fmo-restart)均通过，原始输出 3 行，续算输出 5 行。
- 恢复后的 NAD 在 Intel MPI 两进程同时建目录时出现一次 `create_directory failed`，另一进程等待至 30 秒超时。改用[预建空目录和 `-w`](../../modules/nad/doc_develop/runbooks/validation.md#kernel-and-mpi-checks)后，两套环境的 `psinad_mpi` 与 `psisamp_mpi` 都通过启动检查。恢复范围保留这一限制，不据此保证跨进程数的随机流与归约结果一致。

首次验收未验证跨节点运行、进程崩溃或通信中断。当时尚未进行 PIMD 物理量或重启验证。

### 2026-12-12 在 `1c5b5ac` 上复核

继 `65c5c42` 之后，`efb76ce` 和 `1c5b5ac` 移除了根目录的 `sub_lhc.sh` 和 `task_lhc.sh`，并将本地缓存和 VS Code 工作区设置排除在版本管理之外。模块源码、构建规则和测试均未改变。

在独立检出目录用 GCC 11.4、Open MPI 4.1.2、CMake 3.22.1、Python 3.11.7 和 Release 配置复核。沿用首次验收的 MPI 路径，先构建 `psipimd` 和两个 PIMD 测试目标并按组件安装，再全量构建和安装。安装目录中七个程序的 `--version` 均指向 `1c5b5ac`。

- `ctest --test-dir build -R '^pimd_' --output-on-failure --no-tests=error` 通过全部 9 项。第七节示例分别得到 1、1、3 批，混合模式的输入与快照逐字节相同。
- [NAD 两进程启动检查](../../modules/nad/doc_develop/runbooks/validation.md#kernel-and-mpi-checks)和[串行 FMO 续算](../../modules/nad/doc_develop/runbooks/validation.md#fmo-restart)通过。续算保留原有 3 行，完整的 5 行与连续运行一致。两个反例分别因时间网格不兼容和缺少记录键而退出。
- `ctest --test-dir build -E '^(pimd_|documentation$)' --output-on-failure --no-tests=error` 运行 64 项 NAD 单测，37 项通过、27 项失败。失败数和两项段错误与首次验收一致。本次未重跑 Intel 工具链。

### 2026-12-13 第三阶段通用接口

基于 `c47785b` 的工作树，按第八节的 PIMD 命令复核[第三阶段批准方案](../../modules/pimd/doc_proposals/solvers/stage-3-approved-zh.md)中的通用接口。与第一阶段相比，增加了 4 项本地测试，并在原有 6 项布局中加入组内求值和失败处理检查。

| 单机环境 | 构建配置 | 结果 |
| --- | --- | --- |
| GCC 11.4、Open MPI 4.1.2 | Release，`build/` | 13 项 PIMD 测试和 1 项文档检查全部通过 |
| icpx 2026.2.1、Intel MPI 2021.19.2 | Release，`build-only-intel/` | 13 项 PIMD 测试和 1 项文档检查全部通过 |
| GCC、Open MPI | Debug，AddressSanitizer 与 UndefinedBehaviorSanitizer | 4 项本地测试和 6 项布局测试通过。MPI 测试关闭了泄漏检查 |

[内存续算用例](../../../tests/pimd/restart.cpp)在第 3 步保存检查点，再续算至第 8 步。与连续运行相比，方法状态、统计量、随机引擎和分布缓存的下一次取样一致。两次运行均只在第 0、2、4、6、8 步记录样本，样本值逐项相同，下一步均为第 9 步。初态导入另用新种子和轨迹编号，步号与输出进度重新开始。

以上结果限于单机、测试替身和内存检查点。尚未验证 HDF5 读写、跨进程续算、具体力场或积分器的物理正确性，也未覆盖跨节点运行、进程崩溃或通信中断。

### 2026-12-13 核心目录与输入解析

基于 `cc530f5` 的工作树将 `core/` 调整为[七个子目录](../../modules/pimd/doc_design/architecture-zh.md)。原来的体系和数据定义合并到 `state/`，随机引擎移入 `math/`，时间表从轨迹控制接口中分离。输入解析和原始快照读写归入 `io/`。NAD 的输入实现保持不变。

在单机 Release 构建中按第八节复核。使用 GCC 11.4 与 Open MPI 4.1.2 时，调整前、仅调整目录和提取时间表后以及统一解析后，13 项 PIMD 测试均通过。最终版本还用 icpx 2026.2.1 与 Intel MPI 2021.19.2 通过了全部 13 项测试。两套工具链下的文档检查均通过。

另在不含 NAD、configor 和 toml11 的源码副本中构建 `psipimd` 并安装 `pimd` 组件。安装后的程序通过单进程和四进程混合并行启动检查，两个 `input.json` 均与原文件逐字节一致。该副本的 13 项 PIMD 测试也全部通过。

[输入用例](../../../tests/pimd/control.cpp)对同一完整输入核对两种接口的三个计数，并检查科学计数法、64 位种子和时间单位。[启动用例](../../../tests/pimd/startup.py)还覆盖非布局字段中的重复键和数值溢出。旧启动程序会改写供解析的数字副本，因此曾接受 `{"extra":1e400}`。现在两个接口都在解析时拒绝该输入，启动失败时不创建输出目录。

### 2026-12-13 第四阶段小分子势能与经典 MD

以 `5ee8513` 为起点，按第八节命令复核至 `83ef696`。在单机上使用串行 HDF5 1.14.3 和 HighFive 2.2.2。GCC 11.4、gfortran、Open MPI 4.1.2 与 icpx、ifx 2026.2.1、Intel MPI 2021.19.2 的 Release 构建均通过 25 项 PIMD 测试。按组件安装后，两套程序均完成[水分子示例](../../modules/pimd/doc_guide/examples/water-md.json)。另在无 NAD 源码的副本中完成 GCC 构建、25 项测试、安装及示例运行。关闭 PIMD 后单独构建了 `psinad`。

- [六种势能](../../modules/pimd/doc_design/model/smallmol.md#equivalence-and-limits)在存档坐标下与 opendf `d26e2b6e` 的同条件结果一致。保留历史数据和容差，分别记录 H₂O₂、CH₂O 和 H₅O₂⁺ 的既有超差。原项目的 [NH₃ 氢原子交换偏差](../../modules/pimd/doc_proposals/model/nh3-exchange.md)也可复现，未改动拟合公式。
- [独立动力学检查](../../modules/pimd/doc_design/solvers/md.md#independent-checks)中，谐振子步长减半后，NVE 最大相对能量误差从 0.00375 降至 0.0009375。H₅O₂⁺ 两组初态在 1 ps 内的最大能量偏差分别从 1.31e-6、6.76e-6 降至 3.22e-7、1.53e-6 hartree。BAOAB 协方差相对残差不超过 2.36e-16。8192 条独立轨迹的末态位置和动量二阶矩分别为 1.25915 ± 0.01953、1.02783 ± 0.01641，误差为一个理论标准误，有限步长预期值为 1.25 和 1.05。
- [程序级检查](../../../tests/pimd/md.py)覆盖四种布局、空分片、尾批和组根错误。第 5 步保存的检查点位于记录步之间，从轨迹并行切换到混合并行续算，逐项对照样本、帧、末态和引擎。独立审阅后补充了恢复边界处末次样本和帧的核对，以及初态导入的分子类型检查。
- GCC Debug 对 C 和 C++ 启用 AddressSanitizer 与 UndefinedBehaviorSanitizer，Fortran 启用边界检查，25 项均通过。整套运行关闭泄漏检测，单独开启泄漏检测复核 HDF5 用例。结果限于同一工具链内的重放，未验证跨节点、进程崩溃或掉电恢复。
