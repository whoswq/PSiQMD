# PSiQMD 项目统一与 PIMD 模块迁移方案

**截至 2026-12-12，第一、二阶段已在 `65c5c42` 完成。** 随后的 `efb76ce` 和 `1c5b5ac` 移除了根目录的 `sub_lhc.sh` 和 `task_lhc.sh`，并将本地缓存和 VS Code 工作区设置排除在版本管理之外。模块源码、构建规则和测试均未改变。第九节记录验收结果和未覆盖的条件。

- **从 PSiNaD 迁移的用户**可继续使用原来的六个 NAD 程序。样例和测试已迁到 [tests/nad/](../../../tests/nad/)。MPI、随机流和采样行为已恢复到 `6dd5a32`，多进程运行前请查看[已知限制](../../modules/nad/doc_design/overview.md#mpi-and-trajectory-state)。
- **从 opendf 迁移的用户**可用 [psipimd](../../modules/pimd/doc_guide/startup.md) 核对输入快照、轨迹分组和珠子分片。启动成功只表示布局准备完毕。`model/` 和 `solver/` 目前仅有占位文件。
- **下一步是第三阶段**，需要定义模型输入与状态、随机流、HDF5 输出和重启。第四节列出可沿用的实现及尚待确定的接口。

## 一、迁移目标与阶段安排

NAD 保留现有内部结构，整体移入 `src/nad/` 后恢复分支创建时的 MPI 实现。PIMD 从 opendf 分阶段迁入 `src/pimd/`，单独实现启动、并行和科学计算功能。两个模块共用第三方依赖和仓库版本信息。各自的基础逻辑留在模块内，等所有功能稳定后再考虑是否提取。

本次规划不涉及全同粒子路径积分和多电子态 PIMD，暂不指定它们的模块归属，也不为此设计跨模块接口。新增模块时直接在 `src/` 下建立同级目录。

| 阶段 | 迁移内容 | 验收依据 |
| --- | --- | --- |
| 1 | `psipimd`、运行参数、日志、MPI 和启动测试 | 独立构建与安装、四种布局、集合通信、错误退出 |
| 2 | 将现有 NAD 源码和测试整体归入对应目录，随后恢复本分支改动前的 NAD MPI 行为 | 核对路径、恢复范围和六个程序的输出位置。NAD 单元测试失败不阻塞恢复 |
| 3 | PIMD 状态、模型、随机数、HDF5 和重启 | 核对字段、形状和单位，比较连续运行与分段恢复的状态、随机流和输出 |
| 4 | 经典 MD、基础力场、恒温器 | 固定构型的能量与力、单步积分、守恒量或目标系综 |
| 5 | NVT 与 NPT PIMD、坐标变换和弹簧项 | 解析模型、适用时的单珠极限、与源项目的同条件对照 |
| 6 | MT-PIMD、Gibbs、NCMC、CFCMC 等 | 逐方法校验采样分布、接受率定义、状态恢复与估计量 |

阶段编号沿用原计划。第一、二阶段分别验收。第三至六阶段按 PIMD 自身的依赖依次推进，实施前按[独立验证要求](../scientific-computing.md#independent-checks)确定模型、参考值和容差。

## 二、目录迁移与构建调整

[架构文档](psiqmd-pimd-architecture-approved.markdown)列出迁移后的目录树。下表对照新旧路径。程序入口随所属模块移动，可执行文件仍直接生成在构建目录根部。

| 迁移对象 | 目标位置 | 处理方式 |
| --- | --- | --- |
| 原有 `src/core/`、`src/kernels/`、`src/models/`、`src/solvers/` | `src/nad/` 下的同名目录 | 整体移动，保留头文件层次、文件名和命名空间 |
| 原有 `src/cpprun/` | `src/nad/cpprun/` | 六个程序的入口、命令行定义和辅助文件一起移动 |
| PIMD | `src/pimd/solver/`、`src/pimd/model/`、`src/pimd/core/`、`src/pimd/cpprun/` | [程序入口](../../../src/pimd/cpprun/psipimd.cpp)调用 `core/` 中的启动与并行代码 |
| 原有 NAD 测试 | `tests/nad/` | 测试代码、样例输入、恢复用例和辅助文件一并归入，保留内部相对路径 |
| PIMD 测试 | `tests/pimd/` | 分片、MPI、程序启动及后续科学验证均由本模块管理 |
| PIMD 脚本 | `scripts/pimd/` | 目前仅含占位文件，`scripts/` 中的其他脚本保留原路径 |

以后新增模块时，`src/<模块名>/cpprun/` 存放该模块的 `main()`，`tests/<模块名>/` 存放它的测试。`tests/` 下只设与源码模块对应的子目录。保留[顶层测试注册文件](../../../tests/CMakeLists.txt)及仓库的 `documentation` 检查。各模块的完整运行测试也归本模块管理。

### CMake 构建边界

[顶层 CMake](../../../CMakeLists.txt)配置版本和依赖，分别进入两个模块。[NAD 构建文件](../../../src/nad/CMakeLists.txt)从 `core/src/vars_list.cpp` 生成变量声明，收集四个子目录的源码，配置线性代数编译选项和六个程序入口。[Python 包装层](../../../wrappers/python/CMakeLists.txt)的包含路径也已更新。

[PIMD 构建文件](../../../src/pimd/CMakeLists.txt)通过 [MPIMod](../../../cmake/FindMPIMod.cmake)取得 MPI，单独编译分组和启动逻辑。两个模块的可执行文件都放在顶层构建目录，安装到前缀下的 `bin/`。单独安装 PIMD 使用 `--component pimd`。测试由[顶层注册文件](../../../tests/CMakeLists.txt)分发，实际路径见[项目地图](../../../PSiQMD.md)。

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

源项目为 `opendf_dev/opendf`，第一阶段的对照版本为 `582c2bf`。其 `main.cc` 解析选项、启动 MPI、设置日志后构造 `TaskManager`。`Task.h` 读取输入并创建模型和求解器。对采用轨迹分组的求解器，`solvers/solver.cpp` 中的 `Solver::run()` 会创建 `PIMDExecutionContext`、协调准备状态，并让组根打开文件。

第一阶段只迁入启动与并行所需的行为。下表将 opendf 的 `solvers/solvers_statistics/common/pimd/` 简写为 `common/pimd/`。从 `582c2bf` 到本次复核的 `4844e5b`，表内源文件和 `solvers/solver.cpp` 均未改动。后续科学计算代码仍需按各自版本核对。

| opendf 源文件 | PSiQMD 实现 | 已迁入的行为 | 尚未迁入 |
| --- | --- | --- | --- |
| `main.cc`、`Task.h` | [psipimd.cpp](../../../src/pimd/cpprun/psipimd.cpp) | 组织启动、异常退出和资源释放 | `TaskManager`、模型与求解器工厂 |
| `utils/commonflags.cpp`、`utils/param_wrapper.h` | [parameters.cpp](../../../src/pimd/core/parameters.cpp) | `parse_options` 解析命令行，`read_input` 读取 JSON 并校验布局 | 科学参数解析和单位系统 |
| `main.cc` 中的日志设置 | [startup.cpp](../../../src/pimd/core/startup.cpp) | `initialize` 协调各进程，由 WORLD 根进程写快照并核验日志 | 各进程单独写日志 |
| `utils/mpi_utils.cpp`、`solvers/pimd_execution_context.cpp` | [parallel.cpp](../../../src/pimd/core/parallel.cpp) | `MpiSession` 管理 MPI 生命周期，`TrajectoryGroups` 创建和释放两个派生通信域 | 基础随机种子、文件布局和并行 HDF5 检查 |
| `common/pimd/bead_parallel_data.h` | [BeadPartition](../../../src/pimd/core/parallel.cpp) | 标量与向量的计数、偏移和本地区间 | 坐标、力、梯度和维里等计算数组 |
| `common/pimd/pimd_collective.h` | [parallel.h](../../../src/pimd/core/parallel.h) | `on_each_rank`、`on_root` 和 `all_succeeded` 协调指定通信域内的操作结果 | HighFive 异常处理和数值回退策略 |
| `common/pimd/pimd_run_control.cpp` | [TrajectoryGroups::trajectory](../../../src/pimd/core/parallel.cpp) | 按批次、组号计算轨迹编号或标记空闲，批次循环由 [MPI 测试](../../../tests/pimd/parallel.cpp)执行 | 实际轨迹循环、积分和检查点提交 |

三处行为差异会直接影响用户或测试。

1. **默认并行模式。** 源项目在 `utils/commonflags.cpp` 把 `para_flag` 注册为 `no_para`。新入口区分用户省略该选项和显式指定 `no_para`。前者根据进程数选择模式，后者在多进程下报错。
2. **多组与文件访问。** 源项目对多组运行检查并行 HDF5 支持。第一阶段没有共享科学文件，四种布局都只依赖 MPI。到第三阶段引入文件访问时，再按实际读写方式检查依赖和并行能力。
3. **失败退出。** 源入口在部分多进程失败路径调用 `MPI_Abort`。新入口对仍可协调的启动错误先同步状态，再按所有权释放资源。进程崩溃、通信失效等情形超出这一保证。

### 第三阶段的待办事项

| 待确定的接口 | opendf 对照位置 | 验收时要回答的问题 |
| --- | --- | --- |
| 模型输入与状态 | `Task.h`、`common/pimd/pimd_state.h` | 哪些字段决定模型、单位和数组形状？哪些状态由整条轨迹持有，哪些按珠子分片？现有 `count_input` 会改写部分数字，仅供布局计数使用。科学参数须从原始输入解析。 |
| 随机流与续算 | `solvers/solver.cpp`、`utils/random_utils.cpp` | 如何区分重新抽样和沿用检查点中的随机流？要求逐步重放时，如何核对恢复后的随机数、计数器和轨迹状态？ |
| 科学输出与检查点 | `solvers/pimd_execution_context.cpp`、`common/pimd/pimd_output.cpp`、`common/pimd/pimd_checkpoint.cpp` | 哪些进程参与文件操作？如何识别不完整的检查点？对同一初态比较连续运行与分段续算，检查衔接处是否缺帧或重复写帧。 |

这些问题按[重启与并行验证要求](../scientific-computing.md#restart-and-parallel-execution)逐项验收。当前的 `input.json` 只保存输入，无法恢复轨迹。

## 五、第一阶段的启动流程

| 顺序 | 参与者 | 操作及进入下一步的条件 |
| --- | --- | --- |
| 1 | 各进程 | 解析命令行。帮助和版本查询直接返回，不要求输入文件或输出目录 |
| 2 | 各进程 | 检查 MPI 状态，按需初始化，取得世界通信域 `MPI_COMM_WORLD`（下称 WORLD）的进程号与大小 |
| 3 | WORLD 根进程 | 读取 JSON，根据实际进程数解析模式并校验配置。先广播成功或失败状态，成功后再广播各进程所需的有效配置 |
| 4 | WORLD 全体 | 按相同顺序划分组内通信域和组根通信域，缓存成员身份，计算批次与本地珠子范围 |
| 5 | WORLD 全体 | 归约各进程的准备状态。若任一进程失败，全体走失败分支。详细模式还需收集各进程的实际布局 |
| 6 | WORLD 根进程 | 创建或按授权复用输出目录，写入并关闭 `input.json`，同步文件操作结果 |
| 7 | WORLD 根进程 | 初始化日志，输出配置、布局及可选计时。协调日志初始化结果，成功后才报告启动完成 |
| 8 | 各通信域成员 | 结束日志使用，先释放组根通信域，再释放组内通信域，最后由 MPI 初始化者结束会话 |

启动过程中只读一次输入文件。根进程保留原始字节，只向 WORLD 广播四个整数，依次为轨迹数、珠子数、每条轨迹的进程数和详细日志开关。启动时只计算批次数和本地区间。[运行时设计](../../modules/pimd/doc_design/runtime.md)说明了字段范围、资源归属和失败后可能留下的文件。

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

第二行最后一个进程的区间是 `[3, 3)`。它在活动组中以零计数参加组内集合通信。尾批空闲则意味着整个组在该批没有轨迹，两种情况需要分别测试。第一阶段的向量长度来自通信测试数据，分片器本身不规定坐标、动量或力的具体形状。

### 资源所有权与失败处理

PIMD 在 `core/` 中采用 RAII 管理 MPI 的生命周期。MPI 尚未初始化时由会话初始化并负责最终释放。若外层已经初始化，当前会话借用 MPI，返回后外层仍能通信。若 MPI 已结束，应拒绝再次启动。管理通信域时应区分借用的 WORLD 与自身持有的派生通信域。只有持有者释放有效的派生句柄，非成员不得在空句柄上发起集合操作。

各进程在可能抛出异常的本地准备步骤结束后，先协调状态，再进入下一项集合操作。不能让一个进程提前返回，其他进程继续等待它参加广播或归约。同步点按数据依赖安排，避免用额外的全局屏障掩盖调用次序错误。

| 故障位置 | 协调方式 | 预期可观察结果 |
| --- | --- | --- |
| 根进程读入或校验失败 | WORLD 广播失败，跳过配置数据广播和通信域划分 | 指明文件或字段及约束，不创建本次输出 |
| 某进程分片准备失败 | 在 WORLD 归约本地状态，所有组停止后续准备 | 报告失败阶段和进程号，不进入输出步骤 |
| 某组根的组内操作失败 | 先向本组同步结果，再在约定的 WORLD 同步点汇合 | 其他组和空闲组都收到失败状态，无进程滞留 |
| 目录、快照或日志初始化失败 | 根进程向 WORLD 同步失败 | 指明路径，统一非零退出，不报告初始化完成。已经创建的目录或部分文件不能视为成功凭据 |

验收时应分别检查退出码、诊断和目录状态。不得为通过测试而自动切换并行模式、减少进程数、忽略写入失败或把超时当作正常失败。

## 七、已实现的启动接口

### 命令行与输入

| 选项 | 默认值 | 行为 |
| --- | --- | --- |
| `-p` | `param.json` | 指定 JSON 文件，相对路径从运行目录解析 |
| `-d` | `default` | 指定输出目录，接受相对路径和绝对路径 |
| `-w` | `false` | 允许复用已有目录，允许更新本次输入快照。未指定时遇到已有目录应报错 |
| `-verbose` | `false` | 追加每个进程的 WORLD 编号、所属组、组内编号、是否为组根及珠子区间 |
| `-timing` | `false` | 报告初始化耗时，注明时间单位 |
| `-para_flag` | 根据 $W$ 选择 | 显式给定时按第六节校验，未知模式报错 |
| `--version`、`--help` | 按需查询 | 分别显示仓库版本和帮助 |

JSON 顶层必须是对象。`{}` 是合法的最小输入，空文件、语法错误和非对象输入应报错。若给出 `solver_parm`，其值应当是对象。第一阶段只从中解析下表所列字段，数值均须在 MPI 的 `int` 范围内。

| 字段 | 省略时的行为 | 校验条件 |
| --- | --- | --- |
| `ntraj` | 取 1 | 正整数，至少等于轨迹组数 |
| `nbead` | 取 1 | 正整数，允许少于组内进程数 |
| `ranks_per_trajectory` | 非混合模式由布局决定，混合模式缺失时报错 | 仅限 `hybrid_para`，应为正整数且整除 $W$ |

`input.json` 逐字节保留原文件，包括未知字段和嵌套内容。即使给出 `model` 和 `solver`，程序也不会校验模型或启动求解器。有效默认值和并行布局见启动日志。当前不支持 `-s`、`-r` 和 `-read_seed`。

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

### 验证程序位置和依赖

使用当前 glog 子模块时，在具备 CMake 3.22 或更高版本、C++17 编译器、Python 3 和配套 MPI 的环境中，从仓库根目录分别执行以下两组命令。使用新的构建目录，先单独构建 `psipimd`，再构建全部目标，避免已有 NAD 产物掩盖依赖问题。

```bash
# GCC
cmake -S . -B build -DBUILD_TESTS=ON -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++
cmake --build build --target psipimd --verbose -j4
./build/psipimd --version
cmake --build build -j4
cmake --install build --prefix "$PWD/build/stage"
./build/stage/bin/psipimd --version
(cd build && ctest --output-on-failure)
```

```bash
# Intel oneAPI，在已加载编译器和 MPI 环境的终端执行
cmake -S . -B build-intel -DBUILD_TESTS=ON -DCMAKE_C_COMPILER=icx -DCMAKE_CXX_COMPILER=icpx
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

- **分片测试**用第六节的手算表直接检查计数、偏移和本地区间。检查首端、末端、无重叠、无遗漏及空区间。用多个分量长度检验从标量表到向量表的换算，并覆盖非法维度和索引。
- **并行测试**用真实 MPI 进程核对 WORLD、组内和组根通信域的成员与顺序。按批收集活动组根报告的轨迹编号，排序后应恰为从 0 到 `ntraj - 1` 的全部整数。核对非 WORLD 根的组根能独立完成本组操作。
- **数据往返**可将轨迹编号、珠子编号和分量编号编码为可精确表示的小整数。每组根分别构造不同的数据，执行 `MPI_Scatterv`。每个进程根据预期全局珠子编号逐元素检查本地内容，再执行 `MPI_Gatherv` 并与原数组逐元素比较。仅检查往返结果可能漏掉分发和收集共用同一张错误偏移表的问题。
- **失败与生命周期**分别让单个工作进程和非 WORLD 根的组根抛出异常，覆盖存在空闲组的末批。为测试设置超时，并核对各进程观察到的失败状态。另测自行初始化、借用外层已初始化的 MPI 和结束后拒绝重入。借用会话销毁后，外层应仍能在 WORLD 上通信。
- **启动测试**通过实际可执行文件核对第七节的选项、快照、日志和退出行为。用相对路径和绝对路径各运行一次。已有目录未给 `-w` 时应保留原文件，给出 `-w` 后应能复用。用普通文件占用输出路径或用目录占用 `input.json`，稳定触发根进程写入失败。
- **输入反例**包括文件缺失、错误 JSON、数组顶层、错误的 `solver_parm` 类型，以及用零、负数、布尔值、小数或字符串充当计数。另测未知模式、多进程显式 `no_para`、非混合模式误给组大小、混合模式缺少组大小或不能整除、轨迹数少于组数。每例均要求明确诊断和非零退出。
- **PIMD 独立审查**沿正常和异常路径核对每次集合操作的参与者与顺序、句柄所有权、日志和快照的唯一写入者，以及释放顺序。发现差异时，记录位置、影响、复现输入与复测结果。

## 九、进度与验收记录

每次更新记录日期、对应版本、环境、命令、预期与实测差异，以及尚未覆盖的条件。按[文档维护规则](../../README.md#documentation-maintenance)将完整审查记录留在所属模块，本文保留结论并链接已发布的设计页和测试入口。

| 事项 | 当前状态 | 核对依据或待补充的证据 |
| --- | --- | --- |
| 架构与迁移范围 | 2026-12-12 已修订 | [目标目录与依赖边界](psiqmd-pimd-architecture-approved.markdown)，原批准稿保存在 `fc96932` |
| 分支历史与 opendf 源码对照 | 已核对 | NAD 的 `6dd5a32` 与 `4ed0fb9` 差异，opendf 的 `582c2bf` 调用路径 |
| NAD 整体搬移与 MPI 恢复 | 已完成 | 先核对 1390 个路径的纯搬移，再反向应用 `4ed0fb9` 的变更。15 个源码文件与 `6dd5a32` 的差别仅为两处后续 GPL 声明。移除了轨迹对照脚本和注册，保留文档测试 |
| PIMD 独立程序、构建和安装 | 已通过 | 两套工具链均可独立构建、按组件安装并用 `{}` 启动。编译、头文件依赖及链接命令均未引入 NAD 实现 |
| PIMD 分片与 MPI 调度 | 已通过 | [手算分片](../../../tests/pimd/partition.cpp)与[六组真实 MPI 布局](../../../tests/pimd/parallel.cpp)覆盖进程归属、轨迹覆盖、标量与向量往返、空区间、尾批和会话所有权 |
| PIMD 启动、输出与失败路径 | 已通过 | [串行与 MPI 启动用例](../../../tests/pimd/startup.py)核对快照、日志、拒绝输入、目录保护和写入错误 |
| 测试与脚本归属 | 已完成 | `tests/nad/`、`tests/pimd/` 分属两模块，`scripts/` 只新增 `pimd/` |
| PIMD 第一阶段验收 | 已通过 | 独立审查确认通信顺序与所有权。已禁用额外日志链接并在尾写核验后向终端报告完成。见[启动指南](../../modules/pimd/doc_guide/startup.md)和[运行时设计](../../modules/pimd/doc_design/runtime.md) |
| 阶段 3 至 6 | 仅规划 | 后续按各方法的科学验证要求单独记录 |

### 2026-12-12 首次验收环境与结果

基于 `ba96e89` 的工作树，使用 Linux、CMake 3.22.1、Python 3.11 和 Release 构建。GCC 11.4 配 Open MPI 4.1.2，icx/icpx 2026.2.1 配 Intel MPI 2021.19.2。GCC 配置在第八节命令上显式指定 `-DMPI_C_COMPILER=/usr/bin/mpicc.openmpi -DMPI_CXX_COMPILER=/usr/bin/mpic++.openmpi -DMPIEXEC_EXECUTABLE=/usr/bin/mpiexec.openmpi`。两套环境均核对了构建目录和安装目录中七个程序的 `--version`。另在新目录关闭 NAD 程序和共享库，单独执行[构建与安装步骤](../../modules/pimd/doc_guide/startup.md#build-and-install)。

- 在两个构建目录内分别执行 `ctest -R '^pimd_' --output-on-failure`，均通过 9 项。文档检查另行执行 `python3 docs/check_docs.py`。
- NAD 各有 37 项单测通过、27 项失败，与[既有审查记录](../../modules/nad/doc_develop/notes/dynamics_architecture_review_zh.md)的统计一致。其中 `DataSet Information Retrieval` 和 `Einsum handles edge cases correctly` 发生段错误。[串行 FMO 续算对照](../../modules/nad/doc_develop/runbooks/validation.md#fmo-restart)均通过，原始输出 3 行，续算输出 5 行。
- 恢复后的 NAD 在 Intel MPI 两进程同时建目录时出现一次 `create_directory failed`，另一进程等待至 30 秒超时。改用[预建空目录和 `-w`](../../modules/nad/doc_develop/runbooks/validation.md#kernel-and-mpi-checks)后，两套环境的 `psinad_mpi` 与 `psisamp_mpi` 都通过启动检查。恢复范围保留这一限制，不据此保证跨进程数的随机流与归约结果一致。

尚未验证跨节点运行、进程崩溃或通信中断。PIMD 未进行任何物理量或重启验证。

### 2026-12-12 在 `1c5b5ac` 上复核

在独立检出目录用 GCC 11.4、Open MPI 4.1.2、CMake 3.22.1、Python 3.11.7 和 Release 配置复核。沿用首次验收的 MPI 路径，先构建 `psipimd` 和两个 PIMD 测试目标并按组件安装，再全量构建和安装。安装目录中七个程序的 `--version` 均指向 `1c5b5ac`。

- `ctest --test-dir build -R '^pimd_' --output-on-failure --no-tests=error` 通过全部 9 项。第七节示例分别得到 1、1、3 批，混合模式的输入与快照逐字节相同。
- [NAD 两进程启动检查](../../modules/nad/doc_develop/runbooks/validation.md#kernel-and-mpi-checks)和[串行 FMO 续算](../../modules/nad/doc_develop/runbooks/validation.md#fmo-restart)通过。续算保留原有 3 行，完整的 5 行与连续运行一致。两个反例分别因时间网格不兼容和缺少记录键而退出。
- `ctest --test-dir build -E '^(pimd_|documentation$)' --output-on-failure --no-tests=error` 运行 64 项 NAD 单测，37 项通过、27 项失败。失败数和两项段错误与首次验收一致。本次未重跑 Intel 工具链。
