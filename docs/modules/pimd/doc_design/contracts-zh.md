# PIMD 接口与验证范围

[设计原则](architecture-zh.md)说明模块间的职责。下表按功能列出代码和可复查的验证依据。

| 功能 | 已实现的边界 | 可执行的检查 |
| --- | --- | --- |
| 数据布局 | [数组和视图](../../../../src/pimd/core/types/array.h)、[体系与初始构型](../../../../src/pimd/core/state/System.h) | [data.cpp](../../../../tests/pimd/core/data.cpp) 检查连续布局、借用、切片、乘法溢出、质量与拓扑 |
| 状态 | [相空间](../../../../src/pimd/core/state/PhaseSpace.h)和[力计算结果](../../../../src/pimd/core/state/PhaseSpace.h)分开持有 | [data.cpp](../../../../tests/pimd/core/data.cpp) 检查原始梯度、失效顺序与成组提交 |
| 势能 | [单构型和批量势能](../../../../src/pimd/core/evaluation/AbstractModel.h)和[本地求值](../../../../src/pimd/core/evaluation/Evaluation.cpp) | [evaluation.cpp](../../../../tests/pimd/core/evaluation.cpp) 检查两种模型的可选输出、能力、别名与非有限值 |
| 更新与调度 | [定胞](../../../../src/pimd/solver/md/MdNvtIntegrator.h)和[变胞](../../../../src/pimd/solver/md/MdNptIntegrator.h)更新、[时间表](../../../../src/pimd/core/control/Schedule.h)与[控制流程](../../../../src/pimd/core/control/AbstractSolver.cpp) | [control.cpp](../../../../tests/pimd/core/control.cpp) 对照两种更新函数的事件序列与失败后的状态 |
| 输入与组装 | [原始输入解析](../../../../src/pimd/core/io/input.cpp)与[组件选择](../../../../src/pimd/solver/SolverFactory.h) | [control.cpp](../../../../tests/pimd/core/control.cpp) 从 JSON 到绑定，验证单位、种子、组合和拒绝路径 |
| 外部势 | [MBX](model/mbx.md) 和 [PACE](model/pace.md)、[Python 和 PyOpenMM](model/python.md)、[单态 QM](model/qm.md) | [命令行测试](../../../../tests/pimd/runtime/external.py)检查批量、轨迹文件、MPI 分片和重启 |
| 并行求值 | [轨迹组求值服务](../../../../src/pimd/cpprun/Trajectories.cpp) | [六组并行用例](../../../../tests/pimd/parallel/parallel.cpp)调用[求值与错误注入测试](../../../../tests/pimd/parallel/group_evaluation.cpp) |
| 分段执行 | [随机流](../../../../src/pimd/core/math/random.h)、[输出进度](../../../../src/pimd/core/state/Trajectory.h)与[恢复接口](../../../../src/pimd/solver/md/io/MdIO.h) | [restart.cpp](../../../../tests/pimd/core/restart.cpp) 比较连续与分段运行的随机流，检查采样、保存和失败边界 |
| 模块注册 | [模型](../../../../src/pimd/model/ModelFactory.cpp)和[求解器](../../../../src/pimd/solver/SolverFactory.cpp)按名称绑定 | [registry.cpp](../../../../tests/pimd/runtime/registry.cpp) 验证模型和求解器的工厂路径 |
| 闭合路径 PIMD | [求解器和文件约定](solvers/pathintegral.md) | [端到端验证](../../../../tests/pimd/pathintegral/dynamics.py)覆盖重启、并行、输出与失败边界 |
| 经典 MD | [小分子势能](model/smallmol.md)与[定盒积分器](solvers/md.md) | [状态测试](../../../../tests/pimd/md/md_state.cpp)检查参数、初始压力和数据布局。[NVE](../../../../tests/pimd/md/md_nve.cpp) 和 [NVT](../../../../tests/pimd/md/md_nvt.cpp) 检查能量误差和采样分布 |
| 内置势 | [对势、柔性水和解析势](model/builtins.md)按模型声明导数与晶胞能力。硬截断的平均压力修正与仿射导数分别保存 | [独立数值对照](../../../../tests/pimd/fluids/reference.py)与[轨迹回归](../../../../tests/pimd/fluids/dynamics.py) |
| 周期力场 | [GeneralFF](model/generalff.md) 在正交和三斜晶胞下提供势能、梯度和仿射维里 | [单点检查](../../../../tests/pimd/generalff/periodic.cpp) 覆盖能量、导数与变胞求值。[轨迹检查](../../../../tests/pimd/generalff/periodic.py) 覆盖固定晶胞 NVE、NVT 和跨布局重启 |
| 经典 NPT | [九种分裂](solvers/npt.md)共用各向同性、对角和上三角晶胞的压浴操作 | [逐子步对照](../../../../tests/pimd/md/npt_reference.cpp)、[分布检验](../../../../tests/pimd/md/npt_ensemble.cpp)和[检查点恢复](../../../../tests/pimd/md/npt_restart.cpp)分别验证传播顺序、系综和重启 |
| 文件恢复 | [版本 3 和 4 的轨迹与检查点](md-files.md) | [md.py](../../../../tests/pimd/md/md.py) 检查字段选择、初态导入和跨布局恢复随机流。[hdf5.cpp](../../../../tests/pimd/md/hdf5.cpp) 检查不完整文件和写入失败 |

[构建与检查命令](runtime.md#failure-handling-and-checks)覆盖这些接口。控制流和分段执行用独立的测试替身验证。[运行指南](../doc_guide/md.md)给出可执行程序支持的计算组合。

## 输入与组装

布局探测和完整计算共用[输入工具](../../../../src/pimd/core/io/input.h)进行 JSON 解析和布局校验。每次调用只解析一次原始字节。两条路径都拒绝同一对象中的重复键、超出解析器数值范围的数字、新旧布局字段混用和非法计数。各类输入的处理结果见[运行契约](runtime.md#input-and-output)。

仅检查布局时调用 `parse_layout`，允许旧的 `solver_parm` 和仅含布局字段的新输入。缺省的轨迹数和珠子数均取 1。准备完整计算时，[Simulation](../../../../src/pimd/cpprun/Simulation.cpp) 核对布局计数，再调用[求解器工厂](../../../../src/pimd/solver/SolverFactory.cpp)。MD 文件定义固定为单珠，读取时核对珠子数。每条轨迹的进程数可以改变。

[MD 输入](../../../../src/pimd/solver/md/io/MdInput.h)与[路径积分输入](../../../../src/pimd/solver/pathintegral/io/PimdInput.h)只接受结构化输入，拒绝未知字段、缺失的必填项、类型错误和不支持的方法组合。各分区的约定如下。

| 字段 | 约定 |
| --- | --- |
| `system` | 使用 `reader` 时默认沿用模型质量，可用 `isotopes` 数组或 `isotope_file` 文本文件按真实原子顺序指定[同位素标签](units.md#mass-selection)。显式体系的 `dimension` 为正整数，质量来源在 `physical_mass`、`isotopes`、`isotope_file` 中三选一。`physical_mass` 按分量给出正的有限质量。可给出每个原子的 `atom_types` 和从零编号的 `bonds` 索引对 |
| `model` | 可执行程序读取一个模型。`type=smallmol` 配合 `species` 选择分子。`type=generalff` 配合 `system.reader=generalff` 读取拓扑、质量和参考构型。[内置势](../doc_guide/builtins.md)和[外部势](../doc_guide/external.md)用与 `model.type` 同名的 `system.reader` 选择默认体系。 |
| `initialization` | PIMD 可给出全路径坐标，也可复制单构型。经典 MD 使用单个实空间构型的 `position`，可附 `momentum` 和 `cell`，均为按行展开的数组。仅导入位置时可单独初始化动量。内置模型支持参考构型、零动量和热抽样。新建定盒轨迹时，`cell` 须与参考晶胞一致。NPT 可另给满足几何约束的初始晶胞，坐标按原值使用 |
| `solver` | 闭合路径使用 [`method=pimd`](../doc_guide/pimd.md)。经典 MD 只接受 `method=md`、`nbead=1`、`representation=cartesian` 和 `action=classical`。经典定盒计算须指定 `integrator`。所有计算均要求正的 `dt`。NPT 可省略 `integrator`，默认采用 `OACDB`。数值时间步按原子单位解释，字符串接受 `au`、`fs`、`ps` 或 `ns`。按 [CODATA 2022](units.md#codata-2022) 换算，1 fs 约为 41.34137333517015 个原子时间单位 |
| `thermostat` | Langevin 的 `gamma` 接受逆原子时间、`fs^-1` 或 `ps^-1`。热浴与初始化的 `temperature` 可用 K 或[热能单位](../doc_guide/md.md#units-and-isotopes) |
| `barostat` | [NPT 输入](../doc_guide/md.md#run-at-constant-pressure)指定外压、标量活塞质量和活塞热浴。`type` 可选 `isotropic` 或 `flexible`。柔性晶胞可选 `Diag` 或 `Upper`，仅 `Upper` 可指定 `MTK` 或 `QR` 测度。两种热浴共用目标温度，各自的 `interval` 默认为 1 |
| `control` | 两种方法均要求 `type=time_evolution`，`block_length` 省略或为零。给出正的 `ntraj` 与终止步 `nstep`。后者须为下一步留出整数范围 |
| `estimators`、`output` | `control.initial_sample` 默认为假，`control.check_interval`、`control.sample_interval`、`output.checkpoint_interval` 默认为零，关闭周期操作，末态仍保存。PIMD 默认输出四项能量。经典定盒采样时需列出估计量名称。经典 NPT 默认记录三项能量，并在所有采样点记录晶胞、压力及其求值阶段。经典 MD 的 `output.frame_fields` 缺省或为空时关闭轨迹帧。选定字段后 `output.frame_interval` 默认等于采样间隔，可指定为采样间隔的正整数倍 |
| `random`、`parallel` | `random.seed` 为无符号 64 位整数。经典 MD 可省略种子。混合并行用 `parallel.ranks_per_trajectory`，启动时结合实际进程数检查 |
| `restart` | `file` 提供位置和动量等初态。仅 `restore_rng` 可选，默认为假。详见[经典 MD 文件约定](md-files.md#recovery)和[路径积分导入](solvers/pathintegral.md#files-and-import) |

各模型和求解器在构造时检查专用参数，求值器检查每个模型的导数能力。输入不能重排子步。经典 MD 只支持单珠笛卡尔时间演化。BAOAB 和 OBABO 每步都要施加 Langevin 热浴，velocity Verlet 不能设置热浴。NPT 要求三维周期体系、每个原子一个标量物理质量、完整仿射维里，以及分别作用于粒子和活塞的 Langevin 热浴。

[路径积分输入解析器](../../../../src/pimd/solver/pathintegral/io/PimdInput.cpp)支持 `primitive`、`staging` 或 `normal_mode` 表示。[控制流程测试](../../../../tests/pimd/core/control.cpp)另用测试替身检查 `md_mc`，两种生产求解器都拒绝交换调度。

组根在新轨迹使用参考坐标时调用模型的 `initial_positions`。它可以返回一个构型或全路径。[Python 回调](model/python.md#python-callbacks)按全局轨迹编号逐珠提供初始坐标。显式坐标和文件导入均跳过这一步。动量和随机流仍由求解器管理。

## 数据与力计算

以下用 $B$ 表示珠子数，$D$ 表示单构型的笛卡尔自由度数，$d$ 表示空间维数。当前固定体系满足 $D=dN_{\mathrm{atom}}$。数组以 `double` 连续存储，末轴连续。晶胞矩阵按行存放，列向量为晶格矢量。坐标和晶胞用 bohr，动量用原子单位。

`Array` 由 `std::vector<Real>` 持有存储。`View` 和 `ConstView` 分别是可写和只读的 [`tcb::span`](../../../../src/pimd/core/types/tcb/span.hpp)。PIMD 直接使用[上游版本 836dc6a](https://github.com/tcbrindle/span/blob/836dc6a0efd9849cb194e88e4aa2387436bb079b/include/tcb/span.hpp)，在模块内保留[许可文本](../../../../src/pimd/core/types/tcb/LICENSE_1_0.txt)。

调用者须保证存储有效且寿命覆盖所有借用。`ConstView` 可以从临时数组构造，不能把这样的视图保留到完整表达式结束后。数组调整大小、状态交换或恢复后，调用者重新取得视图。

形状由调用接口规定。构造时检查元素总数和乘法溢出，求值入口拒绝长度不符和非空区间的空指针。第 `i` 个珠子的坐标用 `position.subspan(i * D, D)` 借用。下标和切片范围由调用者保证，越界不保证抛出异常。默认调试构建下违反 span 的边界条件可能终止程序，发布构建下不得依赖这些检查。

`ParticleState` 只含长度为 $D$ 的坐标与动量。[`PathIntegralState`](../../../../src/pimd/solver/pathintegral/PimdSolverState.h) 的 `q`、`p` 形状为 `[B,D]`，表示由具体方法固定。经典 MD 的 [MdTrajectory](../../../../src/pimd/solver/md/MdSolverState.h) 将 `RunState` 与 `MdState` 组合，后者持有坐标、动量、实际晶胞、势能和正梯度。NPT 还保存[活塞与压力状态](../../../../src/pimd/solver/barostat/Barostat.h)。每次变胞后立即检查晶胞几何，无需重新求力。路径积分的 `PimdWorkspace` 随轨迹分配，保存弹簧梯度、Cayley 变换临时数组、质心与探针结果。作用量与测量分阶段复用探针数组，分别使用独立的求值请求和邻居表缓存。

[求值请求](../../../../src/pimd/core/evaluation/Evaluation.h)对全部珠子指定同一组输出和同一可选晶胞。模型的 `batch_size()` 返回零时逐珠求值，返回正值时按此上限切分本进程的连续珠子。每一批调用一次 `evaluate_batch`，末批即使只有一个珠子也走同一接口。批内输出保留原珠序。能量必须写入，空的可选视图表示未请求。输出须覆盖写入，彼此及与输入之间均不得重叠。失败时整次结果作废。

| 输出 | 汇总形状 | 定义与单位 |
| --- | --- | --- |
| `energy` | `[B]` | 未加权物理势能 $U$，hartree |
| `gradient` | `[B,D]` | 正梯度 $\mathbf{g}=\nabla_{\mathbf{R}}U$，hartree/bohr。机械力为 $-\mathbf{g}$ |
| `hessian` | `[B,D,D]` | 笛卡尔二阶导数，hartree/bohr²。仅显式请求时分配。经典 MD 不请求此项，[小分子模型](model/smallmol.md)自行复用 Fortran 所需的工作区 |
| `virial` | `[B,d,d]` | 仿射应变导数，hartree。是否支持由模型单独声明 |
| `cell_derivative` | `[B,d,d]` | 固定笛卡尔位置时对晶胞的显式导数，hartree/bohr。要求给出晶胞 |

`Evaluation` 借用本进程独立构造的模型。构造时检查能力和固定布局。带数组参数的单次求值检查长度、存储、重叠和输入输出的有限性，保留已有绑定。固定数组由 `bind` 检查长度、存储和重叠，`evaluate()` 原位覆盖结果。释放或更换数组前调用 `unbind()`。多珠子请求先检查整条路径的输入，非法输入不会触发部分求值。多进程组在收集前检查每个分片的结果。求值失败时整次结果作废。

绑定的单珠子 MD 按[时间表](solvers/md.md#validation-and-storage)统一检查动力学状态。模型自身的几何限制和变胞后的即时检查仍有效。定期检查、采样和保存重合时，同一状态只检查一次。交换改变状态后，保存前重新检查。

[路径求力](../../../../src/pimd/solver/pathintegral/Action.cpp)先还原实空间坐标，分别存储物理梯度、含作用量修正的采样梯度及投影后的传播梯度。探针使用独立缓冲区。只有显式求力会刷新中心值。控制流程测试中的 [`ForceFrame`](../../../../tests/pimd/core/FixtureState.h) 另行检查分阶段失效与提交。

## 一条轨迹的提交顺序

[AbstractSolver::run_trajectory](../../../../src/pimd/core/control/AbstractSolver.cpp) 先初始化并按需采样第 0 步。每一步依次推进、按需检查、推进步号、按需采样、在完整块末尾交换，然后提交。周期检查点与最终检查点重合时只写一次。控制层从 `RunState.output` 取得下一条采样和可选帧的行号，通过 [`SamplePosition`](../../../../src/pimd/core/control/Schedule.h) 连同步号交给求解器。两组行号都从零开始。写入器更新文件内的有效记录数并刷新成功后，控制层才提交内存中的进度。无法恢复的异常将轨迹标为失败，禁止把失败状态写成有效检查点。

[attempt_trial](../../../../src/pimd/core/control/TrialMove.h) 在独立缓冲区构造候选状态，接受时交换整个状态，拒绝时保留已经消耗的随机数。

## 并行求值和随机流

[Simulation::run_trajectories](../../../../src/pimd/cpprun/Trajectories.cpp) 沿用[现有分组和批次](runtime.md#communicators-and-batches)。准备时核对组内请求是否相同，在 WORLD 上协调准备结果。多进程执行要求后端支持各进程独立求值，包括每组只有一个进程的轨迹并行。

每个活跃组只有组根调用轨迹函数，独占完整状态、随机流和输出进度。单进程组直接调用本地求值器。多进程组每次在 `bead_comm` 内广播请求和可选晶胞，通过 `Scatterv` 分发坐标，各进程计算本地构型。组内归约成功状态后，才用 `Gatherv` 按珠子顺序收集各字段。分到零个珠子的进程参加通信但不调用模型。组根正常返回或抛出异常时都会通知工作进程结束。各组可以发起不同次数的求值。每批结束时包含空闲组在内的全部进程协调状态，失败则不启动下一批。此机制要求进程及 MPI 通信仍正常。

随机流采用 opendf `4844e5b` 的 `trajectory_seeded_engine` 约定，将运行种子的低、高 32 位、全局轨迹编号的低、高 32 位依次交给 `std::seed_seq`，构造 `std::mt19937`。随机引擎由调用者显式传入。测试比较同一轨迹的引擎输出，没有对浮点轨迹的跨平台重放作出保证。

## 自动回退

[控制参数](../doc_guide/startup.md#retry-a-numerical-failure)沿用 OpenQMD 的 `opendf` 修订 `44dc47bd` 中 `pimd_run_control.cpp` 的累计失败上限和随机流规则。PSiQMD 默认关闭自动回退，以保留已有输入遇错退出的行为。内存快照周期和磁盘写出周期可以分别设置。第零步初始化及可选采样成功后建立首个快照。此后在周期快照步和周期写盘步通过检查并提交后保存最新状态，每条轨迹独立计数。

组根恢复传播坐标和动量、晶胞、两套活塞动量、力和压力所在阶段、作用量梯度、偏置状态及下一步步号。恢复时跳过坐标变换、重新求力和压力更新。随机引擎保留失败时的位置。组内所有进程清除模型的求值缓存，组根重新绑定数组视图。写入器将采样和帧的有效计数与末步号一起退回快照位置并刷新，后续输出覆盖失效行。文件中的 `recovery_count` 累计实际回退次数，标准错误记录每次失败和回退的步号。外部程序的内部历史无法从快照恢复。

只有推进、检查和采样期间的[显式数值异常](../../../../src/pimd/core/types/NumericalFailure.h)可重试。组内任一进程遇到致命错误时，整组终止，不收集部分结果。初始化、写盘和回退本身的失败也直接终止。[串行和 MPI 故障注入测试](../../../../tests/pimd/runtime/recovery.cpp)覆盖 NPT 动量溢出、单珠求值和 PPI 探针失败、空分片、有效行数、随机流与累计失败上限。自动回退会改变后续噪声和路径，不能作为时间步收敛的证据。

## 恢复接口

[MD 文件接口](md-files.md#recovery) 读取给定的位置和动量，按本次输入从第 0 步开始模拟。周期体系读取实际晶胞。定盒模拟固定该晶胞，NPT 取晶胞行列式为体积，从版本 4 文件读取已有的活塞动量。版本 3 文件和缺少活塞动量的版本 4 文件都让新活塞从静止开始。每次启动都重新求力，NPT 同时初始化压力和活塞传播快照。热浴周期从零计数。

`restore_rng=true` 只从检查点恢复随机数流。轨迹文件只提供最后一个有效帧，晶胞和活塞动量取同一步的采样值。[重启测试](../../../../tests/pimd/md/npt_restart.cpp) 比较从文件读入与用同一组物理量直接初始化的结果。
