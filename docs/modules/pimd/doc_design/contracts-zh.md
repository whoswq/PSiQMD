# PIMD 接口与验证范围

[设计原则](architecture-zh.md)说明模块间的职责。下表按功能列出代码和可复查的验证依据。

| 功能 | 已实现的边界 | 可执行的检查 |
| --- | --- | --- |
| 数据布局 | [数组和视图](../../../../src/pimd/core/types/array.h)、[体系与初始构型](../../../../src/pimd/core/state/system.h) | [data.cpp](../../../../tests/pimd/data.cpp) 检查连续布局、借用、切片、乘法溢出、质量与拓扑 |
| 状态 | [相空间](../../../../src/pimd/core/state/phase_space.h)和[力计算结果](../../../../src/pimd/core/state/force_frame.h)分开持有 | [data.cpp](../../../../tests/pimd/data.cpp) 检查原始梯度、失效顺序与成组提交 |
| 势能 | [单构型势能](../../../../src/pimd/core/evaluation/potential.h)和[本地求值](../../../../src/pimd/core/evaluation/local.cpp) | [evaluation.cpp](../../../../tests/pimd/evaluation.cpp) 替换两个无继承关系的对象，检查可选输出、能力、别名与非有限值 |
| 更新与调度 | [完整更新函数](../../../../src/pimd/core/control/update.h)、[时间表](../../../../src/pimd/core/control/schedule.h)与[控制流程](../../../../src/pimd/core/control/trajectory.cpp) | [control.cpp](../../../../tests/pimd/control.cpp) 对照两种更新函数的事件序列与失败后的状态 |
| 输入与组装 | [原始输入解析](../../../../src/pimd/core/io/input.cpp)与[组件选择](../../../../src/pimd/core/control/setup.h) | [control.cpp](../../../../tests/pimd/control.cpp) 从 JSON 到绑定，验证单位、种子、组合和拒绝路径 |
| 并行求值 | [轨迹组求值服务](../../../../src/pimd/core/evaluation/group.cpp) | [六组并行用例](../../../../tests/pimd/parallel.cpp)调用[求值与错误注入测试](../../../../tests/pimd/group_evaluation.cpp) |
| 内存恢复 | [随机流](../../../../src/pimd/core/math/random.h)、[输出进度](../../../../src/pimd/core/state/run_state.h)与[恢复接口](../../../../src/pimd/core/io/restart.h) | [restart.cpp](../../../../tests/pimd/restart.cpp) 比较连续与分段运行，验证初态导入和不完整状态的拒绝 |
| 模块注册 | [模型](../../../../src/pimd/model/registry.cpp)和[求解器](../../../../src/pimd/solver/registry.cpp)按名称绑定 | [registry.cpp](../../../../tests/pimd/registry.cpp) 独立注册并运行示例模型和求解器 |
| 经典 MD | [小分子势能](model/smallmol.md)与[两种积分器](solvers/md.md) | [NVE](../../../../tests/pimd/md_nve.cpp) 和 [NVT](../../../../tests/pimd/md_nvt.cpp) 检查能量误差和采样分布 |
| 文件恢复 | [版本 2 的轨迹与检查点](md-files.md) | [md.py](../../../../tests/pimd/md.py) 检查字段选择、初态导入和跨布局续算 |

[构建与检查命令](runtime.md#failure-handling-and-checks)覆盖这些接口。控制流和内存恢复用独立的测试替身验证。[运行指南](../doc_guide/md.md)给出可执行程序支持的计算组合。

## 输入与组装

布局探测和完整计算共用[输入工具](../../../../src/pimd/core/io/input.h)进行 JSON 解析和布局校验。每次调用只解析一次原始字节。两条路径都拒绝同一对象中的重复键、超出解析器数值范围的数字、新旧布局字段混用和非法计数。各类输入的处理结果见[运行契约](runtime.md#input-and-output)。

仅检查布局时调用 `parse_layout`，允许旧的 `solver_parm` 和仅含布局字段的新输入。缺省的轨迹数和珠子数均取 1。准备完整计算时，[注册表](../../../../src/pimd/solver/registry.cpp)核对布局计数，再调用所选方法的工厂。MD 文件定义固定为单珠，读取时核对珠子数。每条轨迹的进程数可以改变。

[MD 输入](../../../../src/pimd/solver/md/input.h)与[环聚合物声明式输入](../../../../src/pimd/solver/ring_polymer/input.h)只接受结构化输入，拒绝未知字段、缺失的必填项、类型错误和不支持的方法组合。各分区的约定如下。

| 字段 | 约定 |
| --- | --- |
| `system` | `dimension` 为正整数，显式体系用 `physical_mass` 按分量给出正的有限质量，或用 `isotopes` 按原子给出标签。内置小分子可用 `reader=smallmol` 并指定 `isotopes`。质量与坐标的[单位和同位素规则](units.md)在初始化时生效。可给出每个原子的 `atom_types` 和从零编号的 `bonds` 索引对 |
| `model` | `type` 为注册名，`parameters` 为可选的有限标量参数表，按原子单位解释。小分子模型改用 `species`，可搭配 `system.reader=smallmol` |
| `initialization` | 单个实空间构型的 `position`，可附 `momentum` 和 `cell`，均为按行展开的数组。完整续算禁止初始化。仅导入位置时可单独初始化动量。小分子也支持参考构型、零动量和热抽样 |
| `solver` | `method=md` 要求 `nbead=1` 和 `representation=cartesian`。对于 `method=pimd`，可声明 `primitive`、`staging` 或 `normal_mode`。还需给出 `action`、`integrator` 和正的 `dt`。数值时间步按原子单位解释，字符串接受 `au`、`fs`、`ps` 或 `ns`。沿用 PSiQMD 输入约定，1 fs 对应 41.34137333518211 原子时间单位 |
| `thermostat` | Langevin 的 `gamma` 接受逆原子时间、`fs^-1` 或 `ps^-1`。热浴与初始化的 `temperature` 可用 K 或[热能单位](../doc_guide/md.md#units-and-isotopes) |
| `control` | 选择 `type=time_evolution` 或 `md_mc`，给出正的 `ntraj` 与终止步 `nstep`。后者须为下一步留出整数范围。`md_mc` 需要正的 `block_length`，普通推进时该值为零 |
| `estimators`、`output` | `control.initial_sample` 默认为假，`control.check_interval`、`control.sample_interval`、`output.checkpoint_interval` 默认为零，表示关闭。采样时需给出有序的估计量名称。经典 MD 的 `output.frame_fields` 缺省或为空时关闭轨迹帧。选定字段后 `output.frame_interval` 默认等于采样间隔，可指定为采样间隔的正整数倍 |
| `random`、`parallel` | `random.seed` 为无符号 64 位整数。混合并行用 `parallel.ranks_per_trajectory`，启动时结合实际进程数检查 |
| `restart` | `mode` 选择 `resume` 或 `import`，`file` 标明来源。仅导入时可选择布尔字段 `momentum` 和 `cell`，默认均为假。解析器不打开文件 |

通用解析器验证结构和布局，模型与求解器各自检查专用参数。组装者应按所选方法、表示和控制流程提供适用的注册表，依次选择模型、完整更新、作用量和每个估计量。`select_component` 汇总导数需求，求值器在创建时核对能力。未找到对应绑定就报错。输入不能重排子步。经典 MD 只支持单珠、无晶胞的时间演化。BAOAB 必须配 Langevin 热浴，velocity Verlet 不能设置热浴。压浴、路径积分传播和固定批量后端尚无实现。

## 数据与力计算

以下用 $B$ 表示珠子数，$D$ 表示单构型的笛卡尔自由度数，$d$ 表示空间维数。当前固定体系满足 $D=dN_{\mathrm{atom}}$。数组以 `double` 连续存储，末轴连续。晶胞矩阵按行存放，列向量为晶格矢量。坐标和晶胞用 bohr，动量用原子单位。

`Array` 由 `std::vector<Real>` 持有存储。`View` 和 `ConstView` 分别是可写和只读的 [`tcb::span`](../../../../src/pimd/core/types/tcb/span.hpp)。PIMD 直接使用[上游版本 836dc6a](https://github.com/tcbrindle/span/blob/836dc6a0efd9849cb194e88e4aa2387436bb079b/include/tcb/span.hpp)，在模块内保留[许可文本](../../../../src/pimd/core/types/tcb/LICENSE_1_0.txt)。

调用者须保证存储有效且寿命覆盖所有借用。`ConstView` 可以从临时数组构造，不能把这样的视图保留到完整表达式结束后。数组调整大小、状态交换或恢复后，调用者重新取得视图。

形状由调用接口规定。构造时检查元素总数和乘法溢出，求值入口拒绝长度不符和非空区间的空指针。第 `i` 个珠子的坐标用 `position.subspan(i * D, D)` 借用。下标和切片范围由调用者保证，越界不保证抛出异常。默认调试构建下违反 span 的边界条件可能终止程序，发布构建下不得依赖这些检查。

`ParticleState` 只含长度为 $D$ 的坐标与动量。[`RingPolymerState`](../../../../src/pimd/solver/ring_polymer/state.h) 的 `q`、`p` 形状为 `[B,D]`，表示由具体方法固定。方法自行组合晶胞、力计算结果和专用状态。临时数组由独立工作区持有。工作区的类型随方法确定。

[求值请求](../../../../src/pimd/core/evaluation/local.h)对全部珠子指定同一组输出和同一可选晶胞。每次单构型调用只看到一个珠子。能量必须写入，空的可选视图表示未请求。输出须覆盖写入，彼此及与输入之间均不得重叠。失败时整次结果作废。

| 输出 | 汇总形状 | 定义与单位 |
| --- | --- | --- |
| `energy` | `[B]` | 未加权物理势能 $U$，hartree |
| `gradient` | `[B,D]` | 正梯度 $\mathbf{g}=\nabla_{\mathbf{R}}U$，hartree/bohr。机械力为 $-\mathbf{g}$ |
| `hessian` | `[B,D,D]` | 笛卡尔二阶导数，hartree/bohr² |
| `virial` | `[B,d,d]` | 仿射应变导数，hartree。是否支持由模型单独声明 |
| `cell_derivative` | `[B,d,d]` | 固定笛卡尔位置时对晶胞的显式导数，hartree/bohr。要求给出晶胞 |

`bind_potential` 持有传入的普通模型对象，复制绑定时共享该对象。每个进程单独构造本地实例。模型不保留调用者的视图。`LocalEvaluator` 在构造时校验模型能力，并保存本地分片各字段的总长度和每个珠子的元素数。单次求值入口在接收新数组时检查长度、存储及重叠情况。经典 MD 通过 `EvaluateBeads::bind` 一次检查并借用整条轨迹的固定缓冲区，更换存储后必须重新绑定。两种入口在每次求值前都检查当前输入的有限性。检查失败时不调用模型，也不改写输出。多进程组将已检查的输入分发到按固定布局分配的独立缓冲区，各进程直接使用本地切片，在返回或收集前检查本地结果的有限性。特定模型的动态几何限制由其求值函数检查。

`ForceFrame` 依次通过 `update_position`、`evaluate`、`update_sampling`、`update_integration` 填写实空间位置、原始物理结果、修正后的实空间梯度和传播梯度。后两者分别保存，均为 `[B,D]`。刷新前先使依赖结果失效，异常后读取未完成的阶段会报错。改变 `q` 前由更新函数调用 `invalidate`，只改晶胞时调用 `invalidate_evaluation`。这要求方法显式管理刷新点，数组写入不会自动触发求值。

## 一条轨迹的提交顺序

[run_trajectory](../../../../src/pimd/core/control/trajectory.h) 接收已绑定的完整操作。新段直接检查时间表，续算由 `validate_progress` 一并检查时间表和已提交的进度。检查失败时保留原状态。新段可先执行准备与初始求值，再按需记录第 0 步。完整续算跳过这两项。从 `next_step` 起，每次完整更新后按需检查，检查通过才推进步号。随后依次采样、在完整块末尾交换、标记为已提交并按需写检查点。各间隔都以全局步号为准。尾块不足指定长度时不交换。

`make_recorder` 先求样本，再把步号和已算好的样本交给写出函数。写入成功返回后才增加有效记录数。`attempt_trial` 让试探函数只读已接受状态，在独立缓冲区构造候选状态。接受时用一次不抛异常的交换提交，拒绝时保留已消耗的随机数。操作抛出异常时，控制流程将本次运行标记为失败，禁止复用或另存为有效检查点。已经写出的记录不会被自动回滚。

## 并行求值和随机流

[run_trajectories](../../../../src/pimd/core/evaluation/group.h) 沿用[现有分组和批次](runtime.md#communicators-and-batches)。准备时核对组内请求是否相同，在 WORLD 上协调准备结果。多进程执行要求后端支持各进程独立求值，包括每组只有一个进程的轨迹并行。

每个活跃组只有组根调用轨迹函数，独占完整状态、随机流和输出进度。单进程组直接调用本地求值器。多进程组每次在 `bead_comm` 内广播请求和可选晶胞，通过 `Scatterv` 分发坐标，各进程计算本地构型。组内归约成功状态后，才用 `Gatherv` 按珠子顺序收集各字段。分到零个珠子的进程参加通信但不调用模型。组根正常返回或抛出异常时都会通知工作进程结束。各组可以发起不同次数的求值。每批结束时包含空闲组在内的全部进程协调状态，失败则不启动下一批。此机制要求进程及 MPI 通信仍正常。

随机流采用 opendf `4844e5b` 的 `trajectory_seeded_engine` 约定，将运行种子的低、高 32 位、全局轨迹编号的低、高 32 位依次交给 `std::seed_seq`，构造 `std::mt19937`。随机引擎由调用者显式传入。测试比较同一轨迹的引擎输出，没有对浮点轨迹的跨平台重放作出保证。

## 恢复接口

- **完整续算**。只允许从已提交边界保存。`resume` 先检查定义、运行进度和方法状态是否齐全，再核对全局编号、种子、实际体系及模型参数、表示、算法、时间步、采样和交换规则。允许改变进程布局、终止步与检查点间隔，终止步不得早于已完成的步。有效样本数和末次采样步须同时符合时间表和已有输出。通过后才复制出新的运行对象。方法负责验证并保存所依赖的中间阶段梯度、辅助变量、分布缓存和统计历史。
- **初态导入**。`import_initial` 从单个实空间构型读取位置，并按选择读取动量和晶胞。缺少指定字段即报错。初始化函数按新方法构造状态，使用新种子和轨迹编号对应的随机流。步号、统计历史和输出从新段开始。

内存检查点使用强类型值。[文件读取器](md-files.md#recovery)另行核对轨迹身份、时间网格、有效记录与检查点边界。内存测试在第 3 步保存，续算到第 8 步，逐项比较状态、随机流、统计值及第 0、2、4、6、8 步的样本。内存测试不覆盖文件损坏、跨版本兼容或物理正确性。
