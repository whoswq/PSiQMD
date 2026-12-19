# PIMD 的设计原则与模块分工

**让可以独立改变的科学选择在代码中也能独立改变。** 选势能面、选坐标表示、选系综、选积分器和分配 MPI 进程，分别回答不同的问题。如果换一种并行布局就得改积分公式，或者增加一个估计量就得改力场的继承关系，应当先检查这些职责在哪里混到了一起。

[接口与验证范围](contracts-zh.md)列出了实现入口和验证依据。[经典 MD](solvers/md.md) 支持[孤立小分子](model/smallmol.md)和周期性 [GeneralFF](model/generalff.md) 体系。周期体系可固定晶胞，也可用[经典 NPT](solvers/npt.md) 控制外压。[闭合路径 PIMD](solvers/pathintegral.md) 支持定温和恒温恒压采样。

## 核心目录与依赖

`src/pimd/cpprun/` 包含[主程序](../../../../src/pimd/cpprun/psipimd.cpp)。[启动流程](../../../../src/pimd/cpprun/Simulation.cpp)负责读入参数、准备并行环境和日志。[经典 MD 运行入口](../../../../src/pimd/solver/md/MdSolver.cpp)选择积分器、建立轨迹并请求求值。`core/` 的七个子目录提供各方法共用的类型、计算工具和运行接口。

| 目录 | 职责与依赖 |
| --- | --- |
| `types/` | [标量](../../../../src/pimd/core/types/scalar.h)、[数组与视图](../../../../src/pimd/core/types/array.h)。公共枚举及其通用映射也归这里。基础类型独立于其他 PIMD 模块、JSON、MPI 和文件系统 |
| `math/` | [随机引擎的构造](../../../../src/pimd/core/math/random.h)、[单位换算与元素查询](units.md)和通用数值算法。可使用基础类型，不读取模拟状态或运行参数 |
| `state/` | [体系与初始构型](../../../../src/pimd/core/state/System.h)、[相空间](../../../../src/pimd/core/state/PhaseSpace.h)、[力计算结果](../../../../src/pimd/core/state/PhaseSpace.h)和[运行进度](../../../../src/pimd/core/state/Trajectory.h)各自持有数据。每条轨迹的随机引擎由 `RunState` 持有 |
| `io/` | [解析输入和换算单位](../../../../src/pimd/core/io/input.cpp)、[读写原始字节](../../../../src/pimd/core/io/snapshot.cpp)、串行 HDF5 读写。写出时只接收已算好的结果 |
| `control/` | [公共时间循环](../../../../src/pimd/core/control/AbstractSolver.cpp)按[时间表](../../../../src/pimd/core/control/Schedule.h)调度完整更新、采样和检查点。输入只需引用 `Schedule` 和 `Flow` 的定义 |
| `evaluation/` | [检查模型能力并执行本地求值](../../../../src/pimd/core/evaluation/Evaluation.cpp)，绑定当前轨迹的坐标与输出数组 |
| `parallel/` | [管理 MPI 会话和通信域](../../../../src/pimd/core/parallel/MpiRuntime.cpp)并划分珠子区间 |

通用线性代数和傅里叶变换归 `math/`。力场、周期几何和压浴共用 [Vector3](../../../../src/pimd/core/math/Vector3.h) 表示三维向量。粒子坐标和动量按 `xyz` 顺序连续存储，`vector3::load` 从指定位置复制三个分量。`vector3::dot` 和 `vector3::cross` 分别计算点积和叉积，`vector3::norm` 和 `vector3::squared_norm` 分别计算欧氏范数及其平方。

[Matrix3](../../../../src/pimd/core/math/Matrix3.h) 按行存储 3×3 矩阵。专用于这一尺寸的运算放在 `matrix3` 命名空间中。`matrix3::from_view` 从视图复制九个元素，`matrix3::trace` 求迹，`matrix3::multiply` 计算矩阵乘积，`matrix3::transform` 将矩阵作用于列向量。压浴通过 [`matrix3::evolution`](../../../../src/pimd/core/math/Matrix3.cpp) 同时计算矩阵指数和 φ₁ 函数。

简正模和 Staging 变换取决于路径表示，归 `solver/`。热浴、压浴、MT-PIMD 质量张量及其分解工作区由使用它们的方法管理。经典 MD 和路径积分共用[压力估计与活塞更新](../../../../src/pimd/solver/barostat/Pressure.cpp)及[晶胞与粒子的耦合更新](../../../../src/pimd/solver/barostat/CellUpdate.cpp)。[热浴](../../../../src/pimd/solver/thermostat/Langevin.cpp)和[压浴](../../../../src/pimd/solver/barostat/Barostat.cpp)各自解析参数。力场和[集体变量](solvers/cv.md)共用 `core/math/` 中的[最近像搜索](../../../../src/pimd/core/math/PeriodicCell.cpp)。邻居表归 `model/`。[伞形偏置](solvers/umbrella.md)只作用于求解器的采样梯度和压力。

经典 MD 和 PIMD 共用 `solver/io/` 下的两个头文件。[TrajectoryFileFormat.h](../../../../src/pimd/solver/io/TrajectoryFileFormat.h) 统一规定轨迹和检查点的文件名、格式版本及单位标签。[NptSampleWriter.h](../../../../src/pimd/solver/io/NptSampleWriter.h) 定义 NPT 必需的输出字段，按采样行写入压力、活塞动量、维里及对应的子步编号。两个求解器各自写入步末晶胞和体积。

## 从入口读到积分器

[Simulation](../../../../src/pimd/cpprun/Simulation.cpp) 的 `initialize` 读取输入，构造当前进程的模型、体系与求解器并建立通信组。`execute` 调用 [run_trajectories](../../../../src/pimd/cpprun/Trajectories.cpp) 组织批次和组内分片，只有组根进入 [AbstractSolver 的时间循环](../../../../src/pimd/core/control/AbstractSolver.cpp)。`finalize` 检查执行结果和日志，资源随对象离开作用域释放。模型和质量数组的寿命覆盖求解器及其借用的视图。

### 动力学方法与系综

同一种动力学方法的定胞和变胞轨迹共用一个求解器。以经典 MD 为例，`solver.method = md` 选定方法，`thermostat` 与 `barostat` 决定系综，`solver.integrator` 指定完整步序。

| 入口 | 职责 |
| --- | --- |
| [MdSolver](../../../../src/pimd/solver/md/MdSolver.cpp) | 持有运行参数，初始化每条轨迹，绑定求值器，选择完整步，按调度检查状态和输出 |
| [MdSolverState](../../../../src/pimd/solver/md/MdSolverState.h) | `MdParameters` 定义两种分裂的参数和整步函数类型。`MdTrajectory` 组合 `MdState` 与运行进度。[构造与校验](../../../../src/pimd/solver/md/MdSolverState.cpp)供求解器与独立测试共用 |
| [MdNvtIntegrator](../../../../src/pimd/solver/md/MdNvtIntegrator.cpp) | 定胞 NVE 与 NVT 共用动量和坐标更新。NVE 无热浴，BAOAB 在中点做一次整步热浴，OBABO 在两端各做一次半步热浴 |
| [MdNptIntegrator](../../../../src/pimd/solver/md/MdNptIntegrator.cpp) | [九种 NPT 分裂](solvers/npt.md#complete-steps)用函数规定子步次序。[`NptOperations`](../../../../src/pimd/solver/md/MdNptIntegrator.h) 在一步内共用轨迹、求值接口、随机引擎和矩阵缓存。分裂表给出热浴时长和输出阶段 |
| [MdInput](../../../../src/pimd/solver/md/io/MdInput.cpp) | 解析参数、初态和调度，确定各输出列与容量，生成文件头模板 |
| [MdIO](../../../../src/pimd/solver/md/io/MdIO.cpp) | 根据每条轨迹的实际晶胞和随机流补全[文件头](md-files.md)，按控制层给出的行号写入采样和帧。重启时读取物理初态及可选的随机流，求解器重新求力并初始化压力 |

[PimdSolver](../../../../src/pimd/solver/pathintegral/PimdSolver.cpp) 按相同分工组织定胞和变胞传播。两者共用[路径状态](../../../../src/pimd/solver/pathintegral/PimdSolverState.h)、表示变换、作用量和估计量。[定胞积分器](../../../../src/pimd/solver/pathintegral/PimdNvtIntegrator.cpp)提供 Cayley 半步和模式热浴，[变胞积分器](../../../../src/pimd/solver/pathintegral/PimdNptIntegrator.cpp)复用这两项操作，并根据耦合行数和表示计算弹簧或内部位移对压力的贡献。

[共享 NVT 分裂](../../../../src/pimd/solver/integrator/NvtSplitting.h)和[共享 NPT 分裂](../../../../src/pimd/solver/integrator/NptSplitting.h)用模板函数规定完整步序。构造参数时选定整步函数和热浴时长。新增步序时，在这里规定求力次数与位置，并由各方法的积分器实现子步。新增作用量时，修改[虚时间分段、权重与传播力](../../../../src/pimd/solver/pathintegral/Action.cpp)，对应的测量公式和输出字段由[估计量](../../../../src/pimd/solver/pathintegral/Estimator.cpp)维护。

MD 和 PIMD 各自在对应的积分器头文件中定义 `NvtOperations` 和 `NptOperations`，在同名源文件中实现子步。[MdOutput.h](../../../../src/pimd/solver/md/io/MdOutput.h) 和 [PimdOutput.h](../../../../src/pimd/solver/pathintegral/io/PimdOutput.h) 定义写入器私有的文件和数据集句柄。求解器通过 `MdIO.h` 和 `PimdIO.h` 使用写入器，无需包含 HDF5 头文件。

## 新增求解器

1. 在 `solver/` 下直接继承 `AbstractSolver`，将具体类标为 `final`。构造时校验参数与时间表，注册所需模型和导数。用 `Trajectory<State>` 组合公共进度和方法状态。
2. 在 `initialize_trajectory` 中重建独立轨迹，返回由该方法持有的 `RunState`。实现完整单步、检查、采样、保存和结束操作。只有提供交换的实现才声明支持 `md_mc`。数值内核使用普通函数。
3. 在[求解器工厂](../../../../src/pimd/solver/SolverFactory.cpp)映射 `solver.method`，更新构建目标。测试真实输入、手算单步、事件顺序、失败与重新启动。

## 新增模型

1. 在 `model/` 下直接继承 [AbstractModel](../../../../src/pimd/core/evaluation/AbstractModel.h)，将具体类标为 `final`。说明原子顺序、单位和支持的导数，实现单构型求值和体系检查。需要批量调用的后端还要实现 `batch_size` 和 `evaluate_batch`，并验证分片边界。可参考 [SmallMoleculeModel](../../../../src/pimd/model/molecular_pes/SmallMoleculeModel.cpp)。
2. 在[模型工厂](../../../../src/pimd/model/ModelFactory.cpp)解析 `model.type` 及专用参数，更新构建目标。用独立参考值验证能量和导数，并覆盖不支持的输入。
3. 每个进程的 `Simulation` 独立构造并持有当前计算所需的模型对象。求解器为每项请求保存一个 `Evaluation`，借用本进程的模型，构造时按相同顺序调用 `register_evaluation`。开始运行后不能追加请求。多个请求可同时绑定到各自的输出数组，分别调用 `evaluate()`。参见[双模型测试](../../../../tests/pimd/parallel/group_evaluation.cpp)。命令行仍只支持一个模型和求解器组合，尚无跨阶段状态传递。

## 从一个构型到一次观测

设想同一个势能面分别用于经典 MD 和 PIMD。给定相同的实空间构型、晶胞和势能参数，两次求值应有相同的物理含义。它们的差别在于需要求值的构型有多少个、怎样由传播坐标得到这些构型、怎样使用返回的梯度，以及何时测量物理量。沿这条计算路径可以确定模块边界。

| 要回答的问题 | 负责的模块 | 交给下一环节的内容 |
| --- | --- | --- |
| 体系由什么组成 | System 与输入读取器 | 固定的维数、物理质量、原子类型和拓扑，以及独立的初始构型和势能参数 |
| 怎样构造一条新轨迹 | Initialization | 按所选方法建立的坐标、共轭动量和必要的辅助状态 |
| 某个物理构型的势能是多少 | Model | 单构型的能量和请求的导数 |
| 由谁计算各个构型 | Evaluation | 按原构型顺序排列的求值结果 |
| 传播时需要怎样的梯度 | Action、偏置与坐标变换 | 对原始物理梯度施加修正，并转换到传播坐标 |
| 一步更新包含哪些操作 | 求解器选定的积分器或采样器 | 依照算法规定的顺序和求值时刻完成一步传播或一次试探 |
| 何时推进、检查、采样和保存 | Control | 完整更新之间的时序和已提交的进度 |
| 测量什么、如何保存 | Estimator 与 IO | 前者按物理定义产生样本，后者写出已算好的结果并验证写入进度 |

这条边界也适用于有内部资源的模型。邻居表、FFT 计划和外部势能库句柄可以由模型持有。改变初始动量分布不应影响模型的构造。若内部历史会改变后续结果，必须为它规定恢复方式。仅凭“可以重新分配内存”无法判定它能否作为临时工作区丢弃。

## 先确定数据的物理含义和寿命

逐珠求值和简正模变换沿不同的轴访问数组。实现时按[高性能程序的设计哲学](../../../shared/high-performance.md)比较布局、变换和工作区的代价。

对于每个新增数组，先写明谁生成它、谁可以改它、下一次在什么阶段使用它，以及在何种条件下失效。然后再决定把它放在哪里。

以环聚合物为例，主状态保存实际传播的坐标和相应的共轭动量。实空间珠子坐标是一次变换的结果。某个子步需要的梯度可以来自更早的构型。同一次模拟中，跨步使用的梯度要保留到最后一次读取。

| 数据 | 典型例子 | 判断依据 |
| --- | --- | --- |
| 固定定义与参数 | 物理质量、采样质量、变换系数 | 由本次输入给定，换算后只读 |
| 动力学状态 | 传播坐标、动量、热浴或活塞变量 | 后续演化直接依赖，按方法组合 |
| 力计算结果 | 实空间坐标、原始能量与梯度、采样梯度、传播梯度 | 标明依赖的构型和积分阶段，在本次模拟内按子步顺序保留或更新 |
| 工作区 | 辅助求值、变换暂存量、局部分片 | 下一次使用前可完全覆盖，不能覆盖仍在使用的物理量 |
| 运行进度 | 全局轨迹编号、随机引擎、下一步和输出位置 | 与轨迹同行，不能随进程号或批次变化 |
| 统计历史和样本 | 累计值、接受次数、单次观测 | 区分未来仍要读取的历史和已经交给写出程序的结果 |

例如，高阶作用量或偏置可能改变采样梯度，而估计量仍要读取原始物理梯度。两个数组的形状即使相同，也要先证明定义、归一化和最后一次使用的时刻都允许复用，才能共享存储。辅助求值应使用独立工作区。自适应偏置若反过来影响后续采样，其历史就属于必须恢复的状态。

每条周期轨迹都有自己的晶胞。模型的参考晶胞仅用于设置初态。只有控压轨迹才需要额外保存活塞动量、传播时所用的活塞动量快照，以及最近一次求力和计算压力时的状态。未来若盒内粒子组成会改变，物种定义仍归体系所有，当前粒子次序和数量由各盒分别持有。这样可以避免每种计算都为所有可能的方法分配数组。

## 把动态选择放在完整操作的边界

模型用普通类管理参数和私有资源，每次虚函数调用求一个构型，或求本进程的一批独立构型。[批量接口](contracts-zh.md)保留逐珠的能量和导数。模型之间可以有完全不同的内部布局。原子对遍历、几何计算和静电数值内核可以在内部直接复用，无须对每个原子对做动态分派。

积分器同样用普通函数表达。打开一个完整更新函数，应能读出子步次序、系数、随机抽样位置和求值点。控制流程只调用完整更新。输入可以选择已定义的流程和组件，不能拼写任意子步序列。一个新序列需要自己的算法定义、适用条件和独立测试。

准备阶段先解析单位和输入，再汇总积分器、作用量与估计量的需求。若只增加了一个需要晶胞导数的估计量，原先足够的势能接口可能已经不够。此时应在创建轨迹前说明缺少哪种导数。不能拿另一个形状相同的张量替代，也不能悄悄删掉估计量。

## 把并行策略与轨迹身份分开

组根持有完整动力学状态和随机流，工作进程只接收本次分片所需的构型。这样坐标变换和更新次序集中在组根，其他轨迹组可以独立推进。代价是全局变换的计算量和完整路径的内存仍集中在组根。以后是否分布式执行这些变换，应由实测开销和等价性验证决定。

同一全局轨迹编号在不同分组下应得到相同的初始随机流。保证这一点还不足以证明不同并行布局下所有浮点结果逐位一致。求和顺序、分支和抽样次数仍需逐项核对。工作进程求值失败时，组内先确认状态，再决定是否收集结果。尾批空闲组只在约定的全局同步点参加协调。

## 区分提交、拒绝和恢复

试探计算在独立缓冲区中准备耦合状态。接受时一起提交坐标、粒子布局和相关缓存的有效性。正常拒绝保留原状态，并按算法保留已经消耗的随机数。计算失败不能当作一次拒绝计入统计。时间演化可显式启用[自动回退](contracts-zh.md)，其他失败会中止运行。

经典 MD 的[重启](md-files.md#recovery)把文件里的物理量作为新模拟的初态。力和压力由当前模型重新计算。热浴、采样和写出均从第 0 步开始，只允许选择是否恢复随机流。

## 新功能应改在哪里

| 扩展 | 首先检查 | 应保持稳定的部分 |
| --- | --- | --- |
| 新力场 | 参数读取、单构型绑定、能力声明、给定构型的独立参考值 | 已有积分器与轨迹调度 |
| 新积分器 | 完整更新、子步依赖和恢复阶段、单步参考结果 | 势能参数读取和通信方式 |
| 新作用量或偏置 | 原始量与修正量的区别、辅助工作区、额外求值需求 | 单构型势能的物理定义 |
| 新估计量 | 所需原始量、采样时刻、权重与归一化 | 传播顺序和随机流 |
| 新并行策略 | 分片、进程能力、顺序、失败协调及串行对照 | 积分公式与全局轨迹编号 |
| 新输出格式 | 字段含义、单位、有效记录数、损坏检查与续算衔接 | 势能、估计和随机抽样算法 |

有些物理问题本来就超出单构型求值。例如，依赖相邻路径段的作用量要在路径层组合，质量张量由演化方法根据几何与拓扑构造，分数分子相互作用可以和整盒势能共享成对计算内核。遇到这类需求，优先复用物理含义相同的计算，再为新增的物理关系单独定义接口。

架构测试用可预测的标记值检查调用关系。实际迁入物理方法时，仍须按[独立验证要求](../../../shared/scientific-computing.md#independent-checks)给出参考量、误差判据和适用范围。
