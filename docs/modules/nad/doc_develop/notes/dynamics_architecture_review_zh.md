# PSiNaD 架构、动力学方法接入与基础组件审查

PSiNaD（Phase Space Integrated Nonadiabatic Dynamics）用一组轨迹模拟核与电子自由度的耦合演化。理解它最快的办法是跟踪一条轨迹。模型给出当前位置的电子哈密顿量及其导数，若干计算节点推进核动量、位置和电子态，记录器再把轨迹上的量变成可供比较的观测值。**自己的方法应该接在哪一层，取决于方程里究竟改变了哪一步。**

本文以 `lhc_dev_soc` 分支的 `6dd5a32` 为审查基线。运行验证覆盖自有 C++ 基础组件、串行动力学以及小规模 MPI 轨迹计算。审查期间工作树另有 CLI、MPI 和随机数改动，文末给出了对照。第三方库内部、实际外部量化作业和 Python 绑定的端到端运行不在本次验证范围内。

## 一条 FMO 轨迹怎样从输入走到输出

仓库的 FMO 输入适合当阅读起点。它选择 `model.name=SystemBath`、`system_flag=FMO`、`solver.name=NAD`。模型有 7 个电子态和 350 个核自由度。这个算例用高斯核采样、`SQCtest01` 电子采样和 `NAF` 力，固定种子为 7。时间步长 0.1 fs，每 100 步记一次，20 fs 的输出有 0、10、20 fs 三帧。可以逐项把 JSON 中的选择与下列调用对应起来。[FMO 输入](../../../../../tests/nad/resume_mode/fmo/param_seed.json) · [串行入口](../../../../../src/nad/cpprun/psinad.cpp#L45)

```mermaid
flowchart TD
    A["psinad 读取 JSON 和命令行覆盖项"] --> B["按 model.name 构造 Model"]
    B --> C["按名字构造 Sampling 和动力学 Solver"]
    C --> D["两套 Kernel 绑定同一份 Param 和 DataSet"]
    D --> E["逐条轨迹采样核与电子初态"]
    E --> F["步前计算观测量，按 sstep 记录"]
    F --> G["推进核与电子，按需重算模型和力"]
    G --> F
    F --> H["轨迹收尾，合并各条轨迹的记录"]
```

1. **选择模型与算法。** `psinad` 读参数，按 `model.name` 创建一个模型，再用同一个模型组装采样和动力学两套节点。两个字符串工厂均手写在源码中。模型工厂包括 `SystemBath`、`NAD1D`、`LVCM`、`QM` 等，求解器工厂包括 `Sampling`、`NAD`、`NAD-coup`、`NAD-adapt`、`NAD-adaptM` 和 `NAD-adaptM-split20`。串行入口读取了 `solver.scheme`，应用它的调用却被注释了。选一套现成方法时应核对实际生效的采样、力、表象和跃迁选项。[模型工厂](../../../../../src/nad/models/src/ModelFactory.cpp#L15) · [求解器工厂](../../../../../src/nad/solvers/src/SolverFactory.cpp#L17) · [入口组装](../../../../../src/nad/cpprun/psinad.cpp#L60)
2. **构造初态。** `Sampling_Kernel` 先接入加载、随机数和维度节点，再依次做核采样、模型求值、表象变换、电子采样、观测量及初始力计算。这个次序有物理依赖。例如，电子采样可能需要刚刚由模型势矩阵求得的变换矩阵，第一次动量半步则需要初始力。[采样装配](../../../../../src/nad/solvers/src/Sampling_Kernel.cpp#L30)
3. **推进一个固定时间步。** 在 `NAD_Kernel` 内，动量先走半步，更新表象和电子态，位置走两个连续半步，在新位置重算模型与表象，再走电子半步。随后决定是否换态，必要时为新占据态重算梯度，计算新力，完成第二个动量半步，再检查或调整能量。特定力策略还在两端插入 `Kernel_ExactPropagator`。同一个半步节点可在一条链中出现两次。要判断公式在旧位置还是新位置求值，直接看 `appendChild` 的顺序。[固定步装配](../../../../../src/nad/solvers/src/NAD_Kernel.cpp#L60) · [跃迁后的重算](../../../../../src/nad/solvers/src/NAD_Kernel.cpp#L79)
4. **记录和汇总。** 步进节点先执行条件记录，再执行推进。到最后一个采样时刻，当前实现设置 `dt=0`、`frozen=true`。记录规则可以引用当前量、初始量和带指标的张量，最后按规则复制、求和或平均。FMO 输入的输出指标保留了电子态下标，得到逐态列。把该指标从输出中去掉会请求缩并，这条路径有后文所述的错误。固定步程序把终点向下对齐到完整的 `sstep × dt` 记录块，设计非整倍数的算例时要检查实际最后一帧。[迭代及终点](../../../../../src/nad/kernels/src/Kernel_Iterative.cpp#L168) · [时间网格](../../../../../src/nad/kernels/src/Kernel_Iterative.cpp#L75) · [轨迹汇总](../../../../../src/nad/core/src/RuleEvaluator.cpp#L297)

`psinad` 适合从采样开始跑完整轨迹。分阶段运行另有 `psisamp` 和 `psidyn`。现有固定步续算示例用 `psidyn` 加 `:resume` 读取指定帧的快照，延长终点并保留历史输出。MPI 入口主要把外层轨迹按编号分给不同进程。Python 的 `Context::run()` 在这个版本只递增阶段号，实际推进循环已被注释。给 C++ 动力学接方法时，可直接以串行入口和求解器装配函数为准。[固定步续算示例](../../../../../tests/nad/resume_mode/fmo/run.sh#L15) · [MPI 入口](../../../../../src/nad/cpprun/psinad_mpi.cpp) · [Context 实现](../../../../../src/nad/core/src/Context.cpp#L18)

## 模块边界、设计模式和数据约定

| 位置 | 职责 | 开发新方法时要回答的问题 |
| --- | --- | --- |
| `src/nad/cpprun` | 读取命令行，构造模型与求解器，管理轨迹编号和输出 | 从采样开始、读断点还是批量跑轨迹？[psinad](../../../../../src/nad/cpprun/psinad.cpp#L76) |
| `src/nad/models` | 实现模型在给定核构型上的势矩阵、导数及其他模型量。基类 `Model` 也继承 `Kernel` | 改的是物理模型，还是已有模型上的运动方程？[Model](../../../../../src/nad/core/include/psnd/Model.h#L34) |
| `src/nad/solvers` | 用装配函数决定节点、顺序与子步系数。`Solver` 持有根节点 | 方法是否需要新的算符分裂、模型求值时机或事件顺序？[Solver](../../../../../src/nad/core/include/psnd/Solver.h) · [NAD 装配](../../../../../src/nad/solvers/src/NAD_Kernel.cpp#L46) |
| `src/nad/kernels` | 实现采样、表象变换、推进、选态、求力、记录、步长与恢复逻辑 | 哪个节点生产所需输入，谁会在下一步消费更改后的量？[动量更新](../../../../../src/nad/kernels/src/Kernel_Update_p.cpp#L74) · [电子传播](../../../../../src/nad/kernels/src/Kernel_Update_U.cpp#L74) |
| `src/nad/core` | 管理参数、维度、具名张量、节点生命周期、记录规则与自有数值辅助函数 | 数组归谁所有，记录是否执行了求和，状态何时被复制？[Kernel](../../../../../src/nad/core/src/Kernel.cpp#L36) · [DataSet](../../../../../src/nad/core/src/DataSet.cpp#L45) |

这里可以辨认出三种具体设计。**工厂**把输入名字映射到 C++ 对象。**组合**把模型、传播器和记录器装到同一套节点接口下，既能串行执行，也能由迭代节点控制其子节点。**模板方法**把连接与执行的阶段放在 `Kernel` 基类，具体节点重写对应的 `*_impl`。数据通过同一份具名 `DataSet` 传递，一个节点把力写进张量，下一个节点已经能读到它。[工厂](../../../../../src/nad/solvers/src/SolverFactory.cpp#L17) · [节点生命周期](../../../../../src/nad/core/src/Kernel.cpp#L36) · [动力学装配](../../../../../src/nad/solvers/src/NAD_Kernel.cpp#L89)

对一个新节点，`setInputParam_impl` 读方法参数，`setInputDataSet_impl` 用 `DS->def(DATA::...)` 绑定数组，`initializeKernel_impl` 准备本条轨迹，`executeKernel_impl` 做本次计算，`finalizeKernel_impl` 收尾。`Param`、`DataSet` 在同一进程的轨迹间复用，`Status&` 传递轨迹号、首步、冻结和成败等标志。共享节点的参数和数组绑定有去重，初始化与执行却按它在装配中的出现位置调用。把新节点插入多个位置时，尤其要检查初始化是否重复清空历史或消费随机数。[生命周期实现](../../../../../src/nad/core/src/Kernel.cpp#L36) · [提前绑定与初始化](../../../../../src/nad/kernels/src/Kernel_Prioritization.cpp#L22)

### 维度和字段

`M` 是外层蒙特卡洛轨迹数，`P` 是单次计算内并列的构型数，在具体算法里也可对应多个珠子或组态。`N` 是核自由度数，`F` 是电子态数。前述 FMO 例中 `M=P=1`。数组通常连续存储，最后一个下标变化最快。代码用 `span` 暴露底层张量的可写视图。一个核函数对视图的修改会立即影响后续节点。[维度来源](../../../../../src/nad/kernels/src/Kernel_Read_Dimensions.cpp#L14) · [形状定义](../../../../../src/nad/core/src/vars_list.cpp#L45) · [视图绑定](../../../../../src/nad/core/src/DataSet.cpp#L66)

| 字段 | 常见形状 | 使用约定 |
| --- | --- | --- |
| `integrator.x, p, f, m, minv` | `[P,N]` | 动量节点执行 `p -= f × scale × dt`。写入 `f` 的量按有效势能梯度的符号约定。位置节点用 `p × minv` 推进。[动量](../../../../../src/nad/kernels/src/Kernel_Update_p.cpp#L74) · [位置](../../../../../src/nad/kernels/src/Kernel_Update_x.cpp#L39) |
| `integrator.c, occ_nuc` | `[P,F]`、`[P]` | 电子振幅与从零开始的活动态编号。活动态、电子布居和窗口估计量在算法中有不同用途。[振幅及活动态](../../../../../src/nad/core/src/vars_list.cpp#L184) · [电子采样](../../../../../src/nad/kernels/src/Sampling_Elec.cpp#L189) |
| `integrator.U, rho_ele, rho_nuc` | `[P,F,F]` | 累积传播矩阵、电子密度或映射变量、供核运动求力的矩阵。测归一化前先确定具体采样与估计量的定义。[字段](../../../../../src/nad/core/src/vars_list.cpp#L211) · [传播更新](../../../../../src/nad/kernels/src/Kernel_Update_U.cpp#L132) |
| `model.V, dV, vpes, grad` | `[P,F,F]`、`[P,N,F,F]`、`[P]`、`[P,N]` | 电子势矩阵及其导数，以及模型单独提供的标量势与梯度。复数自旋轨道耦合路径另有 `Vc, dVc, Tc` 等数组。[模型字段](../../../../../src/nad/core/src/vars_list.cpp#L313) · [复数表象字段](../../../../../src/nad/core/src/vars_list.cpp#L362) |

时间等带单位的输入由 `Param` 转为内部原子单位。固定步的 `get_real({"model.dt","solver.dt"}, ...)` 按顺序取首个存在的键，同时给两处赋值时 `model.dt` 生效。[单位及键优先级](../../../../../src/nad/core/src/Param.cpp#L340) · [时间步来源](../../../../../src/nad/kernels/src/Kernel_Iterative.cpp#L75)

**表象决定数组里每个态下标的含义。** 比如在实数模型中，`V` 可以用透热（diabatic）基表示。在当前核位置将它对角化，`T` 的列就是绝热（adiabatic）本征态。此时 `Tᵀ dV T` 是在绝热基中表示的梯度算符，其非对角元与导数耦合之间还差一个能隙因子。总开关 `representation_flag` 决定节点如何构造传播数据。输入存储、电子推进、核力和观测量另有 `inp_repr_flag`、`ele_repr_flag`、`nuc_repr_flag`、`tcf_repr_flag`。自定义方法应明确每个矩阵在何处换基，对复数表象还要区分转置与共轭转置。[表象配置](../../../../../src/nad/kernels/src/Kernel_Representation.cpp#L81) · [梯度和有效哈密顿量](../../../../../src/nad/kernels/src/Kernel_Representation.cpp#L359)

## 自己的方法应该接在哪里

| 方法实际改变的内容 | 最小接入点 | 同时核对 |
| --- | --- | --- |
| 核受到的非绝热力 | 在 `Kernel_NAForce` 增加具名策略，或在装配中替换求力节点 | 采样末尾的初始力和每个宏步的力必须遵循同一公式。检查 `f` 的符号、取用的密度与表象、标量势，以及能量和跃迁重标度是否仍一致。[求力策略](../../../../../src/nad/kernels/include/psnd/Kernel_NAForce.h#L36) · [求力实现](../../../../../src/nad/kernels/src/Kernel_NAForce.cpp#L200) |
| 电子运动方程或传播器 | 扩展或替换 `Kernel_Update_U` | 若沿用现有更新约定，区分单子步 `Udt` 和累计 `U`，明确 `c`、`rho_ele`、`rho_nuc` 中哪些量需要同步。取本次的 `scale × control.dt`，包括拒步重试后的实际子步。[电子子步](../../../../../src/nad/kernels/src/Kernel_Update_U.cpp#L74) |
| 初态分布、布居估计量或跃迁判据 | 分别从 `Sampling_Nucl/Elec`、`Kernel_Elec_Functions` 与记录规则、`Kernel_Elec_Switch` 入手 | 决定是只改变输出，还是会改变力与轨迹。换态还涉及动量方向、能量和是否重算新势面的梯度。[采样次序](../../../../../src/nad/solvers/src/Sampling_Kernel.cpp#L34) · [观测量](../../../../../src/nad/kernels/src/Kernel_Elec_Functions.cpp) · [选态](../../../../../src/nad/kernels/src/Kernel_Elec_Switch.cpp#L71) |
| 时间分裂、整套耦合方程或模型求值顺序 | 参考 `NAD_Kernel.cpp` 在 `src/nad/solvers/src` 新建装配函数，并在 `defaultSolverFactory` 注册新名字 | 逐个列出半步系数、采样点、模型求值位置和跃迁时机。固定步、自适应和多构型求解器有不同装配，按实际支持范围接入。[固定步装配](../../../../../src/nad/solvers/src/NAD_Kernel.cpp#L46) · [注册位置](../../../../../src/nad/solvers/src/SolverFactory.cpp#L17) |
| 哈密顿量、势能面或电子结构数据来源 | 实现 `Model` 接口，注册到 `defaultModelFactory` | 给出矩阵、导数、单位与表象，先在已知构型上单独核对这些量，再接现有传播器。[模型接口](../../../../../src/nad/core/include/psnd/Model.h#L34) · [注册位置](../../../../../src/nad/models/src/ModelFactory.cpp#L15) |

增加跨节点共享字段时，在 `vars_list.cpp` 定义名称、标量类型、形状和含义，并核对实际包含的 `psnd/vars_list.h` 声明。当前 CMake 另生成 `generate/vars_list.h`，而自有源码大量包含带 `psnd/` 前缀的公开头。增加新的 `.cpp` 后要重新运行 CMake 配置，它在配置阶段用 glob 收集源码。新字段能在正向一步里读写之后，还要逐项决定如何初始化、拒步回退和断点恢复。[字段定义](../../../../../src/nad/core/src/vars_list.cpp#L184) · [公开头](../../../../../src/nad/core/include/psnd/vars_list.h) · [生成路径](../../../../../src/nad/CMakeLists.txt#L2) · [源码收集](../../../../../src/nad/CMakeLists.txt#L20)

## 审查发现

### 会直接改变观测量、力或轨迹的缺陷

**1. 记录规则做张量缩并时只留下最后一项。已在串行 CLI 验证。** 对同一份 FMO 数据，同时输出七个对角元 `diag<mi>:R(K0<mii>)` 和它们的迹 `tr<m>:R(K0<mii>)`。零时刻七项之和为 **2.783638025**，程序给出的迹为 **0.373827515**，恰是最后一项。10 fs 时两种计算分别为 2.7836380232 和 0.318393583。两列使用同一矩阵，无须假设映射变量的迹应为 1。记录器使用的 `einsum_fun` 在每次累加前都把目标清零。独立的 `Einsum.h` 另有一份会更新清零标志的实现。修复和回归都应走真实记录规则，至少覆盖逐元素输出、迹和点积。在这之前，可输出分量，在程序外独立求和。[记录器缩并](../../../../../src/nad/core/src/RuleEvaluator.cpp#L46) · [另一份实现](../../../../../src/nad/core/include/psnd/Einsum.h#L253)

**2. 某些可选表象组合会给出错误的梯度或电子布居。已用真实计算节点验证。** 第一例用双态对角势 `V=diag(1,2)`、导数 `dV=diag(3,4)`、活动态 0，并设置 `representation_flag=Diabatic`、`nuc_repr_flag=Adiabatic`、`naforce=BO`。表象节点只填充 `T/eig/E/H`，求力节点却从 `dE` 取值，实际得到 `f=0`，应为 3。应在绑定时校验可支持的组合，或为选中的核力表象生成对应的导数。[表象生产端](../../../../../src/nad/kernels/src/Kernel_Representation.cpp#L166) · [取数与 BO 求力](../../../../../src/nad/kernels/src/Kernel_NAForce.cpp#L66)

第二例让双态哈密顿量按 `V(t)=Q(t) diag(-1,1) Q(t)ᵀ` 平滑旋转，`Q(t)` 是转角为 `t` 的二维旋转矩阵。规定 `x=t`、质量和动量均为 1，初始 diabatic 振幅为 `(1,0)`，采用原子单位。取绝热传播、diabatic 存储并开启 `basis_switch`，步长 0.005。连接真实表象节点与电子传播节点，在 `t=1` 得到固定 diabatic 基的布居 **0.40374633**，解析值为 **0.59398048**，独立的 diabatic 中点传播也给出 0.59398048。实现读取了 `basis_switch`，但时间相邻两组本征矢的匹配还受一个没有赋值的成员 `do_refer` 控制。这项检查用到了可观测的布居，修复时应保留这种双表象对照。另有 `General_soc` 与 `Diabatic` 之间的直接转换，当前函数原样返回成功，源码已标出该方向尚待实现。[表象开关](../../../../../src/nad/kernels/include/psnd/Kernel_Representation.h#L48) · [相邻步匹配](../../../../../src/nad/kernels/src/Kernel_Representation.cpp#L265) · [传播后换回存储基](../../../../../src/nad/kernels/src/Kernel_Update_U.cpp#L185) · [复数表象转换](../../../../../src/nad/kernels/src/Kernel_Representation.cpp#L65)

**3. 动量缩放和最终冻结可能令输出的能量、动量、活动态不一致。两项均已用节点验证。** `conserve_scale` 分支先算动能，再缩放动量，最后仍用缩放前的动能写总能量。取 `m=1, p=2`，势能从 1 变到 2。缩放后 `p=√2`，实际动能和总能量应为 1 和 3，字段却是 2 和 4。分母还需要处理零动能。另一个问题出现在固定步终点。循环在 `frozen=true, dt=0` 时仍执行选态节点，`hopping_choose_type=3` 可以继续抽样并施加跃迁冲量。实测活动态从 0 变为 1，动量从 2 变为约 1.78885。因此最后一行记录和节点结束后的快照可能描述不同状态。宜在缩放后重算能量，让冻结末帧只做观测。初始化时仍需允许模型计算初始能量。[能量缩放](../../../../../src/nad/kernels/src/Kernel_Conserve.cpp#L138) · [最终步](../../../../../src/nad/kernels/src/Kernel_Iterative.cpp#L171) · [选态](../../../../../src/nad/kernels/src/Kernel_Elec_Switch.cpp#L227) · [动量冲量](../../../../../src/nad/kernels/src/Kernel_Elec_Switch.cpp#L293)

**4. 默认的一维单避免交叉（SAC）示例可能根本没有经过交叉区。已用仓库输入验证。** `NAD1D` 推算模拟时间时给初态取默认 `x0=-10, p0=10`，真正初始化时的默认却是 `x0=100, p0=100`。SAC 分支还把刚读到的 `model.m0` 覆盖为 2000。沿用示例，取一条轨迹和固定种子 12345，25,000 步中坐标从约 **99.9243 走到 600.2071 a.u.**，1,251 帧均未经过零点附近的交叉区。用这个例子衡量跃迁率之前，要明确给出入射位置和动量，并检查输出的质量与坐标范围。相应的模型修复应令时长和初态共用同一组参数。[示例输入](../../../../../tests/nad/example_parm/NAD1D/param_SAC_NAFTW1.json) · [时长推算](../../../../../src/nad/models/src/Model_NAD1D.cpp#L904) · [实际初态与质量](../../../../../src/nad/models/src/Model_NAD1D.cpp#L981)

### 恢复、拒步和轨迹统计

**5. 自适应周期断点混用了步前时间和步后状态。已在 FMO 验证。** 在 `NAD-adaptM`、`dt=0.1 fs`、`msize=4`、`sstep=1` 下，每 3 步保存时，检查点写出 `recover.istep=6`、`recover.tsize=24`，物理时间字段却是 0.5 fs。按相同网格做 `:resume` 被拒绝。改为每 2 步保存，终点的冻结轮又把步号加了一次。续算进程成功退出，正确尾段 0.7、0.8、0.9、1.0 fs 变成了 0.7、0.7、0.8、0.8 fs。原因分别是接受步增加计数后没有同步物理时间，以及冻结轮被当作接受步。应在同一个已接受状态上保存物理时间、步号、子步、记录游标和动力学字段。另测 `:restart` 改步长时也有问题，从 0.1 fs 的断点把步长加倍，首帧实为 0.2 fs，旧 tick 被新步长重新解释。[设置时间](../../../../../src/nad/kernels/src/Kernel_Iterative_Adapt.cpp#L498) · [接受步](../../../../../src/nad/kernels/src/Kernel_Iterative_Adapt.cpp#L575) · [周期保存](../../../../../src/nad/kernels/src/Kernel_Iterative_Adapt.cpp#L639) · [恢复校验](../../../../../src/nad/kernels/src/Kernel_Iterative_Adapt.cpp#L228)

**6. 提前停止的轨迹带着上一条轨迹的尾帧进入系综统计。已在基线和审查期间的工作树验证。** 两条自适应轨迹中，用程序自带的 `X_STAT_1` 停止第二条，使其只产生第 0 帧。进程返回成功，汇总的后三帧却沿用了第一条的值。记录缓冲跨轨迹复用，收尾时又按整段长度合并。长作业需要按帧维护有效样本数，或在结果中明确剔除整条未完成轨迹，同时报告完成数与停止数。单纯改变 MPI 的归约算法不能补回这些信息。[停止条件](../../../../../src/nad/kernels/src/Kernel_Iterative_Adapt.cpp#L542) · [收尾调用](../../../../../src/nad/kernels/src/Kernel_Recorder.cpp#L323) · [合并逻辑](../../../../../src/nad/core/src/RuleEvaluator.cpp#L297)

**7. 读到样本、把它导入动力学、从中续算，是三条不同的代码路径。已用实际文件验证。** 串行 `psidyn` 加载无模式后缀的有效 FMO 快照，日志报告同步成功并正常退出，输入的第一个核坐标是 103.4649303414，输出零时刻的核坐标却全为零。加载器只在 `:continue`、`:restart` 或 `:resume` 分支把相应状态写回活动数据集。MPI 版本还有一条无条件把显式 `-load` 改写为 `samp` 的语句。另一方面，默认采样输出能留下零字节 `samp0.ds`，实际数据另写在 `dump-calc0.bin.ds`。普通 CLI 的 `-dump final` 也得到空的 `final0.ds`。修复应统一采样文件的命名、格式和导入约定，并验证独立的 `psisamp → psidyn` 与一体化入口在第 0 帧逐字段一致。[加载模式](../../../../../src/nad/kernels/src/Kernel_Load_DataSet.cpp#L174) · [MPI 覆盖](../../../../../src/nad/cpprun/psidyn_mpi.cpp#L45) · [输出文件](../../../../../src/nad/kernels/src/Kernel_Dump_DataSet.cpp#L22)

**8. 自适应拒步只回退九个指定字段。已用一次受控拒步验证。** 列表是 `x,p,U,occ_nuc,f,Ekin,Epot,rho_ele,c`。在试步里将 `p` 从 1 改成 3，将 `rho_nuc` 从 `diag(1,0)` 改成 `diag(0,1)`，然后返回拒步。下次尝试时动量回到 1，`rho_nuc` 仍是拒步后的值。某些分裂顺序会在重新计算电子密度前读它。方法若在试步中修改额外密度、历史变量或模型缓存，需要确定哪些可重算、哪些须回退。断点也只记录随机种子，未恢复已消耗的随机引擎与分布缓存。传播中还抽随机数的方法需要另外验证随机序列能否逐步接续。[备份字段](../../../../../src/nad/kernels/include/psnd/Kernel_Iterative_Adapt.h#L68) · [回退](../../../../../src/nad/kernels/src/Kernel_Iterative_Adapt.cpp#L611) · [自适应分裂顺序](../../../../../src/nad/solvers/src/NAD_AdaptM_Kernel.cpp#L45) · [随机引擎](../../../../../src/nad/kernels/src/Kernel_Random.cpp)

### 数据结构、参数、数值辅助函数与输入边界

| 组件 | 条件、证据与影响 | 修复方向 |
| --- | --- | --- |
| `Shape / Dimension` | **实测。** 同进程先令 `P=2,N=3`，再令 `P=4` 并重建形状，标量 `PN` 变成 12，分配张量用的 `shape_PN` 仍是 `[2,3]`。同进程扫描参数、嵌入调用或多实例运行可能用新维度计算偏移，再访问按旧维度分配的缓冲区。 | 按每次运行持有维度与不可变形状，分配时检查乘积，切片依据字段自身的轴长。[维度更新](../../../../../src/nad/core/src/vars_list.cpp#L66) · [形状冻结](../../../../../src/nad/core/include/psnd/Shape.h#L138) |
| `DataSet` 的拷贝、形状和替换 | **实测。** C++ 拷贝 `DataSet` 后写副本会改变原对象。对同一键先定义 `[2,3]` 再定义 `[3,2]` 会返回旧形状。从另一数据集拷入 2 个元素到已有 3 元素字段时，尺寸错误漏写 `throw`，末项保留旧值。删除节点的实际操作已注释，变尺寸替换还会留下临时键。 | 把共享视图与独立快照做成显式接口。校验 dtype、秩与逐轴大小，确认能完整写入后再替换，并定义已有视图的生命周期。[共享所有权](../../../../../src/nad/core/include/psnd/DataSet.h#L85) · [同键复用](../../../../../src/nad/core/src/DataSet.cpp#L51) · [跨数据集复制](../../../../../src/nad/core/src/DataSet.cpp#L101) · [删除](../../../../../src/nad/core/src/DataSet.cpp#L281) |
| 参数与时间网格 | **源码确认。** 对浮点数调用整数 getter 等不匹配组合可返回未初始化的局部变量，例如把整数选项 `sstep` 写成 `1.5`。固定步对 `dt`、`sstep` 做除法前缺少正值及有限性检查。维度以带符号参数读入再赋给 `size_t`，Release 下依赖的断言不生效。 | 类型错误报告完整键名，转换和分配前检查取值范围、乘积和步数。[参数转换](../../../../../src/nad/core/src/Param.cpp#L341) · [网格计算](../../../../../src/nad/kernels/src/Kernel_Iterative.cpp#L75) · [维度输入](../../../../../src/nad/kernels/src/Kernel_Read_Dimensions.cpp#L14) |
| 自有线性代数封装 | **实测。** 对 `diag(1,10⁻⁶)` 求伪逆，传入截断阈值 `10⁻³` 和 `10⁻⁹` 都返回第二个对角元 `10⁶`，实现忽略参数 `e`。另以仅有右上角为 1 的二阶矩阵 `J` 测通用指数，`J²=0`，所以 `exp(J)=I+J`，现有函数返回非有限值。该辅助函数有多构型调用者。 | 让伪逆遵守声明的阈值语义，为一般矩阵使用可处理不可对角化情形的指数算法。分别用阈值两侧和已知解析指数验证。[参数约定](../../../../../src/nad/core/include/psnd/linalg.h#L731) · [伪逆](../../../../../src/nad/core/src/linalg_1.cpp#L71) · [矩阵指数](../../../../../src/nad/core/src/linalg_1.cpp#L97) · [调用点](../../../../../src/nad/kernels/src/Kernel_MultiConfigCoup.cpp#L541) |
| 检查点文件及缩短记录 | **缩短记录已实测，写入完整性为源码检查。** `:restart` 把程序生成的记录从 `[2,2]` 缩成 `[1,2]` 时，解析器只消费保留的元素，后续字段错位并报 EOF。周期二进制保存还直接截断正式文件，未确认所有写入和关闭成功。 | 读取时消费每个完整源字段，只复制所需前缀。写入同目录临时文件，检查后原子替换，保留上一份可读断点。[缩短记录](../../../../../src/nad/core/src/DataSet.cpp#L544) · [保存入口](../../../../../src/nad/core/src/DataSet.cpp#L777) · [最终写入](../../../../../src/nad/core/src/DataSet.cpp#L855) |
| 核函数组合及力策略 | **源码确认。** 向已经挂接的非根节点追加有记录规则的子节点，向上更新规则时反复取同一个父节点，可能无限循环。另有 `NAForcePolicy::NAF2` 计算完力后直接落入后一个 `BOSD/NAFSD` 分支，后续逻辑可改写已算的力。 | 修正父链遍历并测试挂接后插入记录器。给 `NAF2` 独立的一步解析测试，明确其分支边界。[父链更新](../../../../../src/nad/core/src/Kernel.cpp#L113) · [NAF2 赋值及分支末尾](../../../../../src/nad/kernels/src/Kernel_NAForce.cpp#L345) |
| 查找与外部视图的生命周期 | **查缺项会改变树已实测，其余为源码检查。** `haskey` 用下标运算插入空节点，路径遍历对中间节点做未经验证的类型转换，`help` 又会遍历并解引用。Python 的 NumPy 视图使用空清理函数的 capsule，它未持有张量所有者，源对象释放后视图可能悬空。 | 用只读查找统一验证叶子和子树，让对外视图持有底层张量。用正常的查询、帮助与视图生命周期做回归。[查找](../../../../../src/nad/core/src/DataSet.cpp#L327) · [帮助](../../../../../src/nad/core/src/DataSet.cpp#L389) · [NumPy 视图](../../../../../wrappers/python/pybind11/psnd_dataset.cc#L32) |

**涉及外来输入的安全边界。** 自有 `Model_QMInterface`、`Model_QMMMInterface` 把后端名和路径等参数拼成命令交给 `system()`。含空格的合法路径也会被 shell 分词。如果计算服务允许他人提交这些配置，提交者可影响在作业账号下执行的命令。宜用独立的程序路径和参数数组启动子进程，以文件 API 复制、重命名及重定向，并校验允许的后端。此项为调用链静态检查。[QM 调用](../../../../../src/nad/models/src/Model_QMInterface.cpp#L284) · [QM/MM 调用](../../../../../src/nad/models/src/Model_QMMMInterface.cpp#L210) · [OWASP 命令注入防护指南](https://cheatsheetseries.owasp.org/cheatsheets/OS_Command_Injection_Defense_Cheat_Sheet.html)

若接受外来记录配置或检查点，还有两处需防守。记录输出把配置的 `record.save` 与工作目录拼接后打开，未验证解析后的目标仍位于预期目录。二进制读取端根据文件头中的长度和轴数进行分配，未先核对文件剩余字节、尺寸乘积和容量上限，出错前还可能已部分更新活动数据集。修复时可约束输出位置，先完整校验快照到临时对象，再提交状态。这两项均为源码判断。[记录文件来源](../../../../../src/nad/kernels/src/Kernel_Recorder.cpp#L185) · [写文件](../../../../../src/nad/core/src/RuleSet.cpp#L63) · [二进制读取](../../../../../src/nad/core/src/DataSet.cpp#L877)

## 基线与工作树的差异

下表记录审查当时的两个版本。迁入 `src/nad/` 后已恢复左列的实现，右列保留作历史对照。现行限制见 [NAD 并行与轨迹状态](../../doc_design/overview.md#mpi-and-trajectory-state)。

审查期间 CLI、MPI、随机数及采样观测量的初始化有并行修改。基线的版本字符串仍可能出现在重新编译的二进制上。上面的基线算例使用事先留存、核对过符号的 GNU 二进制和共享库。另用含 MPI 与逐轨迹状态改动的工作树构建做过以下对照。

| 比较项 | 提交 `6dd5a32` 的结果 | 含对应修改的工作树构建 |
| --- | --- | --- |
| 系综求和与随机初态 | 3 条短 FMO 轨迹分给 2 个 MPI 进程，`mode=sum` 的一个非零帧仅为串行值的一半。不同进程各自处理的第一条轨迹有完全相同的初始 `x,p,c`。各进程合计后统一除以进程数，随机流也没有按全局轨迹号划分。 | 同一算例中，按全局编号比较的三条初始 `x,p,c` 和模型势矩阵逐项相同，串行与 MPI 的求和文件一致。总共 1 条轨迹用 2 个进程也能正常写汇总。[MPI 归约](../../../../../src/nad/cpprun/mpi_guard.cpp) · [当前随机流初始化](../../../../../src/nad/kernels/src/Kernel_Random.cpp) |
| 上一条轨迹的冻结状态传给下一条采样 | 固定步末尾的 `frozen=true` 留在进程复用的 `Status` 中。第二条 FMO 的初始坐标已经改变，势矩阵却沿用第一条末态。双轨迹 SpinBoson 对照也显示第二条的初始基对角化了上一条末态的矩阵。 | 串行及 MPI 入口改为逐轨迹创建 `Status`。同一 FMO 对照中，两种入口第二条初始势矩阵均随当前构型更新。[串行轨迹循环](../../../../../src/nad/cpprun/psinad.cpp#L81) · [MPI 轨迹循环](../../../../../src/nad/cpprun/psinad_mpi.cpp) · [模型对冻结的处理](../../../../../src/nad/models/src/Model_SystemBath.cpp#L205) |

工作树对采样观测量初始值的捕获时机另有修改，此处没有对该改动后的全部估计量作数值验收。提前停轨后的尾帧污染在已改动的工作树中仍能观察到，`psidyn_mpi` 对 `-load` 的覆盖也仍在。[采样节点](../../../../../src/nad/solvers/src/Sampling_Kernel.cpp#L26) · [估计量初始化](../../../../../src/nad/kernels/src/Kernel_Elec_Functions.cpp#L122) · [MPI 加载参数](../../../../../src/nad/cpprun/psidyn_mpi.cpp#L43)

## 已验证的基准与新方法验收

**可以保留作集成基准的是固定步 FMO 的续算。** 用原输入跑到 20 fs，从 `record-dump0-200.ds` 加 `:resume` 跑到 40 fs，再独立地从头跑到 40 fs。三帧历史扩展为五帧，输出与连续运行相比最大绝对差约为 `2 × 10⁻⁹`，通过仓库比较脚本的容差。这项对照验证了这一组参数、记录规则和步前文本快照。它本身检不出两次运行都犯的同一种物理或记录错误。[测试输入与运行方式](../../../../../tests/nad/resume_mode/fmo/run.sh#L15) · [比较程序](../../../../../tests/nad/resume_mode/fmo/check_record_prefix.py)

从仓库根目录可在新建的临时目录里独立运行这个对照，沿用现有 GNU 构建。

```bash
run_dir=$(mktemp -d)
case_dir=tests/nad/resume_mode/fmo
build/psinad -p "$case_dir/param_seed.json" -d "$run_dir/seed"
build/psidyn -p "$case_dir/param_resume_long.json" \
  -load="$run_dir/seed/record-dump0-200.ds:resume" -d "$run_dir/resume"
build/psinad -p "$case_dir/param_resume_long.json" -d "$run_dir/full"
python3 "$case_dir/check_record_prefix.py" \
  --prefix "$run_dir/seed/FMO_NAFTW1.dat" \
  --resumed "$run_dir/resume/FMO_NAFTW1.dat" \
  --full "$run_dir/full/FMO_NAFTW1.dat"
```

**仓库自带测试尚不能充当完整的物理验收。** GNU 与 oneAPI 已有完整日志均为 64 项中通过 37 项、失败 27 项，其中两项记为段错误。本次用保留的 GNU 二进制在独立目录重跑其中 62 项，通过 37 项、失败 25 项。另外两项沿用已有日志，名称为 `DataSet Information Retrieval` 和 `Einsum handles edge cases correctly`。失败中也有类型名和文本表示的期望差异，数量不能直接换算成动力学缺陷数。特别是 `test_Kernel_NAForce.cpp` 在审查基线是空文件。[单元测试构建](../../../../../tests/nad/unittest/CMakeLists.txt) · [求力测试文件](../../../../../tests/nad/unittest/test_Kernel_NAForce.cpp)

给负责实现的 agent 准备以下四类验收，最容易定位误差来自公式、装配还是输出。

1. **一个可手算的子步。** 对新力给定 `x,p,m,V,dV`、电子态和步长，给出预期 `f` 及一个动量半步。对电子传播给定常量双态哈密顿量，与独立计算的矩阵指数比较。如果改变了表象，再加一个随几何平滑变化的双态例，在同一固定基比较布居与相干。
2. **一个真正经过目标物理区域的短轨迹。** SAC 散射要检查入射位置、速度和是否穿越交叉区。调小一半时间步检查收敛。只有当方法本身要求时才检查能量、振幅范数、迹、幺正性等不变量。单轨迹映射估计量与最终系综布居应按各自定义比较。
3. **同一条轨迹的状态一致性。** 首帧的力与初态匹配，冻结末帧不改变状态。连续运行与断点续算逐帧对照 `t,x,p`、电子变量、活动态及观测量。宣称支持自适应时，再比较“拒绝一次后重试”和“从同一已接受态直接走小步”。传播涉及随机事件时，固定种子并检查事件序列。
4. **把单轨迹和系综分开验。** 独立保存两三条轨迹的原始分量，用简单循环求迹、均值或总和，与 Recorder 对照。支持 MPI 时让轨迹数不能被进程数整除，按全局轨迹号核对相同初态与结果。支持多构型时再用 `P>1` 做轴顺序和切片检查。

可以直接交给 agent 的任务描述如下。补上你的方程和模型后即可使用。

> 在本仓库实现我给定的动力学方程。先指出这组方程具体改变现有求力、电子传播、跃迁、采样或时间分裂的哪几步，并给出对应文件。列出每一步读取和写入的字段、轴顺序、单位、表象、执行时刻，以及初始态和观测量的定义。保留已有方法的默认行为，给新方法一个可由 JSON 选择的名字。用解析单步和短轨迹验证数值，给出误差与运行命令。对支持的自适应、续算或 MPI 路径分别做对照，对尚未支持的组合在输入阶段报出原因。
