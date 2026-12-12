# PSiQMD 第三阶段架构设计 —— Model、Solver、Control 与数据组织

## 一、设计目标与已确认的决策

这次 PIMD 迁移是一次重新设计基础架构的机会。我们可以保留 `opendf` 中经过验证的数值计算内核、物理定义和算法，同时重新设计它们之间的组织方式。

目前 PSiQMD 已经完成了程序入口、参数快照、MPI 通信域、轨迹分组和珠子分片。`model/` 和 `solver/` 仍然是空的，适合从基本的数据关系开始设计。

经过前面五轮讨论，已经确定以下 15 项设计决策。

| 类别 | 问题 | 已确认的选择 |
|---|---|---|
| 接口 | 原有 C++ 力场 | 允许重写外层接口，保留数值内核 |
| 接口 | 用户输入 | 重新设计输入格式 |
| 接口 | Python、C、Fortran 接口 | 允许重新设计 |
| Model | 体系读取与初始化 | 完全独立于 Model |
| Model | 物理职责 | 严格限制为单构型势能及导数 |
| Model | C++ 实现方式 | 普通类加函数绑定 |
| Solver | 算法组织 | 普通函数 |
| Control | 控制粒度 | 编排完整的算法更新 |
| Control | 用户可配置范围 | 选择预定义流程及其组件 |
| Data | 数据结构 | 按方法组合强类型结构体 |
| Data | 坐标表示 | 以传播坐标为准 |
| Data | 数组存储 | 连续数组加轻量视图 |
| MPI | 珠子并行 | 组根推进，组内分配势能计算 |
| RNG | 随机数归属 | 随全局轨迹编号 |
| Restart | 文件恢复 | 区分完整续算和初态导入 |

下面的方案以这些决策为基础。具体类型名、函数签名、目录细分和输入字段是本次提出的设计建议。

---

## 二、总体架构

### 2.1 原项目的主要问题

对照 `opendf`，原来的组织方式大致如下。

```text
Model
├── ForceField
│   └── BO_ForceField
│       └── NPTBO_ForceField
│           └── GibbsNPTForceField
│               ├── LJ_ForceField
│               ├── SG_ForceField
│               └── WaterFlexibleFF
│
└── Solver
    └── Traj_Solver
        └── PIMDCore_Solver
            ├── PIMDTraj_Solver
            │   └── PIMDCalcPara_Solver
            ├── NPTPIMD_Solver
            │   ├── NPTPIMDCalcPara_Solver
            │   └── NPTFlexPIMD_Solver
            └── MTPIMDCore_Solver
                ├── MTPIMD_Solver
                └── NPTMTPIMD_Solver
```

另外还有 `IMtmdModel`、`IGibbsForceField`、`IHighFrequencyReference`、`TrajectoryLifecycle` 等接口。

这里有四个根本问题。

1. **继承关系承载了太多独立的选择。** NVT、NPT 是系综的区别，PIMD、MT-PIMD 是演化方法的区别，CalcPara 是并行方式的区别。这些选择被组织成了同一棵继承树。
2. **算法和数据互相绑定。** 一个积分函数可以直接使用来自多个父类的成员变量，很难确定完成一次更新实际需要哪些数据。
3. **模型承担了过多体系管理工作。** 势能、质量、初始动量、晶胞、初态采样和推荐时间步长都集中在力场对象中。
4. **运行控制分散在具体算法中。** MPI、检查点、恢复、采样、文件输出经常需要由派生类重新实现。

之前的 `psiqmd-composition` 已经解决了部分问题，尤其是将积分器改成普通函数、将动力学数组独立出来。但其中水模型仍然通过多重继承提供九种接口，运行时也需要维护较多针对不同算法族的专用组装代码。

本次设计进一步减少这些依赖。

### 2.2 建议的职责划分

```mermaid
flowchart TD
    Input["Input<br/>读取并解析用户输入"]
    System["System<br/>体系、拓扑与物理参数"]
    Init["Initialization<br/>初态生成"]
    Control["Control<br/>采样流程与运行调度"]
    Solver["Solver<br/>完整演化算法"]
    Operator["Numerical Operations<br/>基础数值操作"]
    Action["Action<br/>采样势与路径作用量"]
    Evaluator["Evaluator<br/>势能求值调度"]
    Model["Model<br/>单构型势能及导数"]
    Data["Data<br/>轨迹状态与工作区"]
    Estimator["Estimator<br/>物理量估计"]
    IO["IO<br/>输出与恢复"]

    Input --> System
    Input --> Control
    System --> Init
    System --> Model
    Init --> Data
    Control --> Solver
    Control --> Estimator
    Control --> IO
    Solver --> Operator
    Solver --> Action
    Solver <--> Data
    Action --> Evaluator
    Evaluator --> Model
    Estimator --> Data
    Estimator --> Action
    IO --> Data
```

这里最重要的是五个相对独立的问题。

| 问题 | 负责模块 |
|---|---|
| 模拟的体系由什么组成 | System |
| 给定构型的势能是多少 | Model |
| 如何完成一次演化或采样更新 | Solver |
| 按什么顺序运行这些更新 | Control |
| 当前模拟处于什么状态 | Data |

其中 Evaluator、Action 和 Estimator 都可以实现为小型组件或一组函数，无须再设计对应的复杂基类。

### 2.3 判断设计是否成功的标准

今后增加一种功能时，希望达到以下效果。

| 新增功能 | 主要修改位置 | 原则上不用修改 |
|---|---|---|
| 新力场 | Model、参数读取、注册 | 积分器和控制流程 |
| 新积分器 | Solver | 力场和数据读取 |
| 新恒温算法 | Thermostat | Model 和 MPI |
| 新坐标变换 | Transform | Model |
| 新高阶路径作用量 | Action | 普通物理势能接口 |
| 新估计量 | Estimator、结果定义 | 积分器 |
| 新采样流程 | Control | 已有数值算法 |
| 新并行求值策略 | Evaluator、Parallel | 积分器公式 |
| 新输出格式 | IO | Model 和 Solver |

如果新增一种功能总是要求同时修改 Model、Solver、Control 和多个基类，就说明现有的职责划分需要重新检查。

---

## 三、Model 如何设计

### 3.1 从最基本的物理定义出发

根据你的选择，Model 的职责严格限制为给定一个物理构型，计算该构型对应的势能及所支持的导数。

对于一个给定的势能面，可以写成

$$ U=U(\mathbf{R},\mathbf{h};\boldsymbol{\theta}) $$

其中：

- $\mathbf{R}$ 是当前构型的坐标。
- $\mathbf{h}$ 是当前晶胞，孤立体系可以省略。
- $\boldsymbol{\theta}$ 是定义势能面的参数，包括原子类型、相互作用参数和必要的拓扑信息。

可能返回的物理量包括：

| 物理量 | 定义 | 数组形状 |
|---|---|---|
| 能量 | $U$ | 标量 |
| 梯度 | $\mathbf{g}=\nabla_{\mathbf R} U$ | `[D]` |
| Hessian | $\nabla_{\mathbf R}^2 U$ | `[D,D]` |
| 仿射应变导数 | $\partial U/\partial\boldsymbol{\epsilon}$ | `[d,d]` |
| 显式晶胞导数 | $\partial U/\partial\mathbf h$ | `[d,d]` |

这里 $D$ 是单个构型的坐标自由度数，$d$ 是空间维数。

梯度沿用原项目的正号约定。机械力为 $\mathbf F=-\mathbf g$，负号在使用力的算法中处理。两类晶胞导数分别定义，不能仅凭数组形状相同就混用。

Model 无需知道当前计算是 MD、PIMD、NVT、NPT 还是 Gibbs。

例如，同一个 LJ 势能函数可以被以下计算调用。

```text
Classical MD ───────────┐
                        │
NVT PIMD ───────────────┤
                        │
NPT PIMD ───────────────┼──> LJ potential
                        │
Gibbs 中的整盒求值 ──────┤
                        │
有限差分辅助求值 ────────┘
```

### 3.2 Model 可以保存哪些数据

这里需要特别区分**物理势能对象的内部数据**和**模拟轨迹的动力学状态**。

| 数据 | Model 是否持有 |
|---|---|
| LJ 的 $\epsilon$、$\sigma$ | 是 |
| 分子力场的键、角、二面角参数 | 是，或只读引用 |
| 原子电荷、类型、排除关系 | 是，或只读引用 |
| 邻居表 | 是 |
| Ewald、PME 工作区 | 是 |
| 神经网络权重 | 是 |
| 外部势能库的运行句柄 | 是 |
| 当前轨迹的坐标 | 否 |
| 当前轨迹的动量 | 否 |
| 当前积分使用的质量 | 否 |
| 当前动力学晶胞 | 否 |
| 当前温度和压浴状态 | 否 |
| 当前采样步数 | 否 |
| 轨迹输出及检查点文件 | 否 |

Model 可以是一个具有内部资源的普通 C++ 类。例如使用 PME 的模型需要保存网格、FFT 计划及其他计算资源。

这些资源由模型自行管理。只要某种内部状态会改变后续的科学结果，就必须在恢复契约中单独说明，不能直接将它当作可随时丢弃的缓存。

### 3.3 建议的统一接口

C++17 中可以先定义一套简单的只读和可写数组视图。

```cpp
using Real = double;

using ConstView = ArrayView<const Real>;
using View      = ArrayView<Real>;
```

构型输入如下。

```cpp
struct ConfigurationView {
    ConstView position;
    ConstView cell;
};
```

结果缓冲区如下。

```cpp
struct PotentialResult {
    Real& energy;

    View gradient;
    View hessian;

    View virial;
    View cell_derivative;
};
```

再定义模型可以提供的物理量及适用范围。

```cpp
struct PotentialCapabilities {
    int max_derivative_order;

    bool explicit_cell;
    bool virial;
    bool cell_derivative;
};
```

一个普通的力场可以直接写成：

```cpp
class PotentialA {
public:
    explicit PotentialA(const PotentialAParameters& parameters);

    PotentialCapabilities capabilities() const;

    void evaluate(
        const ConfigurationView& input,
        PotentialResult output
    );

private:
    PotentialAParameters parameters_;
    PotentialAWorkspace workspace_;
};
```

另一个模型可以完全独立。

```cpp
class PotentialB {
public:
    explicit PotentialB(const PotentialBParameters& parameters);

    PotentialCapabilities capabilities() const;

    void evaluate(
        const ConfigurationView& input,
        PotentialResult output
    );

private:
    PotentialBParameters parameters_;
    Backend backend_;
};
```

两个具体类没有继承关系，也不要求它们内部采用相同的存储方式。

统一约定为：

- 输入视图只读。
- Model 覆盖写入本次请求的结果。
- 空的可选输出视图表示未请求该物理量。
- Model 不持有调用者传入的数组视图。
- 参数和静态维度在构造阶段检查。
- 运行时变化的晶胞、构型及拓扑条件在实际求值时检查。
- 求值失败后，调用者不得使用部分写入的结果。

### 3.4 如何实现无继承的动态选择

由于用户会在输入中选择力场，必须保留运行时选择具体实现的能力。

建议采用**普通类加函数绑定**。模型注册表只负责创建具体模型并绑定它的求值函数。

概念接口可以写成：

```cpp
using EvaluateFunction = std::function<void(
    const ConfigurationView&,
    PotentialResult
)>;

struct Potential {
    PotentialCapabilities capabilities;
    EvaluateFunction evaluate;
};
```

构造时，将具体类的成员函数绑定到统一的调用方式。绑定对象必须明确拥有具体模型，或借用一个整个运行期间都有效的模型对象。

于是上层只需要：

```cpp
potential.evaluate(configuration, result);
```

内部是 LJ、GeneralFF、水模型还是外部势能引擎，上层算法均无需关心。

这里建议将动态分派限制在一次完整求值的边界。原子对循环、键角计算、邻居表遍历等热点仍然可以调用普通函数、模板函数和向量化内核。

若后续性能测试表明 `std::function` 对简单解析势的开销显著，可以在保持调用契约的前提下，将内部实现改为轻量的函数指针绑定。

### 3.5 为什么还需要 Evaluator

Model 的单构型接口解决了物理定义统一的问题，但 PIMD 在实际运行中经常需要计算多个构型。

因此在 Model 之上引入一个独立的求值组件 `Evaluator`。

| Model | Evaluator |
|---|---|
| 计算单个构型 | 调度一组构型 |
| 处理具体力场公式 | 处理逐构型、批量及并行执行 |
| 使用给定的坐标和晶胞 | 负责组织坐标和结果缓冲区 |
| 管理后端及私有缓存 | 管理轨迹、盒子和珠子的求值身份 |
| 不依赖 MPI | 可以调用 MPI |

```cpp
evaluator.evaluate(configurations, results);
```

它可以有三种执行方式。

```text
Evaluator
│
├── Local
│   └── 逐构型调用 Model
│
├── Batch
│   └── 调用后端提供的批量计算优化
│
└── Distributed
    └── 分配珠子、计算局部结果、汇总
```

批量计算在物理上仍然表示多个相互独立的构型。专用批量后端通过可选绑定接入，普通 Model 无需实现批量接口。

固定批大小、后端是否支持独立进程求值等限制，在构造 Evaluator 时验证。不能为了满足布局自动更换力场或者忽略不完整的批次。

### 3.6 如何处理超出普通 Model 的方法

这是本次设计与旧项目区别最大的一处。

你已经选择将 Model 严格限制为单构型势。以下特殊需求分别归入独立组件。

| 需求 | 建议归属 |
|---|---|
| 普通物理势能与梯度 | `model` |
| 原子对作用、周期几何、共享静电内核 | 独立的相互作用数值内核 |
| Gibbs 局域能 | 专用局域相互作用计算 |
| CFCMC 分数分子耦合 | 专用耦合势计算 |
| NCMC 中间耦合面 | 耦合势组件及对应演化算法 |
| MTMD 所需拓扑、键和角信息 | System |
| 质量张量及其几何导数 | Solver 的质量张量组件 |
| Suzuki–Chin 修正 | Action |
| Nested Reference | Action，组合多个单构型势 |
| Pair-product | 专用路径作用量 |
| Umbrella 偏置 | Bias |
| 偶极矩、极化率 | 独立的物理量求值组件 |

例如，LJ 的普通求值、局域能和分数耦合可以复用相同的参数和原子对计算内核。

```text
                LJ parameters
                      │
                LJ pair kernels
                 /     |      \
                /      |       \
       Ordinary    Local      Fractional
       potential   energy     interaction
           │          │            │
         Model      Gibbs      CFCMC/NCMC
```

普通 Model 无须为 Gibbs 提供几十个虚函数。不同组件通过共享只读参数和数值内核保持物理定义的一致性。

---

## 四、System 与 Initialization 如何独立

### 4.1 为什么需要单独的 System

原项目中有些体系信息是通过 Model 获得的，例如：

```cpp
pForceField->get_N();
pForceField->get_Ndim();
pForceField->get_boxT(...);
pForceField->ForceField_init(...);
```

米制单位转换、初始速度、分子组成、当前盒子和势能参数也可能来自同一个对象。

这会导致 Solver 必须先拿到具体的 Model，才能确定自己应该分配多少数据。

新架构应首先建立体系定义。

```cpp
struct System {
    int dimension;
    int coordinate_count;

    Array physical_mass;

    AtomTypes atom_types;
    Topology topology;
};
```

固定拓扑时，System 在模拟期间只读。

对于 Gibbs 一类可变粒子数体系，System 保存物种定义及不随交换改变的物理资料。每个盒子中当前有哪些分子、它们的顺序与粒子数，则属于动态状态。

### 4.2 独立读取体系和势能参数

不同输入来源可使用不同的读取器。

```text
AMBER reader ───────┐
GROMACS reader ─────┤
XYZ reader ─────────┼──> System
JSON reader ────────┤    InitialConfiguration
其他输入来源 ────────┘    PotentialParameters
```

以 GeneralFF 为例：

```text
prmtop + inpcrd
        │
        ▼
   AMBER Reader
        │
        ├── System
        │   ├── 原子与分子组成
        │   ├── 质量
        │   └── 拓扑
        │
        ├── InitialConfiguration
        │   ├── 初始坐标
        │   └── 初始晶胞
        │
        └── GeneralFFParameters
            ├── 电荷、LJ 参数
            ├── 键、角、二面角参数
            └── 排除及缩放规则
```

随后使用解析完成的数据构造 Model。

```cpp
auto input = read_system(system_options);

auto model = make_potential(
    input.system,
    input.potential_parameters
);
```

模型自身不读取 `prmtop`、`inpcrd` 或其他体系文件。

不同组件使用相同的静态拓扑时，通过只读引用共享数据，避免复制多份完整拓扑。

### 4.3 初态作为独立算法

初态生成也应当具有组合能力。

| 初始化任务 | 示例 |
|---|---|
| 初始构型 | 文件、晶格、解析模型参考位置 |
| 坐标抽样 | 经典分布、Wigner 抽样、指定分布 |
| 环聚合物初始化 | 同构型复制、独立珠子抽样、指定路径 |
| 动量初始化 | 指定动量、热分布抽样 |
| 扩展自由度 | 热浴、活塞、其他辅助变量 |
| 文件导入 | 从已有构型或保存的动力学状态初始化 |

可以采用如下调用关系：

```cpp
initialize_positions(system, initial, state, rng);
initialize_momenta(system, parameters, state, rng);
initialize_extended_state(parameters, state, rng);
```

具体方法决定是否需要这些操作以及调用顺序。

这样，使用相同的具体力场时，用户可以选择不同的初态生成方法。初态算法也能独立测试。

---

## 五、数据组织

这是整个架构中最值得优先实现和验证的部分。

### 5.1 按生命周期划分数据

建议首先将模拟中的数据分成以下八类。

| 类型 | 保存内容 | 是否随步演化 | 是否进入完整续算 |
|---|---|---|---|
| `System` | 体系与物理定义 | 通常不变 | 验证兼容性 |
| `Parameters` | 方法参数、常量、系数 | 不变 | 验证兼容性 |
| `State` | 当前动力学状态 | 是 | 是 |
| `ForceFrame` | 当前传播依赖的势能及梯度 | 是 | 依赖方法 |
| `Workspace` | 数值计算临时数组 | 临时覆盖 | 通常否 |
| `RunState` | 步数、随机流、运行进度 | 是 | 是 |
| `Statistics` | 累积估计量、偏置历史 | 是 | 按续算语义保存 |
| `Sample` | 已计算的单次观测结果 | 每次生成 | 由输出管理 |

这样做有一个重要的好处。看到某个新变量时，可以先确定它的生命周期与物理含义，再决定放在哪里。

例如：

- 邻居表属于 Model 的私有计算数据。
- 当前活塞动量属于 State。
- NHC 链坐标和动量属于 State。
- 坐标变换所需的临时矩阵属于 Workspace。
- 简正模变换系数属于只读 Parameters。
- 即时压力可以属于一次 Sample。
- 下一积分子步必须使用的压力则属于传播状态或 ForceFrame。
- MC 接受次数属于 Statistics。
- Wang–Landau 等自适应偏置中影响后续演化的历史属于方法状态。

### 5.2 采用连续数组和轻量视图

建议使用标准容器管理存储。

```cpp
using Array = std::vector<Real>;
```

提供明确的视图类型。

```cpp
template<class T>
struct ArrayView {
    T* data;
    std::size_t size;
};
```

二维数组可以增加形状信息。

```cpp
template<class T>
struct MatrixView {
    T* data;
    std::size_t rows;
    std::size_t cols;
};
```

实际实现中补充必要的元素访问、子视图及尺寸检查。C++17 下可以自行维护这一小部分视图功能。

数组的所有权和使用权据此分开。

```cpp
Array position(B * D);
```

轨迹对象负责保存 `position`，算法只获得当前需要的数据。

```cpp
auto bead = bead_view(position, bead_index, D);

potential.evaluate(
    {bead, cell},
    result
);
```

需要进行矩阵运算时，在数值函数内部映射为 Eigen 或其他线性代数库所需的矩阵视图。

这样设计也便于将连续数组传给 MPI、Fortran、Python 及 HDF5。

### 5.3 普通 MD 的数据

经典 MD 可以从最简单的相空间结构开始。

```cpp
struct ParticleState {
    Array position;
    Array momentum;
};
```

对应的数据布局为：

| 数组 | 形状 |
|---|---|
| `position` | `[D]` |
| `momentum` | `[D]` |
| `physical_mass` | `[D]` |
| `gradient` | `[D]` |

质量从 System 取得。梯度由独立的力计算结果对象持有。

NVE 计算无须分配任何热浴变量。

需要恒温器时，另外组合相应的热浴状态。

```cpp
struct NVTMDState {
    ParticleState particles;
    ThermostatState thermostat;
};
```

### 5.4 普通 PIMD 的数据

对于闭合路径，设：

- $B=N_{\mathrm{bead}}$，珠子数。
- $D=N_{\mathrm{dof}}$，单珠自由度数。
- $d$，空间维数。

根据你选择的坐标管理方式，以实际传播坐标和对应的共轭动量作为动力学主状态。

```cpp
struct RingPolymerState {
    Array q;
    Array p;
};
```

这里 `q` 和 `p` 的表示由具体方法确定。

| 坐标表示 | `q` 的含义 | `p` 的含义 |
|---|---|---|
| Primitive | 实空间珠子坐标 | 对应共轭动量 |
| Staging | Staging 坐标 | 对应共轭动量 |
| Normal Mode | 简正模坐标 | 对应共轭动量 |

变换系数和固定采样质量独立保存。

```cpp
struct RingPolymerParameters {
    int nbead;
    int ndof;

    Array sampling_mass;
    Array spring_coefficients;
    Array transform_coefficients;
};
```

如果 MT-PIMD 中的质量张量依赖构型，则固定参数与当前质量张量分开管理。当前质量张量及其分解结果按实际可重建性归入状态或缓存。

### 5.5 单独保存 ForceFrame

在 PIMD 中，我建议明确引入一个独立的 `ForceFrame`，表示某次势能及传播梯度计算的结果。

```cpp
struct PhysicalFrame {
    Array position;

    Array energy;
    Array gradient;
};
```

```cpp
struct PropagationFrame {
    Array sampling_gradient;
    Array integration_gradient;
};
```

对应的数组如下。

| 数组 | 形状 | 含义 |
|---|---|---|
| `q` | `[B,D]` | 当前传播坐标 |
| `p` | `[B,D]` | 当前传播动量 |
| `position` | `[B,D]` | 实空间珠子坐标 |
| `energy` | `[B]` | 未加权物理势能 |
| `gradient` | `[B,D]` | 原始物理梯度 |
| `sampling_gradient` | `[B,D]` | 包含采样修正的实空间梯度 |
| `integration_gradient` | `[B,D]` | 转换到传播坐标的梯度 |

数据流如下。

```mermaid
flowchart LR
    Q["传播坐标 q"] --> R["实空间坐标 R"]
    R --> V["Model 求值"]
    V --> U["物理势能 U"]
    V --> G["原始物理梯度"]
    G --> A["作用量修正"]
    A --> B["偏置修正"]
    B --> T["梯度坐标变换"]
    T --> K["传播梯度"]
    K --> P["动量更新"]
    U --> E["Estimator"]
    G --> E
```

这个区分对于高阶 PIMD、偏置采样、MT-PIMD 和压力估计量非常重要。

例如，Suzuki–Chin 修正改变了采样使用的梯度，但某些估计量仍然需要原始物理梯度。丢失原始梯度会导致错误的估计量，或者需要额外调用一次力场。

对于普通无偏置的低阶方法，可以在证明物理含义和生命周期相同后复用缓冲区，减少内存占用。

### 5.6 坐标和梯度的有效性

需要明确谁可以更新哪些数据。

| 操作 | 直接修改 | 需要刷新或失效 |
|---|---|---|
| 动量更新 | `p` | 依赖动量的观测量 |
| 坐标更新 | `q` | 实空间坐标、相关梯度 |
| 坐标变换 | 实空间坐标 | 对应构型的旧求值结果 |
| 晶胞更新 | `cell` | 依赖晶胞的势能求值结果 |
| 势能求值 | 物理势能、梯度 | 传播梯度 |
| 采样修正 | 采样梯度 | 变换后的传播梯度 |
| MC 接受 | 相关体系状态 | 相关布局、视图、缓存及梯度 |
| MC 拒绝 | 方法规定的统计与随机流 | 丢弃试探结果 |
| 完整恢复 | 保存的状态与进度 | 所有旧借用视图及不可沿用的缓存 |

不建议在基础数组的每次读取时自动求值或自动变换。数值操作应当显式调用刷新函数，使积分器的求值点能够直接从代码中读出来。

同时保留积分子步产生的缓存语义。当下一步理论上需要使用某个中间阶段的梯度时，不能自行用末态构型重新计算来替换它。

### 5.7 NPT、MT-PIMD 和 Gibbs 的扩展方式

NPT 只增加晶胞和控压相关数据。

```cpp
struct CellState {
    Array cell;
};

struct BarostatState {
    Array momentum;
    Array auxiliary;
};
```

在数据组合层面：

```cpp
struct NPTPIMDState {
    RingPolymerState polymer;

    CellState cell;
    ThermostatState thermostat;
    BarostatState barostat;
};
```

MT-PIMD 则另外使用质量张量相关数据。

```cpp
struct MassTensorData {
    Array tensor;
    Array factorization;
    Array derivatives;
};
```

Gibbs 中，每个盒子独立拥有自己的粒子布局、坐标和晶胞。

```cpp
struct GibbsBoxState {
    Population population;

    RingPolymerState polymer;
    CellState cell;
};
```

```cpp
struct GibbsState {
    std::array<GibbsBoxState, 2> boxes;

    ExchangeState exchange;
    BarostatState barostat;
};
```

经典 Gibbs 对应的盒子可以组合 `ParticleState`，避免分配环聚合物数组。

这里强调两个原则。

第一，共用的数据块尽量复用，例如热浴、晶胞、粒子相空间。

第二，具有不同物理含义的数据独立定义。即使两个数组目前形状完全相同，也不依赖同一个名称表达不同的物理量。

### 5.8 MC 的试探态与接受态

对于未来的 Gibbs、CFCMC 和 NCMC，建议从一开始区分：

```text
Accepted State
    │
    ├── 生成试探构型
    ▼
Trial State
    │
    ├── 计算试探势能
    ├── 计算接受概率
    │
    ├── Accept ──> 提交新的耦合状态
    │
    └── Reject ──> 丢弃试探结果
```

试探态可以通过独立缓冲区、局部增量或专用试探对象实现，不要求每次试探复制完整的所有轨迹数据。

接受后需要同时更新相关的粒子布局、坐标、质量、模型求值准备数据和梯度有效性。拒绝后保留已接受状态及方法规定的随机消耗。

物理拒绝和计算失败必须分别表示。一次求值失败不能当成正常的 MC 拒绝。

---

## 六、Solver 如何组织各种演化算法

### 6.1 将算法分成三个层次

我建议 Solver 内部采用三个层次的普通函数。

```text
第一层    基础数值操作
          ├── 坐标更新
          ├── 动量更新
          ├── 热浴更新
          ├── 弹簧传播
          ├── 坐标变换
          └── 晶胞更新

第二层    完整演化算法
          ├── BAOAB
          ├── BCOCB
          ├── OBABO
          ├── NPT 分裂算法
          ├── MC 试探
          └── NCMC 协议

第三层    方法组装
          ├── 选择表示
          ├── 选择作用量
          ├── 选择积分器
          ├── 选择热浴和压浴
          └── 校验组合
```

第三层在准备阶段完成，实际演化主要调用前两层。

### 6.2 基础操作只接收必要数据

最简单的动量更新可以写成：

```cpp
void kick(
    View momentum,
    ConstView gradient,
    Real dt
);
```

坐标更新可以写成：

```cpp
void drift(
    View position,
    ConstView momentum,
    ConstView inverse_mass,
    Real dt
);
```

恒温器可以写成：

```cpp
void thermostat_step(
    const ThermostatParameters& parameters,
    ThermostatState& state,
    View momentum,
    ConstView mass,
    RandomEngine& rng,
    Real dt
);
```

坐标变换可以写成：

```cpp
void to_cartesian(
    const TransformParameters& parameters,
    ConstView q,
    View position,
    TransformWorkspace& work
);
```

每个函数通过参数明确表达读写范围。

一个简单的 `kick()` 没有理由接收整个模拟对象，也无需知道当前轨迹编号和力场类型。

### 6.3 完整的积分器保留明确的算法顺序

以原项目普通 PIMD 的 BAOAB 为例，采用示意接口可以写成：

```cpp
void baoab_step(
    const PIMDParameters& parameters,
    PIMDState& state,
    PIMDWorkspace& work,
    ForceUpdate& refresh,
    RandomEngine& rng,
    const StepInfo& step
) {
    const Real dt = parameters.dt;
    const Real half_dt = 0.5 * dt;

    kick(state, half_dt);
    spring_kick(parameters, state, half_dt);

    drift(parameters, state, half_dt);

    if (thermostat_due(parameters, step)) {
        apply_thermostat(parameters, state, rng, dt);
    }

    drift(parameters, state, half_dt);

    refresh(state, work, step);

    kick(state, half_dt);
    spring_kick(parameters, state, half_dt);
}
```

同样的组件可以组织成 BCOCB。

```cpp
void bcocb_step(...) {
    kick(state, half_dt);

    cayley_half_step(parameters, state, work, dt);

    if (thermostat_due(parameters, step)) {
        apply_thermostat(parameters, state, rng, dt);
    }

    cayley_half_step(parameters, state, work, dt);

    refresh(state, work, step);

    kick(state, half_dt);
}
```

以上是接口与调用顺序示意，不构成已经实现的积分器。Cayley 半步等具体数学定义仍按对应方法的独立推导和测试确定。

这种组织方式使研究人员打开一个积分器文件，就可以看到整个算法的分裂顺序、系数和求值点。

### 6.4 引入独立的 Action

在 PIMD 中，物理势能和实际用于采样的有效势之间可能存在重要区别。

如果将所有修正直接放到 Model 中，势能对象就必须了解珠子数、路径表示、离散阶数、偏置和估计量。

因此建议在 Solver 内部单独组织 `action/`。

```text
solver/action/
├── ordinary
├── high_order
├── nested_reference
└── pair_product
```

例如普通路径作用量的梯度计算包含：

```text
传播坐标转为实空间坐标
        ↓
计算逐珠物理势能和梯度
        ↓
应用所选作用量修正
        ↓
加入偏置贡献
        ↓
变换为传播坐标下的梯度
```

弹簧贡献根据所选积分算法独立处理，避免重复加入。

高阶作用量可能需要多次辅助求值。辅助求值使用独立工作区，不能覆盖当前传播依赖的原始梯度。

Pair-product 尤其能说明这个组件的必要性。原项目中，一个珠子的梯度依赖两侧相邻路径段。它不能由互相独立的单珠势能调用直接表达，但仍可复用普通 PIMD 的部分自由环聚合物传播算法。

通过统一的 `ForceUpdate` 调用边界，积分器可以在规定的位置请求更新传播梯度，由准备阶段选好的作用量计算完成具体操作。

### 6.5 算法的动态选择

方法选择在输入解析和准备阶段完成。

```cpp
auto advance = select_integrator(parameters);
auto refresh = select_force_update(parameters);
auto estimate = select_estimator(parameters);
```

热循环中直接调用已经绑定的算法。

```cpp
advance(parameters, state, work, refresh, rng, step);
```

不同算法族可以保留各自的函数签名。例如 MD、PIMD、Gibbs 分别使用自己的强类型状态和工作区。

避免为了让所有算法共享同一个函数指针类型，而重新引入包含全部数组、参数和服务的 `SolverContext`。

---

## 七、Control 如何负责采样流程

### 7.1 Control 的职责

Control 管理模拟运行的时间顺序。

- 轨迹与批次循环。
- 初始化和恢复方式。
- 完整的 MD、PIMD 和 MC 更新。
- 采样、检查、输出与检查点的时机。
- 错误传播及按照方法规定执行的恢复。
- 结束当前轨迹并准备下一条轨迹。

积分器内部的分裂顺序、接受率公式、坐标变换公式和热浴算法由 Solver 负责。

### 7.2 使用少量明确的采样流程

首批只需要考虑两种控制流程的接口。

#### A. 普通时间推进

适用于经典 MD、普通 PIMD、NPT PIMD 和大部分 MT-PIMD。

```cpp
prepare_trajectory();

if (needs_initial_evaluation()) {
    refresh_gradient();
}

if (needs_initial_sample()) {
    sample_and_record();
}

while (has_next_step()) {
    advance_one_step();

    if (check_due()) {
        check_state();
    }

    commit_step();

    if (sample_due()) {
        sample_and_record();
    }

    if (checkpoint_due()) {
        save_checkpoint();
    }
}

finish_trajectory();
```

对于完整续算，初始求值与初始采样是否执行取决于保存的阶段和输出进度。

#### B. MD 与 MC 混合采样

适用于 Gibbs、CFCMC 等方法。

```cpp
prepare_trajectory();

while (has_next_block()) {
    advance_md_block();

    if (check_due()) {
        check_state();
    }

    if (sample_due()) {
        sample_and_record();
    }

    if (exchange_due()) {
        attempt_exchange();
    }

    if (checkpoint_due()) {
        save_checkpoint();
    }
}

finish_trajectory();
```

原项目 Gibbs PIMD 的实际顺序是执行一段 MD，按需检查和采样，完整 MD 块结束后执行交换，随后按需保存检查点。最后一个不足指定长度的 MD 块跳过交换。

这个时序应由 Gibbs 控制流程直接表达。

### 7.3 Control 与 Solver 的具体分工

| 操作 | Control | Solver |
|---|---|---|
| 运行 10000 步 | 决定次数 | 完成每一步 |
| 每 10 步采样 | 决定时刻 | 提供估计所需数值操作 |
| BAOAB 分裂 | 调用完整一步 | 决定子步顺序 |
| 每 20 步尝试交换 | 决定时刻与次数 | 生成试探、计算接受率、提交或拒绝 |
| NCMC 试探 | 调用一次完整试探 | 执行内部非平衡协议 |
| 写检查点 | 决定时刻 | 提供方法需要保存的状态定义 |
| 发生数值错误 | 决定终止或按规则恢复 | 返回有明确含义的失败结果 |

不需要在每一个 Solver 中重新实现 `run()`、`run_parallel()`、`init()`、`final()` 和 `sampler()` 等大型生命周期接口。

### 7.4 Control 自身也要保持简单

我建议避免形成一个包含所有方法的巨大 `Control` 类。

更合适的结构是：

```text
control/
├── setup
├── trajectory
├── md_sampling
├── md_mc_sampling
├── schedule
└── recovery
```

其中 `md_sampling` 和 `md_mc_sampling` 可以直接是普通函数。各自调用当前方法绑定好的完整更新、估计量和保存操作。

共享调度工具只负责通用的步数、采样间隔、轨迹进度等逻辑。

---

## 八、如何组织不同方法之间的兼容性

### 8.1 在构造阶段检查组合

没有必要为每一种力场和求解器组合编写专门的类型。

可以将兼容性拆成以下几类条件。

| 条件 | 相关信息 |
|---|---|
| 体系 | 自由度、空间维数、拓扑、物种 |
| 势能 | 导数阶数、晶胞支持、边界条件 |
| 作用量 | 所需求值操作、路径结构和辅助数据 |
| 动力学 | 坐标表示、质量形式、恒温及控压方法 |
| 采样流程 | 单步、分块、试探态及统计需求 |
| 并行策略 | 独立构型求值、批量限制、后端资源 |
| 输出与恢复 | 方法状态、可恢复性、估计量需求 |

构造阶段完成以下过程：

```text
读取用户输入
      ↓
读取体系与势能参数
      ↓
选择物理模型
      ↓
选择作用量、演化算法和采样流程
      ↓
汇总所需的物理量与数据
      ↓
检查支持范围
      ↓
分配状态和工作区
      ↓
绑定实际调用函数
```

科学条件不满足时，在开始轨迹前明确报错。

### 8.2 以几个实际组合为例

| 组合 | 需要检查的条件 |
|---|---|
| 一维势 + NVT PIMD | 梯度、单自由度表示、所选积分器适用性 |
| 小分子势 + 高阶 PIMD | 作用量需要的导数或辅助求值能力 |
| SG + NPT PIMD | 周期边界、当前晶胞、压力所需导数 |
| GeneralFF + MT-PIMD | 分子拓扑、所选质量张量需要的结构参数 |
| 水模型 + Gibbs | 可变粒子布局、整盒与交换所需的相互作用计算 |
| CFCMC + 静电后端 | 分数耦合及所请求的耦合参数导数 |
| Pair-product + PIMD | 专用路径作用量、系数表、质量与几何条件 |
| Python 势 + 珠子并行 | 后端是否支持多实例及独立进程求值 |

这些组合用于检验架构表达能力，不代表它们已经在 PSiQMD 中实现或验证。

### 8.3 新增一种力场的理想工作量

将来添加一个只支持普通势能和梯度的模型，目标是只完成以下工作。

1. 定义模型参数及对应的输入读取。
2. 编写单构型势能求值函数。
3. 声明支持的导数、边界和几何条件。
4. 注册模型名称与创建函数。
5. 增加能量、梯度、输入和不兼容组合测试。

不需要修改 PIMD 积分器、NVT 控制流程或 MPI 调度。

### 8.4 新增一种积分器的理想工作量

1. 编写普通的完整积分函数。
2. 复用现有基础数值操作。
3. 声明适用的表示、作用量和必要状态。
4. 注册积分器名称。
5. 增加子步顺序、单步数值、守恒量或分布测试。

不需要新增按力场或并行模式区分的派生类。

---

## 九、MPI、随机流与重启

### 9.1 组根持有完整状态

沿用当前 PSiQMD 的 `TrajectoryGroups`、`BeadPartition` 以及四种并行布局。

假设有 8 个 MPI 进程，每条轨迹使用 4 个进程，每条轨迹有 10 个珠子。

```text
WORLD
│
├── Trajectory Group 0
│   ├── rank 0  Leader     beads 0,1,2
│   ├── rank 1  Worker     beads 3,4,5
│   ├── rank 2  Worker     beads 6,7
│   └── rank 3  Worker     beads 8,9
│
└── Trajectory Group 1
    ├── rank 4  Leader     beads 0,1,2
    ├── rank 5  Worker     beads 3,4,5
    ├── rank 6  Worker     beads 6,7
    └── rank 7  Worker     beads 8,9
```

每个进程分别持有的数据如下。

| 数据 | Leader | Worker |
|---|---|---|
| 体系静态定义 | 有 | 有，按求值需求提供 |
| Model 实例 | 有 | 有 |
| 全部珠子传播坐标 | 有 | 无 |
| 全部珠子动量 | 有 | 无 |
| 完整热浴与活塞状态 | 有 | 无 |
| 轨迹随机流 | 有 | 无 |
| 完整物理梯度 | 有 | 无 |
| 分配到的珠子坐标 | 有 | 有 |
| 局部求值缓冲区 | 有 | 有 |
| 估计量累计数据 | 有 | 无 |
| 输出和检查点管理 | 有 | 无 |

### 9.2 一次势能求值的通信流程

```mermaid
sequenceDiagram
    participant S as Solver
    participant R as 组根 Evaluator
    participant W as 工作进程
    participant M as 各进程本地 Model

    S->>R: 请求一组构型的势能和梯度
    R->>W: 广播求值请求与必要几何信息
    R->>W: Scatterv 分发坐标
    R->>M: 计算组根分片
    W->>M: 计算工作进程分片
    M-->>R: 组根局部结果
    M-->>W: 工作进程局部结果
    R->>W: 集合操作协调求值状态
    W-->>R: Gatherv 汇总结果
    R-->>S: 返回本次求值结果
```

组根运行完整的采样流程，Worker 运行独立的求值服务循环。

初始求值、积分中的求值、有限差分探测及估计量辅助求值都可以通过同一套基本机制完成。

需要处理以下边界：

- 没有分到珠子的进程仍然参与集合通信。
- 其他轨迹组可以处于不同的积分阶段。
- 各组内部的势能求值不使用 WORLD 集合操作。
- 一个进程计算失败后，先协调组内状态，再决定是否收集结果。
- 组根异常退出当前轨迹时，通知仍在等待任务的 Worker 结束服务。
- 尾批空闲组继续参加规定的全局状态协调。

计算密集的全局坐标变换仍然由组根承担。这是当前明确采用的设计取舍。将来根据实际测量结果，可以继续扩展分布式变换和求值策略。

### 9.3 随机数管理

每条轨迹显式拥有自己的随机数引擎。

```cpp
struct RunState {
    std::uint64_t trajectory_id;
    std::uint64_t next_step;

    RandomEngine rng;
};
```

初始随机流由运行种子和全局轨迹编号决定。

```cpp
auto rng = make_random_engine(
    run_seed,
    global_trajectory_id
);
```

可以参考 `opendf` 中已有的 `trajectory_seeded_engine`，其输入与进程编号无关。

随机数通过函数参数显式传入。

```cpp
initialize_momenta(..., rng);
apply_thermostat(..., rng);
attempt_exchange(..., rng);
```

因此改变 MPI 进程数、每组进程数或轨迹批次，不会改变随机流所属的轨迹。

这里承诺的是随机流的归属和规定顺序。浮点归约、数值分支等因素仍可能导致不同布局下轨迹逐渐产生差异，不能仅凭播种方式承诺全部浮点输出逐位一致。

### 9.4 两种独立的文件恢复语义

| 内容 | 完整续算 | 导入初态 |
|---|---|---|
| 位置 | 恢复 | 按指定内容导入 |
| 动量 | 恢复 | 导入或重新抽样 |
| 晶胞 | 恢复 | 按指定内容导入 |
| 传播表示 | 保留 | 按新方法构建 |
| 活塞与热浴变量 | 恢复 | 按新段初始化 |
| 随机引擎及缓存随机数 | 恢复 | 按新运行规则初始化 |
| 步数 | 接续 | 重新开始 |
| 估计量历史 | 按原统计契约恢复 | 重新开始 |
| 输出进度 | 接续且防止重复 | 新段独立记录 |
| 必要的传播梯度和缓存 | 恢复对应阶段 | 按新状态计算 |

完整续算和初态导入分别提供入口。完整续算所需字段不完整时明确报错。

此外，内存中的故障恢复、文件续算和正常 MC 拒绝也分别定义。三者对随机流、统计量及模型缓存的处理可能不同，不应该依赖一个通用的 `restore()` 隐式决定。

---

## 十、重新设计输入文件

你已经明确允许重新设计旧项目的输入格式，因此可以让输入直接反映新的职责关系。

建议采用以下逻辑分区。

| 分区 | 管理内容 |
|---|---|
| `system` | 体系来源、拓扑、维数、原子与分子信息 |
| `model` | 势能类型及参数 |
| `initialization` | 初始构型、动量和初态生成方式 |
| `solver` | 物理方法、坐标表示、作用量与积分器 |
| `thermostat` | 恒温方法和参数 |
| `barostat` | 控压方法和参数 |
| `control` | 采样流程、轨迹数、步数和间隔 |
| `estimators` | 需要计算的观测量 |
| `random` | 运行种子 |
| `parallel` | 并行布局相关配置 |
| `output` | 输出内容及保存间隔 |
| `restart` | 完整续算或初态导入 |

以一个假想的 NPT PIMD 输入为例，展示分区之间的关系。

```json
{
    "system": {
        "reader": "structure",
        "file": "system.xyz"
    },

    "model": {
        "type": "SG",
        "parameters": {}
    },

    "initialization": {
        "position": "input",
        "momentum": "thermal"
    },

    "solver": {
        "method": "pimd",
        "nbead": 32,
        "representation": "normal_mode",
        "action": "trotter",
        "integrator": "U_BCOCB",
        "dt": "1 fs"
    },

    "thermostat": {
        "type": "langevin",
        "temperature": "20 K"
    },

    "barostat": {
        "type": "isotropic",
        "pressure": "1 bar"
    },

    "control": {
        "type": "time_evolution",
        "ntraj": 8,
        "nstep": 100000,
        "sample_interval": 10
    },

    "estimators": [
        "potential_energy",
        "kinetic_centroid_virial",
        "pressure"
    ],

    "random": {
        "seed": 2026
    },

    "output": {
        "frame_interval": 100,
        "checkpoint_interval": 1000
    }
}
```

这个示例仅用于讨论配置分区，省略了具体方法仍需提供的参数，不是当前可以执行的输入。

有三项实现原则值得提前确定。

1. 所有单位和控制选项在准备阶段解析一次，算法内部使用强类型参数。
2. 用户选择已经定义的控制流程和数值组件，程序负责验证它们的组合。
3. 不允许输入文件任意重排 BAOAB 子步或 MC 接受流程。新增科学算法通过源代码及配套测试加入。

当前 `psipimd` 的输入解析器只负责启动计数，内部的 `count_input` 会处理部分数字标记。未来科学参数必须从原始输入内容重新解析。现阶段保留现有启动功能，待新输入模块接入时同步更新启动契约和测试。

---

## 十一、建议的源代码目录

保持 PSiQMD 已经确定的四个 PIMD 一级目录。

```text
src/pimd/
│
├── cpprun/
│   └── psipimd.cpp
│
├── core/
│   ├── types/
│   │   ├── scalar
│   │   ├── array
│   │   └── view
│   │
│   ├── input/
│   │   ├── parameters
│   │   ├── units
│   │   └── readers/
│   │
│   ├── system/
│   │   ├── system
│   │   ├── topology
│   │   ├── population
│   │   └── initial_configuration
│   │
│   ├── data/
│   │   ├── particle_state
│   │   ├── ring_polymer_state
│   │   ├── cell_state
│   │   ├── force_frame
│   │   └── run_state
│   │
│   ├── control/
│   │   ├── setup
│   │   ├── schedule
│   │   ├── trajectory
│   │   ├── md_sampling
│   │   └── md_mc_sampling
│   │
│   ├── parallel/
│   │   ├── groups
│   │   ├── partition
│   │   └── evaluation
│   │
│   ├── random/
│   ├── math/
│   └── io/
│       ├── output
│       └── checkpoint
│
├── model/
│   ├── potential
│   ├── registry
│   ├── kernels/
│   │   ├── geometry/
│   │   ├── neighbor/
│   │   └── electrostatics/
│   │
│   ├── potentials/
│   │   ├── analytical/
│   │   ├── molecular/
│   │   ├── pair/
│   │   ├── water/
│   │   └── generalff/
│   │
│   └── external/
│
└── solver/
    ├── initialization/
    ├── integrator/
    ├── transform/
    ├── thermostat/
    ├── barostat/
    ├── action/
    ├── interaction/
    ├── mass_tensor/
    ├── mc/
    ├── bias/
    └── estimator/
```

目录中的名称表示相应职责。现阶段只建立确实需要的部分。

有两项设计细节需要注意。

- `core/data/` 保存多个算法共用的状态类型。某个算法独有的状态和工作区，可以由对应算法目录定义，再由运行对象组合，避免所有新增变量都集中在 `core/data/`。
- `model/kernels/` 中的共享数值内核只依赖基础类型和物理参数。普通势能与 Solver 下的特殊相互作用计算都可以复用这些内核。

编译依赖也应当分层。核心数据类型无需包含某个具体力场或积分器的头文件。程序入口负责最终组装，普通数值算法不依赖运行控制及文件系统。

---

## 十二、四种实际任务的调用路径

### 12.1 经典 NVT MD

```text
Control
  └── MD step
       ├── Kick
       ├── Drift
       ├── Thermostat
       ├── Drift
       ├── Evaluator
       │    └── Model
       └── Kick
```

所需资源：

- 单构型势能。
- 经典相空间。
- 恒温器及其必要状态。
- 轨迹随机流。
- 对应的估计量。

没有环聚合物坐标、弹簧参数或双盒数据。

### 12.2 普通 NPT PIMD

```text
Control
  └── NPT PIMD step
       ├── Particle operations
       ├── Barostat operations
       ├── Thermostat operations
       └── Force update
            ├── Coordinate transform
            ├── Evaluator
            │    └── Model
            ├── Action correction
            ├── Cell derivative processing
            └── Gradient transform
```

与 NVT 的共用部分来自已有数值函数。控压所需的状态和算法单独组合。

### 12.3 MT-PIMD

```text
Control
  └── MT-PIMD step
       ├── Mass tensor construction
       ├── Centroid propagation
       ├── Internal mode propagation
       ├── Thermostat
       └── Force update
            └── Evaluator → Model
```

分子拓扑和力常数资料从 System 与已解析参数获得。质量张量由 Solver 构造，Model 继续计算普通物理势。

因此以后可以分别增加一个新力场或一种新质量张量方法。

### 12.4 Gibbs PIMD + CFCMC

```text
Control
  ├── MD block
  │    ├── Box A propagation
  │    ├── Box B propagation
  │    └── Coupled volume update
  │
  ├── Estimator
  │
  ├── MC attempts
  │    ├── Trial preparation
  │    ├── Local interaction
  │    ├── Fractional coupling
  │    ├── Acceptance calculation
  │    └── Commit or reject
  │
  └── Checkpoint
```

这里的试探势、分数耦合与普通整盒势可以共享底层数值内核。Control 负责安排采样和试探，Solver 负责对应的数值算法，两个盒子的动态数据由当前轨迹持有。

---

## 十三、下一步实施与验证顺序

建议将原迁移方案的第三阶段进一步拆分。

| 阶段 | 主要工作 | 是否迁移实际物理方法 |
|---|---|---|
| 3.1 | 基础类型、连续数组、视图和 System | 否 |
| 3.2 | 状态、工作区、求值结果与所有权 | 否 |
| 3.3 | 单构型 Model 接口与函数绑定 | 否 |
| 3.4 | Solver 函数契约与 Control 流程 | 否 |
| 3.5 | 新输入结构、参数解析与组合检查 | 否 |
| 3.6 | 串行和 MPI 求值调度 | 否 |
| 3.7 | 随机流、输出与两类恢复契约 | 否 |
| 4 | 经典 MD 和首批实际力场 | 是 |
| 5 | 常规 PIMD、NVT、NPT | 是 |
| 6 | MT-PIMD、Gibbs、NCMC、CFCMC 等 | 是 |

### 13.1 使用测试替身验证架构

在迁移实际力场和求解器之前，先使用可预测的测试替身验证接口。

| 测试 | 验收条件 |
|---|---|
| 两个独立的模拟势能对象 | 不通过继承即可绑定和替换 |
| 两个模拟演化函数 | 使用同一套控制流程执行 |
| 能力检查 | 缺少 Hessian、晶胞导数等能力时明确拒绝 |
| 数组检查 | 尺寸、布局、所有权和视图有效期正确 |
| 按需分配 | 普通 MD 不分配 PIMD、控压与双盒专属数据 |
| 势能求值 | 未请求的缓冲区保持不变，原始梯度不会被采样修正覆盖 |
| 控制顺序 | 初始采样、更新、检查、采样、交换和检查点的顺序符合预期 |
| 状态提交 | 接受、拒绝、失败分别留下正确状态 |
| MPI | 四种模式下求值结果一致，覆盖不均匀分片和零珠子进程 |
| 随机流 | 改变轨迹分组后，各全局轨迹编号对应的随机序列保持一致 |
| 完整续算 | 连续和分段运行的模拟状态、随机流及输出进度一致 |
| 初态导入 | 导入目标字段并正确初始化新段 |

MPI 验证继续使用已有的六种布局，在此基础上增加组根独立推进、重复求值请求、工作进程错误、提前终止和尾批空闲测试。

设计接口和验收案例通过后，再更新 PIMD 模块的设计索引、项目地图和测试入口，运行文档检查。涉及 MPI、随机流和恢复的具体实现需要独立复核。

实际势能、积分器和估计量的科学验证留到对应迁移阶段，不以模拟测试替身通过作为物理正确性的证据。

---

## 十四、最终建议

这套架构可以归纳成以下几个核心关系。

```text
System      定义模拟对象
Model       定义单构型势能
Data        保存模拟状态
Solver      定义如何更新状态
Control     决定何时执行更新
Evaluator   决定如何执行势能计算
Estimator   定义如何测量物理量
IO          保存结果与恢复状态
```

其中最重要的两个设计原则是：

**第一，力场兼容性通过物理量接口和独立的相互作用组件解决。** 普通 Model 始终保持单构型势能的职责，新方法可以组合已有势能、共享内核和独立的路径作用量。

**第二，求解器兼容性通过普通函数与显式数据组合解决。** 不同方法共享必要的数据结构和数值操作，各自保留清楚的演化顺序。Control 在完整更新的粒度上组织运行。

我建议下一步优先把 **System、State、ForceFrame、Workspace 和数组视图** 设计清楚，再定义 Model 与 Solver 的具体 C++ 调用接口。数据的所有权和生命周期一旦确定，后面的算法接口就会自然地变得简单。

本轮已完成架构讨论和调用路径核对，以 `opendf` 的 `4844e5b` 为固定对照，并参考了 `psiqmd-composition` 中的组合式实现。尚未修改代码、创建目录、执行测试或迁移实际力场和求解器。以上接口和目录均属于拟议设计，物理正确性及性能尚待后续验证。

