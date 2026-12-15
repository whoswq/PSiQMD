# opendf 到 PSiQMD 的迁移进度

截至 2026-12-15（PSiQMD `6ed7a45`），**经典单珠 MD 已可运行，环聚合物传播尚未接入**。目前 [`psipimd`](../../../../src/pimd/cpprun/Simulation.cpp) 每次计算只从[模型工厂](../../../../src/pimd/model/ModelFactory.cpp)选择一个模型。[求解器工厂](../../../../src/pimd/solver/SolverFactory.cpp)只注册了 `md`。

前四阶段已完成。第一、二阶段完成了 [PIMD 启动与 MPI 分组](runtime.md)以及 [NAD 目录迁移与原有 MPI 行为恢复](../../nad/doc_design/overview.md#mpi-and-trajectory-state)。第三阶段建立了[状态、求值和轨迹控制接口](contracts-zh.md)。第四阶段接入了六种小分子势、经典定盒 MD 和 HDF5 文件读写。此后新增了经典 NPT、周期力场、流体和解析势。

## 已接入的计算

下表按用途对照 opendf `93521ba5` 的模型与求解器注册表。各项数值验证所用的源版本、参考数据和容差见对应的实现文档。

| 要迁移的算例 | 在 PSiQMD 中怎样运行 | 验证范围与限制 |
| --- | --- | --- |
| 孤立小分子 | [水分子示例](../doc_guide/examples/water-md.json)使用 `smallmol`，可按[原子顺序表](model/smallmol.md)选择六种分子 | 已核对能量、梯度和 Hessian。[NH₃ 的原始拟合](../doc_proposals/model/nh3-exchange.md)在交换两个氢原子后仍会给出不同的能量 |
| 周期力场 | [GeneralFF](../doc_guide/md.md#run-a-periodic-system) 读取 AMBER 或 GROMACS 文件。支持直接 Ewald 和可选的压缩 PME | [单点与轨迹对照](model/generalff-openmm.md)覆盖五个周期体系。OpenMM 在此用作参考程序 |
| 周期流体和柔性水 | [内置势示例](../doc_guide/builtins.md#choose-the-system)包括 LJ、Silvera–Goldman、液氖、SPC/Fw、q-SPC/Fw 和 q-TIP4P/F | [参考计算](model/builtins.md#verification)覆盖导数、压力和轨迹。硬截断的[平均压力修正](model/builtins.md#pressure-at-a-hard-cutoff)与仿射导数分开处理 |
| 解析势和参考势 | `md1d`、`oho`、`cosine`、`h2o2_kch` 和 `spcfw_intramolecular` 可分别选作模型 | [一维余弦势](model/builtins.md#other-built-in-potentials)的晶胞固定。两个参考势可单独运行，尚未接入嵌套参考势传播 |
| 经典 NVE 和 NVT | [定盒积分器](solvers/md.md)支持 velocity Verlet、Langevin BAOAB 和 OBABO | [NVE 测试](../../../../tests/pimd/md/md_nve.cpp)检查能量误差，[NVT 测试](../../../../tests/pimd/md/md_nvt.cpp)检查谐振子的采样分布 |
| 经典 NPT | 对满足[变胞条件](solvers/npt.md)的三维周期模型添加 `barostat`。支持各向同性、对角和上三角晶胞，共九种分裂 | [单珠逐子步对照](solvers/npt.md#verification)检查更新次序。[柔性晶胞的有限步长采样偏差](../doc_proposals/solvers/flexible-sampling.md)仍待研究 |

## 迁移旧输入和结果

1. 旧式 `solver_parm` 只用于[检查并行布局](../doc_guide/startup.md#check-an-opendf-input)。即使日志显示多个珠子，程序也只写输入快照和日志。要运行经典轨迹，请按[字段对照表](../doc_guide/builtins.md#convert-an-opendf-input)准备结构化输入。将多珠算例改为经典单珠计算会改变采样分布。
2. [四种并行布局](../doc_guide/startup.md#choose-a-layout)均可用于经典 MD。每组的单个珠子由组根求值。要让多条独立轨迹同时推进，可用 `traj_para`。组内增加进程不会拆分单个构型的力计算。
3. [HDF5 导入](md-files.md#recovery)支持 PSiQMD 版本 3 和 4 的文件。新模拟从检查点或最后一个有效轨迹帧读取物理初态，从第 0 步重新求力并按新时间表采样和写出。只有检查点能恢复随机流，恢复后也不保证 NPT 与不中断运行逐步一致。

## 尚未接入的计算

| 范围 | 已有的接口或测试 | 仍缺少的功能 |
| --- | --- | --- |
| 第五阶段，多珠 NVT 和 NPT | [表示和状态](../../../../src/pimd/solver/ring_polymer/RingPolymerState.h)、[输入解析](../../../../src/pimd/solver/ring_polymer/RingPolymerInput.cpp)和 [MPI 逐珠求值](runtime.md#evaluation-service)可独立测试 | 坐标与梯度变换、弹簧传播、路径积分估计量、变胞耦合及多珠文件恢复。`psipimd` 拒绝 `solver.method=pimd` |
| 第六阶段，质量张量和双盒采样 | [双盒 LJ](../../../../tests/pimd/fluids/gemd.cpp)可从 C++ 调用。[调度测试](../../../../tests/pimd/core/control.cpp)用测试替身检查交换时机 | MTMD、MT-PIMD、GEMD、Gibbs、NCMC 和 CFCMC 的完整运行流程。经典 MD 拒绝 `md_mc` |
| 其他源项目功能 | 现有[模型与求解器接口](architecture-zh.md)可供扩展 | 开链 PIMD、二体作用量（pair-product）、CMD 等方法，以及 MBX、PACE、Python、PyOpenMM 和 QM 后端均未在 `psipimd` 注册 |

下一步可先用谐振子验证定盒多珠 NVT。按[独立验证要求](../../../shared/scientific-computing.md#independent-checks)，分别检查坐标变换、物理力与弹簧力、估计量归一化和单珠极限，再分别改变时间步与珠子数。接入变胞传播时还需独立核对压力估计量和晶胞测度。

## 复查进度

在上述 PSiQMD 版本上，用 GCC 11.4、Open MPI 4.1.2 和 Release 配置分别构建 `PSIPIMD_ENABLE_HELPME=OFF` 和 `ON` 两个版本。按[运行时检查流程](runtime.md#failure-handling-and-checks)执行 `pimd_` 开头的 CTest 用例，两种配置各通过 47 项，均包含 MPI 测试。[多珠求值测试](../../../../tests/pimd/parallel/group_evaluation.cpp)验证分片和通信，[可执行程序测试](../../../../tests/pimd/md/md.py)验证单珠轨迹和重启。此次复查未重跑 NAD 测试或扩展系综实验。
