# opendf 到 PSiQMD 的迁移进度

截至 2026-12-17，[求解器工厂](../../../../src/pimd/solver/SolverFactory.cpp)已注册经典单珠 `md` 和闭合路径 `pimd`。每次计算使用一个[物理模型](../../../../src/pimd/model/ModelFactory.cpp)。

前四阶段已完成。第一、二阶段完成了 [PIMD 启动与 MPI 分组](runtime.md)以及 [NAD 目录迁移与原有 MPI 行为恢复](../../nad/doc_design/overview.md#mpi-and-trajectory-state)。第三阶段建立了[状态、求值和轨迹控制接口](contracts-zh.md)。第四阶段接入了六种小分子势、经典定盒 MD 和 HDF5 文件读写。此后新增了经典 NPT、周期力场、流体和解析势。

## 已接入的计算

内置模型和求解器对照 opendf `93521ba5` 的注册表，五个外部后端对照 `5cb1cca7`。各项数值验证所用的参考数据和容差见对应的实现文档。

| 要迁移的算例 | 在 PSiQMD 中怎样运行 | 验证范围与限制 |
| --- | --- | --- |
| 孤立小分子 | [水分子示例](../doc_guide/examples/water-md.json)使用 `smallmol`，可按[原子顺序表](model/smallmol.md)选择六种分子 | 已核对能量、梯度和 Hessian。[NH₃ 的原始拟合](../doc_proposals/model/nh3-exchange.md)在交换两个氢原子后仍会给出不同的能量 |
| 周期力场 | [GeneralFF](../doc_guide/md.md#run-a-periodic-system) 读取 AMBER 或 GROMACS 文件。支持直接 Ewald 和可选的压缩 PME | [单点与轨迹对照](model/generalff-openmm.md)覆盖五个周期体系。OpenMM 在此用作参考程序 |
| 外部原生势 | [MBX](model/mbx.md) 和 [PACE](model/pace.md) 支持周期 NPT，MBX 还支持孤立体系 | MBX 已与原生接口对照，双水剪切差分仍有约 1.51e-5 hartree 的偏差。PACE 已核对 LAMMPS 的水和铜算例 |
| Python 力场 | [BOpyff、NPTpyff 和 PyOpenMM](model/python.md) 可独立启用。两个回调模型支持在进程内[按珠子批量求值](../doc_guide/external.md#run-a-python-force-field-in-batches) | PyTorch 已验证 CPU 计算和 MPI 分片。PyOpenMM 已核对 AMBER 和 PDB/XML，限孤立或定胞计算 |
| 单态量子化学 | [on-the-fly-QM](model/qm.md) 在独立工作目录调用 QM.py | 已与 MNDO 直接求值得到的能量及 78 个梯度分量对照。仅限孤立体系 |
| 周期流体和柔性水 | [内置势示例](../doc_guide/builtins.md#choose-the-system)包括 LJ、Silvera–Goldman、液氖、SPC/Fw、q-SPC/Fw 和 q-TIP4P/F | [参考计算](model/builtins.md#verification)覆盖导数、压力和轨迹。硬截断的[平均压力修正](model/builtins.md#pressure-at-a-hard-cutoff)与仿射导数分开处理 |
| 解析势 | 可选择 `md1d`、`oho` 或 `cosine` | [一维余弦势](model/builtins.md#other-built-in-potentials)的晶胞固定 |
| 闭合路径 NVT 和 NPT | [运行指南](../doc_guide/pimd.md)列出四种 NVT 和十种 NPT 分裂，支持 Trotter 路径的 PPI 估计量 | [验证](solvers/pathintegral.md#verification)覆盖谐振子、单珠极限、压力、液态水和氢。高阶作用量限于 NVT 和各向同性 NPT |
| 伞形采样和自由能曲线 | [单窗和多窗示例](../doc_guide/umbrella.md)支持固定单珠和循环单插入，含单珠经典极限 | [偏置与压力验证](solvers/umbrella.md#verification)覆盖闭合 Trotter 路径的 NVT 和各向同性 NPT。[MBAR、WHAM 和 PPI 分析](umbrella-analysis.md)读取原生版本 5 轨迹 |
| 经典 NVE 和 NVT | [定盒积分器](solvers/md.md)支持 velocity Verlet、Langevin BAOAB 和 OBABO | [NVE 测试](../../../../tests/pimd/md/md_nve.cpp)检查能量误差，[NVT 测试](../../../../tests/pimd/md/md_nvt.cpp)检查谐振子的采样分布 |
| 经典 NPT | 对满足[变胞条件](solvers/npt.md)的三维周期模型添加 `barostat`。支持各向同性、对角和上三角晶胞，共九种分裂 | [单珠逐子步对照](solvers/npt.md#verification)检查更新次序。[柔性晶胞的有限步长采样偏差](../doc_proposals/solvers/flexible-sampling.md)仍待研究 |

## 迁移旧输入和结果

1. 旧式 `solver_parm` 只用于[检查并行布局](../doc_guide/startup.md#check-an-opendf-input)。即使日志显示多个珠子，程序也只写输入快照和日志。要运行经典轨迹，请按[字段对照表](../doc_guide/builtins.md#convert-an-opendf-input)准备结构化输入。将多珠算例改为经典单珠计算会改变采样分布。
2. [四种并行布局](../doc_guide/startup.md#choose-a-layout)均可用于两种求解器。多珠计算在组内分配珠子，单珠计算由组根求值。要让多条独立轨迹同时推进，可用 `traj_para`。组内增加进程不会拆分单个构型的力计算。
3. [HDF5 导入](md-files.md#recovery)支持经典版本 3 和 4。[路径积分导入](solvers/pathintegral.md#files-and-import)还支持相同珠子数的版本 5 文件。新模拟从检查点或最后一个有效轨迹帧读取物理初态，从第 0 步重新求力并按新时间表采样和写出。只有检查点能恢复随机流，恢复后也不保证 NPT 与不中断运行逐步一致。

## 尚未接入的计算

| 范围 | 已有的接口或测试 | 仍缺少的功能 |
| --- | --- | --- |
| 第六阶段，质量张量和双盒采样 | [双盒 LJ](../../../../tests/pimd/fluids/gemd.cpp)可从 C++ 调用。[调度测试](../../../../tests/pimd/core/control.cpp)用测试替身检查交换时机 | MTMD、MT-PIMD、GEMD、Gibbs、NCMC 和 CFCMC 的完整运行流程。经典 MD 拒绝 `md_mc` |
| 其他源项目功能 | 现有[模型与求解器接口](architecture-zh.md)可供扩展 | 开链 PIMD、二体作用量（pair-product）、CMD 等方法尚未在 `psipimd` 注册 |

项目暂不接入独立或嵌套的参考势计算。`initialization.position="reference"` 仅指定初始构型。当前 PPI 后处理限于伞形采样的自由能曲线。短程数值对照的适用范围见[路径积分验证](solvers/pathintegral.md#verification)。

## 复查进度

按[运行时检查流程](runtime.md#failure-handling-and-checks)分别构建 `PSIPIMD_ENABLE_HELPME=OFF` 和 `ON`，执行 `pimd_` 开头的 CTest 用例。五个后端默认关闭。按[外部势构建说明](../doc_guide/external.md#build-and-check)启用后，[命令行测试](../../../../tests/pimd/runtime/external.py)还会检查批量与单构型结果、空分片、重启和工作进程报错。[多珠求值测试](../../../../tests/pimd/parallel/group_evaluation.cpp)验证分片和通信，[路径积分测试](../../../../tests/pimd/pathintegral/dynamics.py)验证轨迹、估计量、跨表示导入和随机流。

参照 opendf `44dc47bd` 补充了[静电核与分裂参数](model/generalff.md#verification)、[流体截断与电荷近邻](model/builtins.md#verification)、[高阶作用量、PPI 和刚性弹簧](solvers/pathintegral.md#verification)的数值检查。关闭五个后端和 helPME 时 64 项全部通过。启用五个后端和 helPME 并提供水、铜两个 PACE 势文件时，84 项通过，因没有可用的 CUDA 设备跳过 1 项。此前还分别检查过单独启用每个后端、使用外部安装的 libpace 以及安装后的程序。
