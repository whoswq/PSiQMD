# PSiQMD 模块与目录架构

**2026-12-12 已实施目录调整、NAD MPI 恢复与 PIMD 启动。** 本文规定各模块的目录、依赖和构建产物。具体的源码对照、迁移顺序和验收方法见[迁移方案](psiqmd-pimd-migration-zh.md)。当前仓库的实际路径见[项目地图](../../../PSiQMD.md)。

## 一、模块边界

PSiQMD 在同一仓库中维护多个独立模块。每个模块在 `src/` 下各有一个一级目录，管理自己的源码、程序入口和运行环境。当前仓库包含两个模块。

| 模块 | 当前实现 | 迁移范围 |
| --- | --- | --- |
| [NAD](../../modules/nad/README.md) | 六个程序支持采样与非绝热动力学 | 原有源码及测试已整体搬移，保留内部组织，恢复原分支创建时的 MPI 和采样行为 |
| [PIMD](../../modules/pimd/README.md) | `psipimd` 校验启动参数，划分轨迹组和珠子区间，写入快照和日志 | 计划从 opendf 继续迁入状态、模型、随机流和重启，再接入经典 MD、常规 PIMD、MT-PIMD 和 Gibbs 系综等方法 |

全同粒子路径积分（identical-particle PIMD）和多电子态 PIMD 暂不纳入 `pimd`。两者的模块归属以后再定，当前不预建目录、适配器或耦合目标。这个范围调整不影响 NAD 已有的多电子态计算。

### 代码依赖

**两个模块各自实现运行逻辑，共用第三方依赖和仓库版本信息。** 例如，NAD 和 PIMD 都可以使用 configor、gflags 和 glog，各自实现参数校验、命令行注册和日志配置。

```mermaid
flowchart LR
    N["src/nad/cpprun"] --> NC["NAD 自己的实现"]
    P["src/pimd/cpprun"] --> PC["PIMD 自己的实现"]
    NC --> T["thirdpart/"]
    PC --> T
```

数学工具、物理常数、单位换算、数据容器、MPI 封装、随机数、模型与求解器、输出及重启都留在各模块内。即使功能相近，也先各自维护。等所有功能稳定后，再评估哪些逻辑值得合并。目前不设 `src/common/`，也不设模块之间的 `interface/` 或 `interfaces/` 目录。

顶层 CMake 负责组织构建和指定输出位置。各模块按需链接外部依赖，例如使用 MPI 的目标分别链接 MPI。模块之间不包含对方的头文件，也不链接对方的实现库。`docs/shared/` 仅存放开发规范和跨模块文档。

## 二、迁移后的目录

以下列出第一、二阶段涉及的目录。`build/` 表示配置时指定的构建目录，图中省略了与迁移无关的现有文件。

```text
PSiQMD/
├── CMakeLists.txt
├── cmake/
├── thirdpart/
├── generate/
├── src/
│   ├── nad/
│   │   ├── core/
│   │   ├── kernels/
│   │   ├── models/
│   │   ├── solvers/
│   │   └── cpprun/
│   └── pimd/
│       ├── solver/
│       ├── model/
│       ├── core/
│       └── cpprun/
├── tests/
│   ├── CMakeLists.txt
│   ├── nad/
│   └── pimd/
├── scripts/
│   ├── pimd/
│   └── …                   现有文件和目录原位保留
├── docs/
│   ├── shared/
│   └── modules/
│       ├── nad/
│       └── pimd/
├── wrappers/
│   └── python/
└── build/                  本地构建产物
```

### NAD 保留现有结构

原有 NAD 源码已整体下移一级。例如，模型工厂位于 [ModelFactory.cpp](../../../src/nad/models/src/ModelFactory.cpp)，MPI 入口之一位于 [psinad_mpi.cpp](../../../src/nad/cpprun/psinad_mpi.cpp)。保留现有目录名、文件名、头文件层次和 `PROJECT_NS`。入口使用的辅助文件也随整个 `cpprun/` 目录一起移动。

搬移后已撤销原分支首个提交 `4ed0fb9` 引入的 NAD MPI 改动及相关适配，恢复分支创建时（`6dd5a32`）的实现。恢复范围见[迁移方案](psiqmd-pimd-migration-zh.md)第三节。即使恢复后 NAD 单元测试失败，也不为通过测试重新引入这些改动。

### PIMD 的四个一级目录

| 目录 | 当前内容 |
| --- | --- |
| [cpprun/](../../../src/pimd/cpprun/) | `psipimd.cpp` 解析启动选项、创建 MPI 会话并调用 `initialize` |
| [core/](../../../src/pimd/core/) | `parameters.cpp` 解析输入，`parallel.cpp` 和 `parallel.h` 管理通信与分片，`startup.cpp` 协调启动和输出 |
| [model/](../../../src/pimd/model/) | 预留给物理模型和力场 |
| [solver/](../../../src/pimd/solver/) | 预留给动力学传播和采样 |

PIMD 的 `solver/` 和 `model/` 用单数。NAD 沿用原来的 `solvers/` 和 `models/`。[PIMD 构建文件](../../../src/pimd/CMakeLists.txt)将并行代码编译为静态库 `pimd_parallel`，供 `psipimd` 和[分片及通信测试](../../../tests/pimd/CMakeLists.txt)共用。

### 新增模块

新增模块直接放在 `src/<模块名>/`，与 `nad/` 和 `pimd/` 同级。程序入口放在该模块的 `cpprun/`，测试放在 `tests/<模块名>/`。模块内部根据自身需要组织，无须套用另一个模块的目录结构。

## 三、程序入口与构建产物

每个模块维护自己的 `main()`。当前不再保留顶层 `src/cpprun/`。CMake 沿用 C++17，按各模块的入口路径注册程序，将所有可执行文件输出到构建目录根部。

| 入口所在目录 | 使用 `cmake -S . -B build` 时的可执行文件 |
| --- | --- |
| `src/nad/cpprun/` | `build/psinad`、`build/psidyn`、`build/psisamp` |
| `src/nad/cpprun/` | `build/psinad_mpi`、`build/psidyn_mpi`、`build/psisamp_mpi` |
| `src/pimd/cpprun/` | `build/psipimd` |

源码移动后，原有六个 NAD 程序的调用路径保持不变。单独构建 `psipimd` 时只编译 PIMD 及其所需依赖。选用其他构建目录时同样直接在该目录下生成程序。安装时仍使用安装前缀下的 `bin/`。默认同时启用两个模块。[仅构建 NAD](../../modules/nad/doc_guide/installation.md) 时可设 `PSIPIMD_BUILD=OFF`。[单独安装 PIMD](../../modules/pimd/doc_guide/startup.md#build-and-install) 时使用 `--component pimd`。

## 四、测试与脚本

- `tests/` 下的子目录与 `src/` 的模块一一对应。现有 NAD 测试、样例输入及辅助文件归入 `tests/nad/`，PIMD 的启动、MPI 和后续科学测试归入 `tests/pimd/`。各模块自行组织端到端测试。顶层 `tests/CMakeLists.txt` 负责注册，不另建公共测试或集成测试目录。
- `scripts/` 只新增 `scripts/pimd/` 存放 PIMD 脚本。其他脚本及子目录保持原有路径、名称和内容，不集中搬入 `scripts/nad/`。

## 五、迁移范围

NAD 的工作限于整体搬移、恢复分支创建时的 MPI 行为，以及必要的构建和路径调整。PIMD 的并行方案独立保留。首个程序 `psipimd` 只准备运行环境、写入参数快照和日志，随后退出。此时还不调用模型或求解器。

同一个 `psipimd` 入口支持串行（`no_para`）、轨迹并行（`traj_para`）、单条轨迹内并行（`calc_para`）和混合并行（`hybrid_para`）。四种布局都由 PIMD 自行管理通信域、轨迹分组和珠子分片。已验证的用法见[启动指南](../../modules/pimd/doc_guide/startup.md)，实现边界见[运行时设计](../../modules/pimd/doc_design/runtime.md)。

```mermaid
flowchart TD
    N1["NAD 整体移入 src/nad"] --> N2["恢复分支创建时的 MPI 实现和配套行为"]
    N2 --> N3["核对六个 NAD 程序的构建位置"]
    P1["已完成 psipimd 启动与 MPI"] -.-> P2["状态、模型、随机数、输出与重启"]
    P2 --> P3["经典 MD"]
    P3 --> P4["常规 PIMD"]
    P4 --> P5["MT-PIMD、Gibbs 等方法"]
```

从虚线箭头指向的第三阶段起，PIMD 各项工作仍在规划中。启动流程、并行布局、输入输出示例与测试矩阵见[迁移方案](psiqmd-pimd-migration-zh.md)第五至八节。

原始批准稿保存在提交 `fc96932`。要对照修订前的完整目录树和设计图，可在仓库根目录运行以下命令。

```bash
git show fc96932:docs/shared/doc_proposals/psiqmd-pimd-architecture-approved.markdown
```
