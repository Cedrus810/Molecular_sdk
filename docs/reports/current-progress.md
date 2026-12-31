# 当前进度与后续施工

更新日期：2026-12-30

**接手入口**：[工作清单](../../TODO.md)。第 6 步真实体系总验收已通过（`validate-engines --require-all` 107/107，报告见 `target/engine-validation-protein.{json,md}`），P2 完成。第 7 步 mmCIF 已通过真实 RCSB 文件、PDB 对照和 Biopython/OpenMM 外部读回；下一步进入第 8 步 CHARMM。

状态：第一批已实现并通过本地验证；第二批功能与 T10 本地验收已完成，XTC/H5MD 另有独立 C 互读；P2 的 M01 Topology、M02 Hamiltonian IR、M03 GROMACS、M04 OpenMM、M05 AMBER 读写子集、M06 严格转换规划器与 M07 独立验证工具已实现，M03–M05 的读取已通过小体系外部引擎单点对照；P2 收尾步骤 0–3 已完成代码收尾，三个写出器和六个跨格式方向的执行路径均已实现，AMBER 带水体系重复计数与 F23 SETTLE 校验问题已修复，六个方向的四构型真实引擎对照和三类参数负对照已全部通过；PME、约束和 improper 重排步骤已通过真实引擎验收；P3 E01–E06、P4-02 的 TRR/DCD 和 P4-03 的 mmCIF 已实现并通过本地及外部验证；剩余缺口见第 5 节；musl 与跨平台矩阵待 CI 执行；不是 v0.1 或 v0.2 发布验收。

## 1. 项目目标与当前定位

Molecular SDK 的目标是提供 Rust 原生、语义保持的分子结构、轨迹、拓扑与力场数据基础设施，并由同一套原生实现服务 CLI、C/C++ 与调用方 Python 进程。P1 已交付结构/轨迹基础模型、XYZ/PDB/GRO/XTC/H5MD 流式读写、PBC 几何、CLI 工作流和纯 Rust HDF5/H5MD 验证；P2 已完成拓扑、显式 Hamiltonian IR、GROMACS/OpenMM/AMBER 读写子集、严格转换规划器、独立验证工具和六个跨格式方向的执行路径，六个方向的四构型真实引擎对照和三类参数负对照已全部通过；P3 的选择、切片、合并、几何、C/C++ 接口和 DLPack 均已实现。

## 2. 已完成

| 工作包 | 当前状态 | 已交付内容 |
|---|---|---|
| T01 工程骨架 | 已实现 | Cargo workspace、MIT 许可、锁文件、CI、Rust xtask、样例清单 |
| T02 HDF5 后端 | 已实现，探针通过 | `hdf5-no-c` 跨块追加、重开、压缩、外部互读及 ADR |
| T03 领域模型 | 已实现 | 强类型 ID、单位、诊断、Structure、Frame、Cell 及不变量校验 |
| T04/T05 XYZ | 已实现 | 多帧流式读写、显式单位、短读、截断定位、缓冲复用、元数据保留 |
| T05 PDB/GRO | 已实现并通过本地验证 | PDB/GRO 流式读写、结构元数据、盒/速度、损坏输入诊断、F02/F03 样例 |
| T06 XTC | 已实现并通过本地及外部互读 | 纯 Rust XDR 编解码、压缩/解压、量化、截断诊断、F04 样例、C 参考互读 |
| T07 H5MD | 已实现并通过本地及外部互读 | 单粒子组 position/step/time/box、单位映射、固定/变盒、流式写、F05、C 参考互读 |
| T08 PBC | 已实现并通过本地参考验证 | 分数坐标、wrap、三斜盒最小镜像位移/距离、独立晶格像枚举 |
| T09 CLI | 已实现并通过本地验证 | `inspect`、`validate`、`slice`、轨迹 `convert`、六方向系统 `convert`、JSON 报告、退出码和事务输出 |
| T10 发布验收 | 本地验收通过，CI 待执行 | 无 Python 构建、71 个测试、严格 Clippy、资源测试、发布打包与包内冒烟通过；musl/跨平台矩阵待 CI |
| M01 Topology | 已实现并通过本地验证 | 键、角、二面角、排除/例外、约束、虚拟位点及 ID/引用/重复/依赖环校验 |
| M02 Hamiltonian | 已实现并通过本地验证 | 显式谐和键/角、周期二面角、LJ126、Coulomb IR，运行设置及解析能量/力 |
| M03 GROMACS | 已实现；小体系及 ff14SB 蛋白外部对照通过 | 受控 top/itp include 与宏、模板展开、排除/例外、显式非键项、组合规则 1/2/3、MDP 子集和 LEaP improper 重排 |
| M04 OpenMM 读写 | 已实现；小体系及写出器外部对照通过 | System XML 读写、粒子/约束、谐和键角、周期扭转、NonbondedForce 0/1/2/4、例外和 CMMotionRemover |
| M05 AMBER 读写 | 已实现；丙氨酸二肽读入和写出均与 sander 一致 | prmtop/inpcrd、packed 索引、排除/1–4 SCEE/SCNB、LJ A/B、盒一致性、速度和 IR 写出 |
| M06 转换规划器 | 已实现并通过本地验证 | 严格策略、映射/单位/损失报告、显式近似许可、未知设置阻断和目标能力评估 |
| M07 独立验证工具 | 已在三个真实引擎上运行并通过 | 三类引擎单点用例、两个 OpenMM 写出器用例、六个方向的四构型转换用例和三类参数负对照、原生工具检测、冻结容差、JSON/Markdown 报告和 `--require-all` |
| E01 Selection DSL | 已实现并通过本地验证 | 强类型 AST、name/element/resid、布尔优先级、括号、通配符、缺失字段策略和行列诊断 |
| E01 v2、E03 Merge、E04 Geometry | 已实现；切片加合并的带水体系由 sander 核对 | 选择语法 v2、CLI `--select` 与系统切片、`mol merge`、整分子复原、轨迹展开、对齐 |
| E05 C/C++、E05a、E06 DLPack | 已实现；Linux 上通过 | `mol-capi`、头文件、C++ 封装、零拷贝只读张量、`cargo xtask validate-native` |
| P4-02 TRR、DCD | 已实现；与 GROMACS、OpenMM、mdtraj、MDAnalysis 互读 | 单双精度 TRR，多种 DCD 头与盒编码 |
| P4-03 mmCIF | 已实现；RCSB 真实文件、PDB 对照、Biopython/OpenMM 外部读回通过 | CIF 语法层、作者/规范编号、多模型、备选构象、盒子、`_struct_conn` 和 CLI/C ABI 接入 |
| P4-05 CHARMM | 已实现；PSF 与 CHAMBER 的分项能量与 OpenMM、sander 一致，41 个引擎用例通过 | PSF、CRD、参数文件、CHAMBER 读写，[报告](v0.1/charmm.md) |
| P4-01 力场赋参 | 第一阶段已实现；与 OpenMM、tleap 对照通过，5 个引擎用例 | OpenMM 力场 XML、残基模板、补丁、规则优先级与冲突报告、`mol parameterize`，[报告](v0.1/forcefield.md) |
| P4-01 环境匹配 | 第二阶段已实现；5067 个分子的规则与 OpenFF 一致，3 个引擎用例 | OpenFF `.offxml`、SMARTS 子集、MDL 芳香性，电荷由输入给出，[报告](v0.1/smirnoff.md) |
| GROMACS 补缺 | 已实现；OPLS-AA 蛋白与 GROMACS、OpenMM、sander 对照，5 个引擎用例 | RB 二面角、位置约束、MDP `define`、几何混合，[报告](v0.1/gromacs.md) 第 7 节 |
| P4-03 MOL2、SDF | 已实现；与 RDKit、antechamber、ParmEd 对照通过 | 分子记录流、V2000/V3000、键级与化学信息、损失需明确同意，[报告](v0.1/mol2-sdf.md) |
| P4-04 AMBER NetCDF | 已实现（只读）；与 netCDF4-python、MDTraj 逐值比较通过 | NetCDF-3 三种变体、重启文件、跳帧，[报告](v0.1/netcdf.md) |
| SSTMap 接入 P0–P2 | 已实现；[清单](../plans/sstmap-integration-todo.md) | C ABI 只读 `mol_system`、批量最小镜像、跳帧 |
| E02 System Slice | 已实现并通过本地验证 | `SystemSlicer`、原子/残基/链双向映射、结构/拓扑/Hamiltonian/帧重建、严格/显式丢弃边界策略、虚拟位点保护和 9 个集成测试 |

首批详细证据见 [`v0.1/first-batch.md`](v0.1/first-batch.md)。P2 模型证据见 [`v0.1/p2-model.md`](v0.1/p2-model.md)，GROMACS 证据见 [`v0.1/gromacs.md`](v0.1/gromacs.md)，OpenMM 证据见 [`v0.1/openmm.md`](v0.1/openmm.md)，AMBER 证据见 [`v0.1/amber.md`](v0.1/amber.md)，转换规划器证据见 [`v0.1/conversion-planner.md`](v0.1/conversion-planner.md)，独立验证工具证据见 [`v0.1/independent-validation.md`](v0.1/independent-validation.md)，Selection DSL 证据见 [`v0.1/selection.md`](v0.1/selection.md)，System Slice 证据见 [`v0.1/slice.md`](v0.1/slice.md)。

## 3. 2026-12-24 基线验证

环境：Linux x86_64；工作目录不是 Git 仓库，因此没有提交号或 Git diff 可供交接。

```text
cargo test --workspace    passed：33 tests，0 failed
```

测试分布：Core 13、I/O 13、CLI 单元测试 1、CLI 集成测试 6。首次测试命令在编译阶段达到 120 秒超时，随后以 600 秒上限重跑，编译和全部测试均成功；超时本身不是测试失败。

此前第一批报告记录的 `cargo fmt --check`、workspace build、严格 Clippy、`cargo xtask` 和 100,000 帧 XYZ 常量缓冲回归仍作为已有证据。

### 2026-12-24 本轮最终验证

加入 M01–M04 后，完整 workspace 验证结果更新为：

```text
cargo fmt --all -- --check                         passed
cargo test --workspace                             passed：98 tests，0 failed
cargo clippy --workspace --all-targets -- -D warnings  passed
cargo build --workspace                           passed
```

98 个测试的分布为 Core 19、I/O 46、CLI 单元测试 1、CLI 集成测试 19、Topology 6、Hamiltonian 7。F01–F10 的 SHA-256 与 `tests/fixtures/manifest.toml` 一致。此前并行 workspace 测试曾遇到 rustc `SIGBUS`，串行重跑通过；`cargo xtask` 曾出现 stale-file-handle 链接诊断，Cargo 重试后成功执行 fixture 校验。

CLI 冒烟还完成了 `model.pdb -> model.gro -> roundtrip.pdb` 往返：两次读取均为 2 帧、2 个粒子；GRO 校验为 1 帧、12 个粒子且 `valid: true`。PDB→GRO 报告明确列出链、插入码和 CONECT 键的丢失；GRO→PDB 的速度拒绝路径确认不会提交部分输出。

XTC 验证还包括：

- Rust 读取 F04 全部 100 帧，与独立 C 读取器的语义 FNV-1a 哈希一致（`ff1750f580aabdd3`）。
- C 读取器验证 Rust 写出的 10 帧抽样文件，末帧为 step 4500、time 9 ps，哈希为 `c2dd5796db297df4`。
- `tests/interop/check_xtc.sh /path/to/chemfiles/xdrfile` 可复现样例生成、字节一致性检查和双向互读。

H5MD 验证还包括：

- Rust 读取 F05 全部 4 帧，与独立 libhdf5 C 读取器的语义哈希一致（`4cec8b81b0c51064`）。
- C 读取器验证 Rust 写出的 10 帧 H5MD，末帧为 step 4500、time 9 ps，哈希为 `4376b21fdeb38f2c`。
- 该 H5MD 再转回 XTC 后，C XTC 读取器仍得到原 10 帧哈希 `c2dd5796db297df4`。
- `tests/interop/check_h5md.sh` 可复现 F05 语义校验和 Rust→C 互读。

PBC 验证还包括：

- 分数坐标与 Cartesian 坐标的正反往返。
- 整数晶格平移不改变最小镜像结果。
- 非周期方向不被折回，未知周期性被拒绝。
- 三斜盒与独立 `[-12, 12]³` 晶格像枚举结果一致，覆盖简单分数取整会失败的偏斜盒。
- 半盒多解、退化盒、非有限坐标和超过 1,000,000 个候选像的搜索上限均有测试。

T10 本地验收还包括：

- `tests/interop/check_no_python.sh` 在隐藏 Python 的 PATH 中完成格式、构建、71 个测试、严格 Clippy 与样例校验。
- 10,000/100,000 帧资源测试峰值 RSS 增量为 253,952 bytes，低于 33,554,432 bytes 预算；长流吞吐约 162,481 frames/s。
- `slice` 达到右开区间后提前停止，首帧抽样延迟约 126.759 ms，且不会读取后续截断帧。
- `cargo xtask package` 生成仅含 manifest 样例的发布包；包内 `SHA256SUMS` 全部通过，二进制完成 XYZ/PDB/GRO/XTC/H5MD 冒烟。
- 最终归档：`target/package-t10/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `26db793d908d4da378a3b1d266f40c6c4d49d2d4851d7b0effe90205d01b3219`。
- 详细命令、数据与跳过项见 [`v0.1/t10.md`](v0.1/t10.md)。

M03 发布包复验生成 `target/package-m03-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `82b7a6468fb5100c4e295b7692ec821555e55bc92cb8400448a7c0a563dfee47`；包内校验和全部通过，包含 GROMACS ADR、报告和 F06–F09 嵌套样例，CLI XYZ 冒烟通过。打包过程中曾出现 stale-file-handle 链接诊断，Cargo 重试后成功。

M04 发布包复验生成 `target/package-m04-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `664f795705a754ff0d67bb99b1cfca581346941262d739bb0d66d17311eb3776`；包内校验和全部通过，包含 OpenMM ADR、报告和 F10 样例，CLI XYZ 冒烟通过。

M05 加入后，`cargo test --workspace` 通过 110 个测试（Core 19、I/O 58、CLI 单元 1、CLI 集成 19、Topology 6、Hamiltonian 7），格式检查和严格 Clippy 通过，F01–F12 校验通过。默认 target 目录的 workspace build 出现 lld `Stale file handle` 文件系统诊断；使用独立目标目录 `CARGO_TARGET_DIR=/tmp/molecular-sdk-m05-build cargo build --workspace -j 1` 完整构建通过。

M05 发布包生成 `target/package-m05-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `c199b2687bf5cc4e4addedaac002d6138bcad68b8aed19d8e601f975a19570d8`；包内校验和全部通过，包含 AMBER ADR、报告和 F11/F12 样例，CLI XYZ 冒烟通过。

M05 写出器发布包生成 `target/package-m05-writer-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `e30665968eaed6328e65b5ea2771170887b002a9f7b531a5f92785ca8e735a87`；包内校验和全部通过，包含更新后的 AMBER ADR、读写报告和 F11/F12 样例，CLI XYZ 冒烟通过。

M06 加入后，`cargo test --workspace` 通过 123 个测试（Core 19、I/O 58、CLI 单元 1、CLI 集成 19、Topology 6、Hamiltonian 7、Conversion Planner 13），格式检查和严格 Clippy 通过，F01–F12 校验通过。默认 target 目录的 workspace build 曾出现 lld `Stale file handle` 链接诊断；独立目标目录用于确认完整构建。

M06 发布包生成 `target/package-m06-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `adea967f6afb563b489213900fccfe742fcc2c306bf98e3628f5dad8e44acdc8`；包内校验和全部通过，包含转换规划器 ADR、报告和 F01–F12 样例，CLI XYZ 冒烟通过。

M07 加入后，`cargo test --workspace` 通过 126 个测试（Core 19、I/O 58、CLI 单元 1、CLI 集成 19、Topology 6、Hamiltonian 7、Conversion Planner 13、xtask 3），格式检查和严格 Clippy 通过，F01–F16 校验通过。`cargo xtask validate-engines` 正确报告三类外部用例因缺少原生工具而 `skipped`；`--require-all` 应按设计返回非零。

M07 发布包生成 `target/package-m07-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `04b5bbda278baaa042d242604122bfeaddab6e2da308a62156df98bd15dbe7a0`；包内校验和全部通过，包含独立验证 ADR、报告、F13–F16 和 OpenMM helper，CLI XYZ 冒烟通过。无 Python 受限 PATH 检查也通过。

E01 加入后，`cargo test --workspace` 通过 134 个测试（Core 19、I/O 58、CLI 单元 1、CLI 集成 19、Topology 6、Hamiltonian 7、Conversion Planner 13、xtask 3、Selection 8），格式检查和严格 Clippy 通过，无 Python 受限 PATH 检查通过。

E01 发布包生成 `target/package-e01-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `c18249413034cf9aab14d2d709b2ea2f9ff210cb4886a5bc79d18a299135ce8f`；包内校验和全部通过，包含 Selection ADR、报告和 F01–F16 样例，CLI XYZ 冒烟通过。

E02 加入后，`cargo test --workspace` 通过 143 个测试（Core 19、I/O 58、CLI 单元 1、CLI 集成 19、Topology 6、Hamiltonian 7、Conversion Planner 13、xtask 3、Selection 8、System Slice 9），格式检查、workspace build、严格 Clippy、F01–F16 样例校验和无 Python 受限 PATH 检查均通过。`cargo xtask validate-engines` 仍因本机缺少原生引擎而报告 `Skipped`。续接基线中的未使用函数警告已消除。

E02 发布包生成 `target/package-e02-accepted/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `4024e679427a6c579183fdf62ce3a4e19fd81bfe1d7e79b279260d04a89b8d30`；包内 53 个 `SHA256SUMS` 条目全部通过，包含 System Slice ADR、报告和 F01–F16 样例，CLI XYZ `inspect`/`validate` 冒烟通过。

### 2026-12-24 外部引擎首次对照

此前“本机缺少原生引擎”的说法不对：GROMACS 2026.3、OpenMM 8.5.2 和 AmberTools `sander` 都在共享目录里，只是不在 `PATH` 中。首次对照三个用例全部失败，由此查出第 5 节 A、B 两组错误。修复后 `cargo xtask validate-engines --require-all` 三个用例全部通过，容差没有改动；147 个 workspace 测试、严格 Clippy、格式检查和 F01–F18 校验通过。

### 2026-12-25 P2 收尾步骤 0

- `SimulationSettings` 拆分 `ForceSwitch` 与 `PotentialSwitch`，LJ 和 Coulomb 势能修正分别记录；OpenMM 的 `useSwitchingFunction` 归为势能切换，GROMACS `force-switch` 单独记录。
- GROMACS MDP 省略 `vdw-modifier` / `coulomb-modifier` 时按默认 `Potential-shift` 解释，读取 `epsilon-r` / `epsilon-rf`（0 表示无穷大），并支持 GROMACS Verlet 对排除对和自相互作用施加的 Coulomb 平移常量。
- 参考求值支持普通截断下的 LJ/Coulomb 势能平移；力切换和势能切换仍明确拒绝。8 原子链的 Coulomb(SR) 回归值为默认 `-5.144051`、`None` `-2.365339` kJ/mol，与 GROMACS 2026.3 一致。
- 转换规划器把力切换、势能平移和 LJ/Coulomb 切换不一致报为 OpenMM `RunSettings` 损失；AMBER 例外对检查改为 proper 二面角端点对的子集。
- 验证：`cargo fmt --all -- --check`、164 个 workspace 测试、严格 Clippy 全部通过；`cargo xtask validate-engines --require-all` 五个真实引擎用例全部通过。

### 2026-12-25 P2 收尾步骤 1

- 将 `crates/mol-io/src/openmm.rs` 拆为 `openmm/reader.rs` 与 `openmm/writer.rs`，新增公开 `OpenMMSystemWriter::write_path`。
- 写出器覆盖 PeriodicBoxVectors、Particles、Constraints、谐和键角、周期扭转、NonbondedForce 0/1/2/4、排除/例外和 CMMotionRemover；浮点使用最短可往返十进制。
- 严格拒绝非 Lorentz–Berthelot 类型对覆盖、普通截断静电、力切换、势能平移、虚拟位点、未知 Force、缺质量/盒/cutoff 和 IR 不一致。
- 新增 4 个 OpenMM 集成测试，覆盖 XML 结构、F10/F19 往返、AMBER 丙氨酸二肽写出和全部直接拒绝路径。
- 真实 OpenMM 8.5.2 对照：丙氨酸二肽写出能量 `-55.794249` kJ/mol、最大力误差 `3.0e-7`；F19 带水体系写出能量 `-15427.530149` kJ/mol、最大力误差 `3.9e-9`。
- 验证：168 个 workspace 测试、格式检查、严格 Clippy、F01–F25 fixture 校验和七个真实引擎用例全部通过。

### 2026-12-25 P2 收尾步骤 2

- 新增 `molecular-sdk::convert`：`load_system`、`prepare_conversion`、`write_prepared_system`，统一加载 AMBER/OpenMM/GROMACS 体系，但当前执行写出只支持 OpenMM System XML。
- AMBER → OpenMM 非周期默认使用 NoCutoff；周期 AMBER 必须显式选择 `--openmm-method reaction-field|pme` 并提供 cutoff，避免猜测 prmtop 未保存的运行设置。
- `mol convert` 新增系统格式路由和 `--coordinates`、`--output-coordinates`、`--mdp`、`--include-dir`、`--allow-loss`、`--openmm-method`、`--cutoff-nm`、`--rf-dielectric`；现有轨迹转换行为不变。
- 计划被阻断时退出码为 4，stderr 列出所需 `--allow-loss`，且 XML/GRO/报告均不创建；多文件先写临时文件，全部写成功后再提交。
- `ConversionRequest` 新增 `coordinates_preserved_separately`；使用 `--output-coordinates` 时不再把坐标视为损失。非周期 AMBER 的 GRO 使用 2 nm 非周期占位盒并明确警告。
- 新增 4 个库级转换测试和 3 个 CLI 测试；真实 OpenMM 转换读回能量 `-55.794249` kJ/mol、最大力误差 `3.0e-7`。
- 验证：176 个 workspace 测试、格式检查、严格 Clippy、F01–F25 fixture 校验和八个真实引擎用例全部通过。

### 2026-12-25 P3 编辑、原生接口与 TRR/DCD

新增内容、外部对照和限制见 [`v0.1/editing.md`](v0.1/editing.md)、[`v0.1/native.md`](v0.1/native.md)，设计见 ADR [010](../decisions/010-merge-and-geometry.md)、[011](../decisions/011-native-interface.md)。

```text
cargo test --offline --workspace                            passed：241 tests，0 failed
cargo clippy --offline --workspace --all-targets -- -D warnings  passed
cargo xtask verify-fixtures                                 F01–F29 passed
cargo xtask validate-native                                 C、C++ 程序带 sanitizer 通过，39 个导出函数与头文件一致
cargo xtask validate-engines --require-all                  37 cases passed
```

### 2026-12-26 PME 参数与跨引擎验收

- `SimulationSettings.pme` 新增 `PmeSettings`：Ewald 系数 β、`nx/ny/nz`、GROMACS `fourierspacing` 和插值阶数；β 与 GROMACS `ewald-rtol`、OpenMM `ewaldTolerance` 按文档公式互换。
- GROMACS MDP 读写 `ewald-rtol`、`fourierspacing`、`fourier-nx/ny/nz`、`pme-order`；OpenMM XML 读写 `alpha`/`ewaldTolerance` 和显式网格，固定记录 5 阶插值。
- 规划器对 OpenMM 无法保留的插值阶数、部分网格和 `fourierspacing` 报 `RunSettings` 损失；AMBER 目标继续明确报告运行设置损失。
- `validate-engines` 新增 7 个 PME 用例：三个网格收敛、三个跨引擎对照和一个 β 负对照。
- 修正 Cephes `p1evl` 实现错误，新增 `erf`/`erfc` 标准值回归；AMBER PME 固定 `skinnb=0`，GROMACS 对照源端和目标端使用相同的 GRO 舍入盒。
- 验证：249 个 workspace 测试、格式检查、严格 Clippy、F01–F29 fixture 校验和原生 C/C++ sanitizer 检查通过。
- 真实引擎：`validate-engines --require-all` 44/44 通过。AMBER ↔ OpenMM 能量差 `0.002921` kJ/mol、最大力差 `0.003399`；AMBER ↔ GROMACS 为 `0.049858` 和 `0.167325`；OpenMM ↔ GROMACS 为 `0.172477` 和 `0.043546`。β 负对照差异 `1.215621` 和 `0.840271`，按预期拒绝。
- PME 冻结容差为能量 `0.25` kJ/mol、力 `0.20` kJ/(mol·nm)，依据是插值阶数 4–6、网格 48/64/96、α 2.9–3.1 的实现级扫描；不是逐例放宽。
- 详细证据见 [`v0.1/pme.md`](v0.1/pme.md)。PME 步骤已验收，下一步进入约束。

### 2026-12-26 约束支持与验收

- GROMACS `apply_mdp` 支持 `h-bonds`/`all-bonds`：转为显式约束并移除对应谐和键项；`h-angles`/`all-angles` 和冲突距离明确拒绝。
- GROMACS 写出器跳过受约束键，把连续 O/H/H 三角形约束还原为 `[settles]`，并在坐标不满足约束时报告最大偏差。
- OpenMM 写出器允许受约束拓扑键没有谐和项；同时保留约束和谐和项时拒绝。
- AMBER 把约束近似为键和平衡长度；缺少力常数时写零占位值，摘要明确提示需要 mdin `ntc`/`ntf`，规划器继续报告 `Constraints` 损失。
- 新增 F30（cutoff + h-bonds）和 F31（PME + h-bonds）样例。
- 验证：256 个 workspace 测试、格式检查、严格 Clippy、F01–F31 fixture 校验和原生 C/C++ sanitizer 检查通过。
- 真实引擎：`validate-engines --require-all` 47/47 通过。`gromacs_h_bonds` 能量/力差 `0.015923`/`0.007419`；`gromacs_to_openmm_constrained` 为 `0.124527`/`0.156955`；错误保留键能项的负对照为 `1196.243624`/`7687.383758`，按预期拒绝。
- 详细证据见 [`v0.1/constraints.md`](v0.1/constraints.md)。约束步骤已验收，下一步进入 improper 重排。

### 2026-12-26 GROMACS LEaP improper 重排与验收

- `gromacs/bonded.rs` 按 `grompp` 实现匹配类型方向、整体反序、improper 首次出现集合和非中心原子排序；`parse.rs` 在默认类型查找阶段应用，显式参数也使用默认类型信息决定重排。
- `preprocess.rs` 为每条数据行记录 `_FF_AMBER_LEAP_ATOM_REORDERING` 状态，支持局部 `#define`/`#undef`；`gromacs/mod.rs` 的旧拒绝已移除。
- 新增 F32/F33：1231 原子 ff14SB 1UBQ，含 1237 个键、2257 个角、4040 个非零 proper 和 216 个 improper。所有成键分项与 GROMACS TPR 逐项一致。
- 验证：261 个 workspace 测试、格式检查、严格 Clippy、F01–F33 fixture 校验和原生 C/C++ sanitizer 检查通过；`validate-engines --require-all` 47/47 通过。
- 真实引擎：GROMACS `Per.-Imp.-Dih.` 为 `30.936199 kJ/mol`，AMBER sander proper 置零后的 `DIHED` 为 `30.936341338458 kJ/mol`，差 `0.000142338458 kJ/mol`；SDK GROMACS improper-only 为 `30.936341338458 kJ/mol`。
- 详细证据见 [`v0.1/improper-reordering.md`](v0.1/improper-reordering.md)。improper 步骤已验收，下一步进入虚拟位点。

### 2026-12-27 CMAP 与验收

- `mol-model` 新增共用网格 `cmap_grids` 和 `PotentialTerm::Cmap`，双三次样条求值并给出解析力；三个读写器、切片、合并和规划器同步支持。
- OpenMM XML 的格点写法按真实 OpenMM 8.5.2 的序列化结果实现；规划器只对 OpenMM 目标拦截奇数网格。
- 新增 F40/F41（ff19SB 丙氨酸二肽）。验证：281 个 workspace 测试、格式检查、严格 Clippy、F01–F41 fixture 校验和原生 C/C++ sanitizer 检查通过；`validate-engines --require-all` 94/94 通过。
- 单独的 CMAP 项：SDK 与 OpenMM 相差 1e-14 kJ/mol 量级，与 sander 相差不超过 6e-7 kJ/mol，与 GROMACS 相差不超过 9e-6 kJ/mol。转置和半圈平移两个负对照均检出。
- 详细证据见 [`v0.1/independent-validation.md`](v0.1/independent-validation.md) 第 10 节。CMAP 步骤已验收，下一步进入真实体系总验收。

### 2026-12-27 真实体系总验收

- 1UBQ + ff19SB + OPC + 0.15 M NaCl（25893 原子，PME）：六个方向、三个含氢键约束用例、slice→merge 和两个负对照全部通过。
- 验证：294 个 workspace 测试、格式检查、严格 Clippy、F01–F43 fixture 校验和原生 C/C++ sanitizer 检查通过；`validate-engines --require-all` 两遍都是 107/107。
- 首次运行失败的 9 个用例，原因在验收代码的引擎设置：GROMACS 单线程单精度累加、sander 的 `opt_infl`、漏掉的库仑换算、约束用例的坐标移动。
- GROMACS 的能量噪声加测了单精度舍入误差，实测约 2.2 kJ/mol（总能约 −2.7×10⁵）。
- 详细证据见 [`v0.1/independent-validation.md`](v0.1/independent-validation.md) 第 11 节。P2 完成。

### 2026-12-27 mmCIF 坐标结构验收

- 新增 CIF 语法层和 `_atom_site`/`_cell`/`_struct_conn` 读写子集，保留作者与规范编号，支持多模型、备选构象、非聚合物 `label_seq_id = .`、二硫键和对称键警告。
- 1UBQ、1HSG、4W53、1CBN、2PTC、1D3Z 与对应 PDB 的原子名、元素、残基、链、插入码和坐标全部一致；1CBN/2PTC 分别检出 3/9 个二硫键。8PHS 的 100011 原子由 Biopython/OpenMM 独立读回。
- 七个条目的 SDK 写出文件均由 Biopython 1.88 和 OpenMM 8.5.2 读回，元数据逐项相同、坐标差为 0。2PTC 作者/规范残基列对调负对照按预期失败。
- 新增 F44/F45（1UBQ、2PTC）。验证：307 个 workspace 测试、格式检查、严格 Clippy、F01–F45 fixture 校验、C/C++ sanitizer 和两个真实文件 ignored 测试通过；`validate-engines --require-all` 107/107（`target/engine-validation-mmcif.{json,md}`）。
- 详细证据见 [`v0.1/mmcif.md`](v0.1/mmcif.md)，设计见 [ADR 012](../decisions/012-mmcif-coordinate-subset.md)。mmCIF 步骤已验收，下一步进入 CHARMM。

## 4. 本轮已完成

按 T05 的第二批顺序完成了 GRO 和 PDB 文本适配器及 CLI 接入：

1. **GRO**：定宽残基/原子/坐标/可选速度解析，三或九项盒矩阵，写出列宽与舍入检查。
2. **PDB**：ATOM/HETATM、链、残基、插入码、MODEL、CRYST1、CONECT 的声明子集，拒绝不同构象静默合并。
3. **CLI**：在 inspect/validate/slice/convert 中按格式分派，不再要求非 XYZ 输入提供 `--xyz-unit`。
4. **样例与回归**：增加手工核对的 GRO/PDB 输入、损坏输入和往返测试，更新能力表。

XTC 本轮还完成：

1. **编解码**：经典 XTC magic 1995、XDR 帧头、盒、坐标、≤9 原子未压缩分支和 >9 原子压缩分支。
2. **量化与诊断**：`--xtc-precision` 按每 nm 刻度记录；拒绝缺失 step/time、速度/力和越界量化。
3. **互读**：F04 由 chemfiles/xdrfile C helper 生成；Rust 全帧哈希与 C 一致，C 也能读取 Rust 输出。

H5MD 本轮还完成：

1. **领域适配**：H5MD 1.0 单粒子组 position/step/time/value，以及固定/可变 cuboid/triclinic box。
2. **单位与流式写**：nm/ps 等显式单位换算；逐帧 resize/write；位置使用 Shuffle + Deflate；盒与位置时间轴硬链接。
3. **互读与诊断**：F05 由 libhdf5 C helper 生成；Rust/C 语义哈希一致；拒绝多粒子组、未知单位、时间轴冲突和截断文件。

PBC 本轮还完成：

1. **坐标变换**：`fractional_coordinates`、`cartesian_coordinates` 和仅折回周期方向的 `wrap_position`。
2. **最小镜像**：`minimum_image`、`minimum_image_between` 和 `minimum_image_distance`；使用倒数向量范数构造穷举边界，在 1,000,000 候选内得到精确最短像。
3. **参考验证**：独立晶格像枚举覆盖偏斜盒、整数周期平移、部分周期、半盒边界和搜索上限。

P2 M01/M02 本轮还完成：

1. **Topology**：定义键、角、proper/improper 二面角、排除、例外、约束和虚拟位点；检查 ID、引用、重复计数、排除/例外冲突和依赖环。
2. **Hamiltonian IR**：保存显式势能项的原子顺序、函数、参数、单位和来源；增加非键组合规则、边界条件、长程静电、截断、切换和介电设置。
3. **参考评估**：实现谐和键、谐和角、周期二面角、LJ126 和 Coulomb 的解析能量与力；二面角力经正、负和跨 ±π 构型有限差分复核。
4. **回归测试**：覆盖四原子链、第二独立分子、跨分子显式非键项、手算能量、有限差分力、非法参数和公开可变状态中的损坏数据。

M03 GROMACS 本轮还完成：

1. **预处理器**：受控 include 根目录、对象宏、条件编译、注释和续行；拒绝路径逃逸、循环和超限输入。
2. **解析与展开**：defaults、atomtypes、分子模板、键/角/二面角、约束、排除、1-4 对和系统实例展开。
3. **IR 物化**：组合规则 1/2/3、显式 LJ/Coulomb、pairtypes/nonbond_params 覆盖、多个二面角势及安全对数上限。
4. **MDP 与回归**：映射必要运行设置；F06–F09 样例和 7 个集成测试覆盖展开、计数、力评估、include 安全、函数拒绝、配对上限和 MDP 冲突。

M04 OpenMM 本轮还完成：

1. **System XML**：使用纯 Rust `roxmltree` 读取序列化 System，明确区分并拒绝 ForceField 模板 XML。
2. **Force 子集**：映射粒子、约束、谐和键/角、周期扭转和 NonbondedForce 方法 0/1/2/4；同一四原子组的多个扭转势保留在 Hamiltonian。
3. **非键与例外**：普通对采用 Lorentz–Berthelot，例外保存显式电荷乘积和 LJ σ/ε；CMMotionRemover 记录为无势能警告。
4. **回归与安全**：F10 样例和 7 个集成测试覆盖计数、力评估、未知 Force、Ewald/LJPME、虚拟位点、参数偏移、损坏 XML 和数量上限。

M05 AMBER 读取本轮还完成：

1. **prmtop**：现代 `%FLAG`/`%FORMAT` 定宽解析、POINTERS、packed 原子索引和 proper/improper 二面角标志。
2. **单位与参数**：键角二面角、电荷、LJ A/B→σ/ε、SCEE/SCNB 倒数缩放及显式 1–4 例外。
3. **inpcrd 与系统组合**：坐标、速度、时间、正交/三斜盒，原子数及 prmtop/inpcrd 盒一致性校验。
4. **回归与安全**：F11/F12 和 7 个集成测试覆盖数值、损坏输入、越界、负周期数及输入/原子/项/非键对上限。

M05 AMBER 写出本轮还完成：

1. **prmtop 写出**：现代 `%FLAG`/`%FORMAT` 定宽输出、单位反转换、packed 索引、排除/1–4 和 LJ A/B 生成。
2. **inpcrd 写出**：坐标、可选速度/时间和正交或 lower-triangular 三斜盒；三斜系统由 inpcrd 保存盒。
3. **严格验证**：检查结构键/拓扑键、1–2/1–3 排除、活动二面角与例外、Coulomb 乘积、LJ 原子类型参数及不可表达设置。
4. **往返回归**：AMBER 集成测试增至 12 个，覆盖结构/拓扑/电荷/坐标/速度/能量/力往返、多项扭转、improper、三斜盒和损失拒绝。

M06 转换规划器本轮还完成：

1. **严格策略**：默认不批准损失；未知关键设置、未批准损失、无效质量、缺盒/缺 cutoff 和设置冲突进入阻断。
2. **目标规则**：分别评估 GROMACS、OpenMM 与 AMBER 的元数据、拓扑、非键、运行设置和坐标可表达性。
3. **报告模型**：输出映射、单位公式、损失、替代方案、稳定问题码、汇总计数和 JSON Serde 表示。
4. **回归测试**：13 个测试覆盖审批、未知设置、组合规则、拓扑分类、确定性、错误输入和 Serde 往返。

M07 独立验证工具本轮还完成：

1. **固定用例**：新增 F13–F16，覆盖 AMBER 4 原子、GROMACS 8 原子和 OpenMM 5 原子单点评估。
2. **原生适配器**：实现 GROMACS `grompp`/`mdrun`/`energy`/`traj`、AMBER 单点 minimization 与 OpenMM C++ helper。
3. **严格比较**：冻结能量/力容差，拒绝长度错误、NaN 和无穷值，并记录首个失败分量。
4. **诚实报告**：JSON/Markdown 记录工具、命令、fixture 哈希、参考/外部值和跳过原因；本机无引擎时全部跳过而不冒充通过。

E01 Selection DSL 本轮还完成：

1. **词法与语法**：支持 name/element/resid、`==`/`!=`、`not`/`and`/`or`、括号、单双引号和转义。
2. **类型与通配符**：强类型 AST、残基 `u32` 校验、`*`/`?` 通配符、名称大小写敏感和元素 ASCII 大小写不敏感。
3. **缺失字段与诊断**：默认报错并给出原子 ID、字段、行列；`Skip` 策略将缺失字段视为不匹配。
4. **版本化词表**：`SELECTION_VOCABULARY_VERSION = 1`，未知 `protein` 等分类明确拒绝；8 个集成测试覆盖语法、求值和错误位置。

E02 System Slice 本轮还完成：

1. **语义重建**：按显式原子顺序重建 Structure、Topology、Hamiltonian 和可选 Frame，保留元数据、参数、来源字符串、step/time/cell。
2. **映射与报告**：输出原子/残基/链双向映射和分类丢失计数；报告支持 Serde JSON 往返。
3. **边界安全**：默认拒绝跨边界成键项和约束；显式丢弃策略记录损失；虚拟位点始终要求完整父节点集合。
4. **回归验证**：9 个集成测试覆盖任意重排、逆置换精确恢复、空选择、完全位于选择外的项、非法输入、所有丢弃类别和 JSON 报告。

2026-12-25 P2 收尾步骤 0 还完成：

1. **运行设置 IR**：拆分力切换和势能切换，分别记录 LJ 与 Coulomb 修正及两个介电常数。
2. **读取与求值**：修正 GROMACS MDP 默认值，读取 `epsilon-r` / `epsilon-rf`，参考求值支持势能平移和 GROMACS Verlet Coulomb 常量。
3. **规划器**：OpenMM 切换/平移损失规则和 AMBER proper 二面角例外对子集检查。
4. **回归与引擎对照**：新增 MDP 默认值、介电常数、势能平移和 AMBER 子集测试；164 个测试、Clippy 和五个引擎用例通过。

2026-12-25 P2 收尾步骤 1 还完成：

1. **模块拆分**：OpenMM reader/writer 分目录，公开 `OpenMMSystemWriter`。
2. **XML 写出**：完整 System、Force、NonbondedForce 属性、粒子/例外/约束和确定性浮点格式。
3. **严格验证**：拒绝 NBFIX、plain cutoff、force switch、potential shift、虚拟位点、未知 Force 和不一致 IR。
4. **回归与引擎对照**：F10/F19 往返、AMBER 丙氨酸二肽写出及拒绝路径测试；168 个测试和七个引擎用例通过。

2026-12-25 P2 收尾步骤 2 还完成：

1. **库级执行**：统一加载、严格规划、仅在执行就绪时写出 OpenMM XML，可另写 GRO 坐标。
2. **CLI 接入**：系统格式识别、损失审批、运行设置选项、转换报告和事务输出。
3. **阻断与报告**：未批准损失不写文件；报告包含完整 plan、losses、warnings 和单独坐标输出。
4. **回归与引擎对照**：4 个库测试、4 个 CLI 测试和一个真实 OpenMM 转换读回用例；176 个测试和八个引擎用例通过。

2026-12-25 P2 收尾步骤 3 及后续还完成：

1. **GROMACS 1–4 修复**：`nrexcl 0` 时把例外对同时写入 `[exclusions]`，避免 GROMACS 在 `[pairs]` 之外重复计算；读取器允许这种冗余排除标记。AMBER 带水二肽转换能量由偏差 `+287.9 kJ/mol` 恢复到 SDK `-9669.566` 附近。
2. **F23 修复**：结构键校验允许 SETTLE H–H 几何约束没有对应化学键；F23 读入再写出通过，真实 GROMACS 能量 `26072.537109 kJ/mol`。
3. **AMBER 目标执行**：接入 prmtop/inpcrd 写出，派生原子名、残基/链和 1–4 缩放；无法表示的 σ 覆盖、约束、虚拟位点和运行设置继续拒绝或要求显式损失许可。
4. **该阶段验证**：185 个 workspace 测试、格式检查、严格 Clippy、F01–F25 fixture 校验和九个真实引擎用例全部通过。

2026-12-25 P2 收尾步骤 4 还完成：

1. **六方向四构型对照**：AMBER → OpenMM、AMBER → GROMACS、GROMACS → OpenMM、OpenMM → GROMACS、GROMACS → AMBER、OpenMM → AMBER 均进入 `validate-engines --require-all` 并通过。
2. **共同子集**：GROMACS ↔ OpenMM 使用 5 原子链和覆盖全体系的 1.4 nm plain-cutoff / NoCutoff 对照，避开两种引擎反应场排除对修正差异；AMBER 目标用例比较前统一库仑常数。
3. **验证**：186 个 workspace 测试、格式检查、严格 Clippy、F01–F25 fixture 校验和三十四个真实引擎用例全部通过。
4. **多构型与负对照**：每个方向覆盖平衡、键拉伸、二面角扭转、非键靠近；1–4 缩放、二面角相位和谐和前因子错误均被验证器拒绝。

PDB 首版默认拒绝同一原子出现多个备选构象，避免未经选择合并坐标。文件级 CRYST1 会继承到没有重复晶胞记录的后续 MODEL。

定向验证和完整 workspace 验证均已通过，最终结果见上一节。

## 5. 缺口清单（2026-12-24 用真实文件和真实引擎核对）

核对方法：同一个丙氨酸二肽（ACE-ALA-NME）由 tleap、OpenMM 8.5.2 生成，另用 GROMACS 2026.3 `pdb2gmx` 生成一份蛋白拓扑，再加 5 个 RCSB PDB（1UBQ、1HSG、4W53、1CBN、2PTC）和 GROMACS 自带的 GRO/XTC。对照数据见 [`v0.1/independent-validation.md`](v0.1/independent-validation.md) 第 4 节。

原有 143 个测试全部通过却没有发现 A、B 两组问题，原因是样例手写、读写器互相往返，同一个误解在两边抵消。以后新增适配器，至少要有一个由真实引擎生成的样例和一个引擎给出的参考值。

### A. 结果错误（2026-12-24 已修）

| 编号 | 问题 | 修复后的验证 |
|---|---|---|
| A1 | 二面角 φ 与 IUPAC 约定差 180° | 丙氨酸二肽二面角能 40.350492 kJ/mol，与 OpenMM 一致；新增约定测试 |
| A2 | AMBER 压缩原子索引错一位，读写两边都错 | 读入 tleap 的 prmtop，能量和力与 sander 一致 |
| A3 | `gen-pairs = yes` 时自动补全 1–4 对 | 去掉 `[pairs]` 后 SDK 951.8365，GROMACS 951.836 kJ/mol |
| A4 | GRO 速度多除以 10（写出时多乘 10）。GRO 的单位就是 nm/ps | `gmx dump` 读 F03 得 1.0 nm/ps，SDK 现在相同 |
| A5 | AMBER 键、角力常数漏了 2 倍（AMBER 用 `K(x−x₀)²`，IR 用 `½k(x−x₀)²`），读写两边都错 | 键、角能量与 sander、OpenMM 一致 |
| A6 | 读 prmtop 时，排除表里的 1–4 对被当成完全排除，1–4 作用丢失 | 丙氨酸二肽读出 41 个 1–4 对，能量与 sander 一致 |
| A7 | 写 prmtop 时，同组多项扭转会让 1–4 重复计算；LJ 系数的顺序不符合 sander 的固定约定 | 写出的丙氨酸二肽由 sander 计算，各能量项与原文件相同，力的差为 0 |

**接口行为变化**：以上修复会改变读入的数值。用旧版 SDK 写出的 prmtop 和带速度的 GRO 是错的，需要重新生成。

### B. 真实文件读写

已修：

- **PDB**：接受声明的 wwPDB 标准记录，忽略本 SDK 不表示的字段，其他记录仍拒绝；重复的 `CONECT` 合并为一个键。1UBQ、1HSG、2PTC 可读，原子数与文件一致。
- **AMBER prmtop**：接受浮点格式的 `DIHEDRAL_PERIODICITY`，正确处理排除表；写出时补齐 sander 必需的字段。
- **GROMACS top**：跳过力场文件开头的 `*` 行；默认允许读取拓扑所在目录及当前目录。
- **GRO**：最后一列坐标没有补齐空格时可以读。
- **带水体系（原 B4）**：非键改为每个原子的电荷、类型加一张类型对表，不再逐对展开。1546 原子的带水丙氨酸二肽，SDK 与 OpenMM 相差 4e-8 kJ/mol；SDK 重写的 prmtop 由 sander 计算，与原文件一致。设计见 [`../decisions/009-pairwise-nonbonded.md`](../decisions/009-pairwise-nonbonded.md)。

- **PDB 备选构象（原 B1）**：默认仍拒绝；`AltLocPolicy` 或命令行 `--altloc highest|标签` 按残基整体选一个构象，每处选择写进报告的 `warnings`。4W53、1CBN 可读，5 个 RCSB 文件全部通过。
- **负残基编号（原 B2）**：残基编号改为有符号整数（`i32`），PDB、GRO、AMBER、GROMACS 和选择语法 `resid == -3` 都支持。
- **GROMACS 类型表（原 B3）**：支持 `[bondtypes]`、`[angletypes]`、`[dihedraltypes]`（通配符、两类型写法、9 型多行叠加，匹配规则按 `grompp` 源码）、`[constrainttypes]`、`[settles]`，以及省略电荷和质量的 `[atoms]`。252 原子蛋白的每个成键分项都与 GROMACS 一致。

还没做：

| 编号 | 格式 | 缺口 |
|---|---|---|
| B3 | GROMACS top | 查表的键和角、自由能 B 态等仍拒绝；1、2 型位置约束和 3、5、8 型二面角已支持（ADR 018）；虚拟位点（`virtual_sites2` 1/2 型、`virtual_sites3` 1–4 型）已验收；ff14SB improper 重排和 CMAP 已支持 |
| B5 | 势能项 | Ryckaert–Bellemans 和位置约束已支持；CMAP 和虚拟位点（2/3 父线性及面外几何、坐标重建与力回传）已通过三引擎验收 |

### C. 功能还没做

- **P2**：六个转换方向的四构型真实引擎对照和三类参数负对照已全部通过。
- **P2 对照范围**：PME、约束、improper 重排、虚拟位点（OPC、TIP4P-Ew、TIP5P）和 CMAP（ff19SB 二肽）步骤，以及 1UBQ + ff19SB + OPC + NaCl 真实体系，均已通过真实引擎验收（107/107）；LJ 的 potential-switch 和 force-switch 已与 GROMACS、OpenMM 对照；库仑切换不支持。
- **P3**：几何命令行（`mol transform`、`mol rmsd`，ADR 010）和系统转换的 C 接口（ADR 011）已完成（2026-12-30）；原生接口没有在 macOS、Windows 上运行过。
- **P4**：LAMMPS。
- **不做**：小分子电荷自动计算。用户：「小分子电荷自动计算 这不是你的」（2026-12-30）。电荷从 SDF、MOL2、`--charges` 或 `LibraryCharges` 来。
- **H5MD**：速度、力、粒子名和键已支持（2026-12-30，ADR 019）；多个粒子组不支持。

### D. 测试与发布

- musl、macOS、Windows 的 CI 结果待确认。本机有 `musl-gcc`，缺 Rust 的 `x86_64-unknown-linux-musl` 目标。
- 解析器模糊测试、属性测试和 `benches/` 已加入（2026-12-30），见 [`v0.1/fuzzing.md`](v0.1/fuzzing.md)。坏的 HDF5 文件仍能让 `hdf5-no-c` 申请几 GB 内存。
- F10、F11 原来真实引擎读不了，已改正，现在 OpenMM 和 sander 都能加载。
- RCSB PDB 文件还没有放进仓库做回归测试；RCSB mmCIF 已加入 F44/F45，真实的 GROMACS、OpenMM、AMBER 文件已加入（F17–F25）。
- 设计稿第 10 节的 F06（损坏输入）、F07（长轨迹）编号已被 GROMACS 样例占用，两边需要统一。
- AMBER 与 SDK 的库仑常数相差约 3.5e-5。验证工具比较前改用 AMBER 的常数，容差没有改动；转换到 AMBER 时总能会带有这个差别，写转换报告时应注明。
- 读取和切片耗时已接近线性：4.8 万原子 0.17 s，48 万原子 1.7 s；5.6 万原子的 AMBER 体系读 0.19 s、写 0.25 s。
- crates.io、GitHub Releases、Homebrew 分发和发布签名都还没做。

## 6. 下一步顺序

[`../plans/next-construction.md`](../plans/next-construction.md) 的第 1–11 步均已完成验收，计划内的步骤做完了。剩下的见第 5 节。

任务状态按项目约定使用：已实现待验证、已验收、受阻。本文件是进度快照；格式能力以 [`../formats/capabilities.md`](../formats/capabilities.md) 为准。
