# 施工计划：补全 P2，再进入 P4

更新：2026-12-28　状态：第 1–11 步全部验收。接手见[工作清单](../../TODO.md)。  
用户要求：「你把施工计划写清楚一点」（2026-12-25）；「你就吧后面施工计划写的详细一点 然后 。。。。 我交给另外一个人写」（2026-12-27）

本文接替 [`p2-writers-and-conversion.md`](p2-writers-and-conversion.md) 的步骤 4。那份计划的步骤 0–3 已完成，只作记录。

## 给接手的人

第 1–11 步已验收，没有做到一半的改动。第 8 步依赖第 5 步和第 6 步的 6.1–6.3，这些前置均已完成。

**先读**：`molecular_sdk.md`（设计稿）、[`current-progress.md`](../reports/current-progress.md)、[ADR 005](../decisions/005-conversion-planner.md)、[ADR 009](../decisions/009-pairwise-nonbonded.md)、[`independent-validation.md`](../reports/v0.1/independent-validation.md) 第 9、10 节。

**环境**（`<gpu-host>`；`openmm_dev` 是生产环境，只读使用，不装包）：

```bash
export PATH=<gmx-prefix>/bin:<conda-env>/bin:$PATH
export CARGO_TARGET_DIR=<本地盘目录>      # 项目在 NFS 上，编译产物要放本地盘
```

本机有：sander、tleap、ParmEd 4.3.1、GROMACS 2026.3、OpenMM 8.5.2、Biopython 1.88、MDAnalysis 2.10.0、mdtraj 1.11.1。没有：CHARMM、NAMD、pmemd、gemmi。

**代码在哪**

| 要改的东西 | 位置 |
|---|---|
| 势能项、参考求值 | `crates/mol-model/src/hamiltonian.rs`，网格在 `cmap.rs` |
| GROMACS | `crates/mol-io/src/gromacs/`：`parse.rs` 读、`bonded.rs` 查类型表、`materialize.rs` 生成 IR、`writer.rs` 写 |
| OpenMM / AMBER | `crates/mol-io/src/openmm/`、`crates/mol-io/src/amber/` |
| 转换规划、损失报告 | `crates/mol-convert/src/planner.rs`、`lib.rs` |
| 切片、合并 | `crates/mol-ops/src/slice.rs`、`merge.rs` |
| 加载、转换、写出的总入口 | `crates/molecular-sdk/src/convert.rs`、`trajectory.rs` |
| 命令行 | `crates/mol-cli/src/workflow.rs`、`report.rs` |
| 真实引擎对照 | `xtask/src/validation.rs`；新用例仿照 `xtask/src/validation/cmap.rs` 单独成文件 |

**试跑脚本**：[`experiments/2026-12-27_step6-probe/`](../../experiments/2026-12-27_step6-probe/)。第 6、8 步引用的数字由这些脚本和 release 版 `mol` 在 2026-12-27 测得。

## 目标

用户拿当前常用的体系（ff14SB/ff19SB 蛋白、TIP3P 或 OPC 水、PME、含氢键约束），能在 GROMACS、OpenMM、AMBER 之间转换，单点能量和力与源引擎一致。存不下的内容必须先得到许可并写进报告。

立项时的五处缺口与当前进度：

| 缺口 | 现在的表现 | 由哪一步解决 |
|---|---|---|
| PME | 参数及跨引擎单点对照已验收 | 第 1 步 |
| 约束 | 含氢键约束转换与单点对照已验收 | 第 2 步 |
| GROMACS 的 ff14SB、ff19SB | ff14SB improper 和 ff19SB CMAP 均已验收 | 第 3、5 步已完成 |
| 四点水（TIP4P-Ew、OPC） | 三引擎对照已验收 | 第 4 步 |
| CMAP（ff19SB、CHARMM） | ff19SB 二肽三引擎对照已验收 | 第 5 步 |

## 总览

| 步 | 内容 | 依赖 | 状态 |
|---|---|---|---|
| 1 | PME 参数与对照 | 无 | 已验收 |
| 2 | 约束 | 无 | 已验收 |
| 3 | improper 重排，读 GROMACS ff14SB | 无 | 已验收 |
| 4 | 虚拟位点 | 1 | 已验收 |
| 5 | CMAP | 3 | 已验收 |
| 6 | 真实体系总验收 | 1–5 | 已验收 |
| 7 | mmCIF | 无 | 已验收 |
| 8 | CHARMM | 5、6.1–6.3 | 已验收（2026-12-28） |
| 9 | 力场赋参（设计稿 P4-01 第一阶段） | 5、8 | 已验收（2026-12-28），[ADR 015](../decisions/015-force-field-assignment.md)、[报告](../reports/v0.1/forcefield.md) |
| 10 | MOL2 和 SDF（P4-03） | 无 | 已验收（2026-12-28），[ADR 016](../decisions/016-mol2-and-sdf.md)、[报告](../reports/v0.1/mol2-sdf.md) |
| 11 | 环境匹配（P4-01 第二阶段） | 9、10 | 已验收（2026-12-28），[ADR 017](../decisions/017-environment-matching.md)、[报告](../reports/v0.1/smirnoff.md) |

第 1–7 步做完，P2 收尾且 mmCIF 坐标结构已验收。LAMMPS、NetCDF 写出、性能优化不在本计划内，见文末。

---

## 第 1 步：PME

**状态（2026-12-26）**：参数模型、GROMACS/OpenMM 读写、规划器损失报告和验证用例已实现；网格收敛、三个跨引擎对照和 β 负对照全部通过，`validate-engines --require-all` 44/44。PME 步骤已验收。

**现状**
- IR 只记“用 PME”和截断，不记精度参数。
- OpenMM 读取器忽略 `ewaldTolerance`、`alpha`、`nx/ny/nz`；写出器固定写 0.0005。
- GROMACS 读取器忽略 `ewald-rtol`、`fourierspacing`、`fourier-nx/ny/nz`、`pme-order`；写出器不写，于是落到 GROMACS 默认值。

**要做**

| 位置 | 改动 |
|---|---|
| `mol-model` `SimulationSettings` | 新增 `pme: Option<PmeSettings>`：Ewald 系数 β（nm⁻¹）、三个方向的网格数、插值阶数，每项都可以缺失 |
| OpenMM 读写 | 读写 `alpha`、`nx/ny/nz`；只有 `ewaldTolerance` 时，按 OpenMM 文档公式算出 β |
| GROMACS 读写 | `ewald-rtol` 与 β 按 `erfc(β·rc) = rtol` 互换；读写网格和阶数 |
| 规划器 | 目标存不下的项（例如 OpenMM 固定 5 阶插值）报 `RunSettings` 损失 |
| `validate-engines` | 新增 PME 用例。AMBER 对照现在写死 `ntb=0`，要加周期 + PME 的输入 |

SDK 不实现 PME，只比较两个引擎。

**容差怎么定**：三个引擎的网格误差不同，不能沿用现有的 1e-5。先让每个引擎用同一份坐标各算两次，一次用默认网格，一次用加密网格，两次的差就是它自己的网格误差。容差取两个引擎误差之和，写进 `independent-validation.md` 并冻结，**然后**才跑跨引擎比较。

**验收**
1. 带水二肽（F21/F22）：AMBER→OpenMM、AMBER→GROMACS、OpenMM→GROMACS 三个方向，能量和力都在冻结的容差内。
2. 负对照：把 β 改 10%、网格不变，比较必须失败。
3. 任一格式读入再写出，PME 参数不变。

## 第 2 步：约束

**状态（2026-12-26）**：GROMACS `h-bonds`/`all-bonds`、SETTLE 还原、OpenMM 受约束键写出和 AMBER 约束近似已实现；F30/F31 真实引擎对照及负对照通过，`validate-engines --require-all` 47/47。约束步骤已验收。

**现状**
- 显式约束（`[constraints]`、`[settles]`、OpenMM `<Constraints>`）能读写。
- `constraints = h-bonds/all-bonds` 没有把键变成约束，读出的键能项比 GROMACS 实际计算的多。
- AMBER 写出器遇到约束直接拒绝。

**要做**

| 位置 | 改动 |
|---|---|
| GROMACS `apply_mdp` | 按 `grompp` 的规则把含氢键或全部键转为约束，去掉对应的键能项；`h-angles`、`all-angles` 报错 |
| AMBER 写出 | 约束写成键加平衡长度，并报告“需要在 mdin 设 `ntc`/`ntf`”。没有力常数的约束（如 SETTLE 水）取不到真实值，需要许可 `Constraints` 损失 |
| OpenMM → GROMACS | 三角形约束的水还原为 `[settles]`，其他约束不变 |

**验收**
1. F23 蛋白加 `constraints = h-bonds`：键能项与 GROMACS 一致。
2. 带约束的带水体系 GROMACS ↔ OpenMM 双向：势能一致；力比较的是约束求解之前的力。
3. 坐标不满足约束长度时，报告给出最大偏差，不拒绝。

## 第 3 步：improper 重排

**状态（2026-12-26）**：已实现并通过真实 GROMACS/AMBER 对照。F32/F33 是 1231 原子 ff14SB 1UBQ；1237 个键、2257 个角、4040 个非零 proper 和 216 个 improper 均与 GROMACS TPR 逐项一致。GROMACS 与 AMBER 原生 improper 能量差 `0.000142338458 kJ/mol`。

**实现**：`gromacs/bonded.rs` 按 `grompp` 源码实现匹配类型方向、整体反序、improper 首次出现集合和非中心原子排序；`parse.rs` 在默认类型查找阶段应用；`preprocess.rs` 逐行记录宏状态；`gromacs/mod.rs` 的旧拒绝已移除。

**验收**：`pdb2gmx -ff amber14sb` 生成 F32/F33；每个成键分项与 GROMACS 一致。tleap 建立同一 ff14SB 体系，映射到相同坐标后，sander proper 置零的 `DIHED` 与 GROMACS `Per.-Imp.-Dih.` 比较通过。详见 [`../reports/v0.1/improper-reordering.md`](../reports/v0.1/improper-reordering.md)。

## 第 4 步：虚拟位点

**进度**：IR 已加入几何、坐标重建和力回传。三套读写器、切片和合并已有改动，尚未完成整体验证。转换规划器仍要求正质量，并将虚拟位点统一判为不支持。下表保留完整范围，逐项状态见[工作清单](../../TODO.md)。

**要做**

| 位置 | 改动 |
|---|---|
| `mol-model` | `VirtualSite` 增加几何：线性组合（权重）、面外（两个权重加叉积系数）。新增两个函数：由父原子算位置，把位点受力分给父原子 |
| 质量检查 | 虚拟位点允许质量为 0，其他原子不变 |
| GROMACS | `[virtual_sites3]` 1 型和 4 型、`[virtual_sites2]` 1 型 |
| OpenMM | `average2`、`average3`、`outOfPlane` |
| AMBER | 识别 EP 原子，按 sander 的固定几何规则换算成权重；写出时反过来 |
| 切片、合并、C 接口 | 切片和合并带上几何；写坐标前可以重算位点位置 |

其他类型（如 GROMACS 3fd、OpenMM localCoords）继续报错。

**验收**
1. 一盒 OPC 水、一盒 TIP4P-Ew 水，由 tleap 生成，三个引擎六个方向，用第 1 步的 PME 设置比较。
2. 比较力之前先统一口径：都用“已分给父原子、位点受力为 0”的力。
3. 五点水 TIP5P 只做 OpenMM 和 GROMACS。
4. 负对照：权重改 1%，比较必须失败。

## 第 5 步：CMAP

**状态（2026-12-27）**：已验收，`validate-engines --require-all` 94/94。证据见 `docs/reports/v0.1/independent-validation.md` 第 10 节。

**开工前的状况**：三个读取器都拒绝。IR 没有这一项。

**要做**

| 位置 | 改动 |
|---|---|
| `mol-model` | 网格表单独存放、多处共用；新增 `PotentialTerm::Cmap`（五个原子、网格编号）；参考求值用双三次插值，给出解析力 |
| GROMACS | `[cmap]`、`[cmaptypes]` |
| OpenMM | `CMAPTorsionForce` |
| AMBER | `CMAP_COUNT`、`CMAP_RESOLUTION`、`CMAP_PARAMETER_*`、`CMAP_INDEX` |
| 其他 | 切片、合并、规划器、三个写出器、`atoms`/`atoms_mut` 同步支持 |

**容易错的地方**
- 网格起点不同：GROMACS 和 AMBER 从 −180° 开始，OpenMM 从 0° 开始。开工时先用一个不对称的小网格在三个引擎里实测确认，再写代码。
- 两个角的行列顺序。同样用不对称网格查。
- 三个引擎求网格导数的方法可能不同，格点之间的能量会有小差别。先在格点上比较，必须一致；再测格点之间的差别，据此定容差。

**验收**
1. ff19SB 丙氨酸二肽由 tleap 生成，sander 与 SDK 的 CMAP 能一致。
2. 六个方向、四组构型，做法与现有用例相同。
3. 负对照：网格转置一次、起点平移半圈一次，比较都必须失败。

## 第 6 步：真实体系总验收

体系：1UBQ + ff19SB + OPC + NaCl，PME，正交盒。2026-12-27 已试跑：25911 原子、74 个 CMAP 项、13 张网格、6160 个水、20 个 Na⁺、20 个 Cl⁻。**6.1–6.7 已于 2026-12-27 完成，107/107 通过，结果见 [`independent-validation.md`](../reports/v0.1/independent-validation.md) 第 11 节。** 以下保留施工前的记录。

### 试跑结果

| 方向 | 结果 |
|---|---|
| AMBER → OpenMM | 能转；参数正确（见 6.7 的参考值） |
| AMBER → GROMACS | 能转但**结果是错的**（6.1）；耗时 67 秒（6.3） |
| OpenMM → GROMACS、OpenMM → AMBER | 报错 `conversion topology and coordinate cells disagree`（6.2） |
| GROMACS → OpenMM | 能转，带着 6.1 的错 |
| GROMACS → AMBER | 报错 `AMBER RESIDUE_CHAINID values must be nonempty ASCII of at most four characters`（6.4） |
| slice + merge | 能转；参数与原体系一致（6.5） |

### 6.1 GROMACS 写出器打乱分子顺序（最先修，结果错误）

- **现象**：tleap 放的离子是 Na⁺、Cl⁻ 交替排列。写出器把相同的分子合并计数，`[ molecules ]` 写成 `M2 20`、`M3 20`，而 GRO 仍是原来的交替顺序。结果 20 个粒子的电荷和 LJ 参数对调，非键能差 26 kJ/mol。`grompp` 只给一条 “20 non-matching atom names” 警告，而验证工具带 `-maxwarn 1`，会放过它。
- **位置**：`gromacs/writer.rs`，`Layout` 构建处的 `molecule_types[*index].count += 1`，以及输出 `[ molecules ]` 的循环。
- **改法**：分子类型仍然去重。另存一个按原子顺序排列的 `Vec<(类型编号, 连续个数)>`，只合并**相邻**的同类分子，`[ molecules ]` 按它输出。
- **同时确认**：每个分子的原子在全局编号里是连续的；不连续时现在应当报错，补测试。
- **测试**：Na、Cl、Na、Cl 四个离子加两个水，写出再读回，逐原子比较电荷、LJ 类型和质量。
- **已验证的依据**：手工把 `[ molecules ]` 改成交替顺序后再读回，非键能差变为 0，参数不同的粒子数为 0。

### 6.2 盒子比较容差比文件精度还紧

- **现象**：GRO 的盒子只有 5 位小数（nm），OpenMM XML 是全精度。规划器按 1e-9 nm 比较，任何非整齐的盒子都过不去。
- **位置**：`mol-convert/src/planner.rs`（`plan` 开头）、`gromacs/writer.rs` 的 `render_gro`、`amber/mod.rs` 的 prmtop/inpcrd 比较，三处都是 `1.0e-9`。
- **改法**：合并模块已有 `CELL_MATCH_TOLERANCE_NM = 1.0e-4`（`mol-ops/src/merge.rs`），把它挪到 `mol-core` 的 `cell.rs`，四处共用。两边在容差内不同时，使用拓扑文件的盒子，并写进 `warnings`。
- **修完之后的预期**：手工把 XML 的盒子改成 GRO 的舍入值后，两个方向都能转。OpenMM → AMBER 另需 `--allow-loss topology-classification`（XML 没有残基信息，属正常损失），sander 总能与原 prmtop 相差 2e-7 kcal/mol。
- **测试**：6.0610867 nm 的盒子经 GRO 舍入后可以转换；相差 0.01 nm 的仍然报错。

### 6.3 写 GROMACS 太慢

- **现象**：25911 原子写 GROMACS 要 62–67 秒，其他方向都在 5 秒内。
- **原因**：`gromacs/writer.rs` 对每个分子都构造一次 `Layout`，把整张 `bond_terms`、`angle_terms`、`dihedral_terms`、`cmap` 克隆一遍（6201 个分子，克隆 6201 次）。`perf` 的热点也是 `PotentialTerm::clone` 和哈希表克隆。
- **改法**：表只建一次，`render_molecule` 接收引用。`render_molecule` 里若还有对全体原子或全体项的扫描，改成按分子建索引。
- **完成条件**：同一体系写 GROMACS 与写 AMBER 耗时同一量级；修改前后输出的 `.top` 除 `[ molecules ]` 外逐字节相同。

### 6.4 GROMACS → AMBER 的链名

- **现象**：GROMACS 读取器把分子名当链名。AMBER 的 `RESIDUE_CHAINID` 只容 4 个字符，超长就整个失败。
- **先查**：是哪个链名超长（SDK 写出的分子名是 `M1`…`M4`，本身不超长）。入口是 `amber/writer.rs` 的 `chain_labels` 和 `gromacs/materialize.rs` 的 `add_chain`；`molecular-sdk/src/edit.rs` 的 `relabel_amber_chains` 也会改链名，编号过万时会超过 4 个字符。
- **改法**：`RESIDUE_CHAINID` 是可选字段。任一链名放不下时整段不写，按 `StructuralMetadata` 损失报告，规划器在写之前就给出。不要截断，截断会让不同的链同名。
- 残基名、原子名超长仍然报错。

### 6.5 切片再合并

- **结论**：参数没有问题。`mol slice` 取出蛋白和其余部分，`mol merge` 合回去，用**同一份原始坐标**算，sander 总能相差 1e-10 kcal/mol 量级。
- **陷阱**：用合并后写出的 inpcrd 算会差 0.21 kcal/mol。写出器用线性权重重算了 EP 坐标，与 tleap 的 EP 最多差 9e-4 Å。验收时两边必须用同一份坐标。
- **要加的用例**：slice → merge → 与原 prmtop 在同一坐标下比较能量和力。

### 6.6 约束与警告

1. **约束**。prmtop 不记录约束（约束写在 mdin 的 `ntc`），所以 AMBER → OpenMM 写出的 XML 约束数为 0，水也是柔性的。拿去直接跑动力学与原模拟不一致。
   - 给 `ConversionOptions` 和 CLI 加 `--constraints none|h-bonds`，默认 `none`，保持现有行为。`h-bonds`：含氢键转成约束，水的三条边都成为约束。
   - 源是 AMBER、体系含氢、又没有给这个选项时，报告里写一条警告。
   - 已有的相关实现：`mol-model` 的 `Constraint`、GROMACS 读取器的 `h-bonds` 处理，见 [`constraints.md`](../reports/v0.1/constraints.md)。
2. **重复警告**。“AMBER virtual site written as an EP atom …” 每个水打印一次，本体系 6160 条。合并成一条并带个数。

### 6.7 验收用例

新建 `xtask/src/validation/protein.rs`，体系在临时目录里由 tleap 现场生成（约 7 秒），不进仓库。

- **输入**：`leap.in` 和 `ubq.pdb`（1UBQ 的 `ATOM` 行）从试跑目录搬到 `tests/fixtures/amber/`，登记进 `manifest.toml`。盒子体积 253.3 nm³，0.15 M 对应 23 对离子，把 `leap.in` 里的 20 改成 23；原子数会随之略变。
- **不要登记 inpcrd 的校验和**：`addIonsRand` 每次位置不同（实测 prmtop 可重复，inpcrd 不可重复）。每次运行把实际校验和写进报告。
- **水必须先校正成刚性**：tleap 的水 O–H 长度有 1e-4 nm 的偏差，而 sander 按角平分线、OpenMM/GROMACS 按线性权重放 EP，只有严格刚性时两者一致。做法见 `rigid_water.py`，改写成 Rust 放进用例。
- **GROMACS 坐标必须用 TRR**（`gromacs_external_paths_with_trr`）：GRO 只有 0.001 nm，本体系因此多出约 600 kJ/mol。
- **库仑常数**：AMBER 与 SDK 不同，沿用 `scale_coulomb`，否则总能差约 11 kJ/mol。
- **力的口径**：涉及 AMBER 时，水比较分子净力和净力矩，蛋白和离子逐原子比较；OpenMM ↔ GROMACS 全部逐原子比较。沿用 `finish_vs_amber_rigid_water_case` 的分法。

修好 6.1 之前就能达到的水平（sander 对 OpenMM，β = 3.0 nm⁻¹，网格 64×64×72，5 阶，截断 0.9 nm）：

| 量 | 水未校正 | 水校正成刚性 |
|---|---:|---:|
| 总能差（总量约 −275100 kJ/mol） | 3.5 kJ/mol | 0.60 kJ/mol |
| 蛋白和离子最大力差 | 未测 | 0.018 kJ/(mol·nm) |
| 水分子净力最大差 | 未测 | 0.011 kJ/(mol·nm) |

**容差**：小水盒用的 0.25 kJ/mol 不适用于这个体系。先测两种噪声再定：每个引擎自己用两套网格各算一次；把坐标按 inpcrd 的精度（1e-8 nm）随机扰动后重算。容差取两个引擎噪声之和，写进报告冻结，然后再跑跨引擎比较，失败后不放宽。

**用例清单**

| 用例 | 数量 |
|---|---|
| 六个方向，PME，无约束 | 6 |
| GROMACS `h-bonds` → OpenMM；AMBER（`--constraints h-bonds`）→ OpenMM / GROMACS | 3 |
| slice + merge 后的 sander 对照 | 1 |
| 负对照：交换一个 Na⁺ 和一个 Cl⁻ 的参数（对应 6.1），必须检出 | 1 |
| 负对照：把一个残基的 CMAP 换成另一张网格，必须检出 | 1 |

**耗时与内存**：用 release 版测读、转换、写三段的耗时和峰值内存，写进报告。现有数值：除写 GROMACS 外都在 5 秒内，峰值 39–81 MB。

**完成标准**：用例全部通过；README 的限制一节、进度、能力表、CHANGELOG 更新；P2 标为完成。

---

## 第 7 步：mmCIF

**状态（2026-12-27）**：已验收。CIF 语法层、`_atom_site`/`_cell`/`_struct_conn` 读写、多模型、备选构象、作者/规范编号、CLI 与 C ABI 接入完成。六个 RCSB 条目与 PDB 对照通过，七个条目由 Biopython 1.88/OpenMM 8.5.2 外部读回通过；2PTC 作者/规范残基列对调负对照检出。证据见 [`../reports/v0.1/mmcif.md`](../reports/v0.1/mmcif.md)，设计见 [`../decisions/012-mmcif-coordinate-subset.md`](../decisions/012-mmcif-coordinate-subset.md)。

RCSB 的新条目和大结构只提供 mmCIF，PDB 格式存不下。只做坐标结构，不做化学组件字典和对称操作展开。

### 7.1 语法层

新建 `crates/mol-io/src/mmcif/`，`tokenizer.rs` 只管 CIF 语法，与分子无关：

- `data_`、`loop_`、`_类别.字段`、`#` 注释；关键字和字段名不分大小写。
- 三种字符串：单引号、双引号、行首 `;` 的多行文本。引号只有后面跟空白才算结束，例如 `'O5''` 是合法的。
- 不带引号的 `?` 是未知，`.` 是不适用；带引号的 `'?'` 是普通文本。两者要区分。
- 列的顺序不固定，必须按表头取列，不能按位置。
- 一个文件有多个 `data_` 块时报错并列出块名。
- 错误信息带行号，沿用 `Diagnostic`。

### 7.2 读取

| 类别 | 用途 |
|---|---|
| `_atom_site` | 原子、残基、链、坐标、占有率、备选构象、模型号 |
| `_cell` | 盒子，单位 Å 和度；全部缺失或为 1×1×1 时当作无盒，规则与 PDB 读取器一致 |
| `_struct_conn` | `covale*` 和 `disulf` 转成键；`metalc`、`hydrog` 等不转，计数写进警告 |

- **编号**：默认用作者编号（`auth_asym_id`、`auth_seq_id`、`auth_comp_id`、`auth_atom_id`），与 PDB 文件一致；作者字段缺失时用 `label_*`。规范编号也要保留：`ParticleMetadata` 加一个可选字段，存 `label_asym_id`、`label_seq_id`、`label_entity_id`。
- **多模型**：`pdbx_PDB_model_num` 每变一次就是一帧。各模型的原子必须相同，不同则报错。
- **备选构象**：`AltLocPolicy`、`AltLocChoice` 和挑选逻辑从 `pdb.rs` 挪到公共模块，两种格式共用。标签和插入码超过一个字符时报错。
- **对称键**：`_struct_conn` 两端的 `symmetry` 不同，说明键连到另一个晶胞的分子，不转成键，写进警告。
- **读取方式**：`_struct_conn` 可能排在 `_atom_site` 后面，因此整个文件读入内存再处理，大小上限沿用 OpenMM、AMBER 读取器的默认值。能力表里“流式”写“否”。

### 7.3 写出

- 字段与读取一致；坐标用能还原原值的最短小数，不截到 3 位。
- 有规范编号就写，没有就用作者编号填 `label_*`；含空格或引号的值要加引号。
- 键写进 `_struct_conn`，类型 `covale`。速度、力、时间存不下，走现有的 `--drop` 流程。

### 7.4 接入

- `format.rs`：`Format::Mmcif`，扩展名 `cif`、`mmcif`，内容识别 `data_` 开头。
- `molecular-sdk/src/trajectory.rs`：`open_trajectory`、`TrajectoryFileWriter` 和 `each_writer!` 宏。
- `mol-cli`：`report.rs` 的 `ConversionFormat`、`workflow.rs` 的 `format_unit` 和各处按 `Format` 分派的判断。编译器会指出漏掉的 `match`，但 `if input == Format::Pdb …` 这类判断不会报错，要用 `grep "Format::Pdb"` 逐个看。
- C 接口按扩展名识别格式，不用新增函数，在 `validate-native` 里加一个读 `.cif` 的检查。

### 7.5 验收

测试文件（从 `https://files.rcsb.org/download/<编号>.cif` 下载，2026-12-27 实测）：

| 条目 | `_atom_site` 行数 | 用来测什么 |
|---|---:|---|
| 1UBQ | 660 | 基本情况；58 个水的规范链名与作者链名不同 |
| 1HSG | 1686 | 配体、两条链 |
| 4W53 | 1521 | 166 行带备选构象 |
| 1CBN | 777 | 276 行带备选构象；二硫键 |
| 2PTC | 2241 | 13 行带插入码；全部原子的链名、1787 行的残基号与作者编号不同；二硫键 |
| 1D3Z | 12310 | 10 个模型，每个 1231 原子 |
| 8PHS | 10 万以上 | 超过 PDB 的 99999 上限；PDB 格式无法对照，只与独立程序比较 |

1. 前六个条目与对应 PDB 读出的原子名、元素、残基、链、坐标逐项相同。**原子序号不能直接比**：PDB 的 `TER` 占一个序号，1UBQ 第一个水在 PDB 里是 604，在 mmCIF 里是 603。
2. 键不与 PDB 比较：PDB 的 `CONECT` 含配体内部键，`_struct_conn` 没有。二硫键单独核对。
3. 写出的文件由 Biopython `MMCIFParser` 和 OpenMM `PDBxFile` 读回，原子数、名称、坐标一致。
4. 语法测试：三种引号、多行文本、`?` 与 `.`、列顺序打乱、截断文件、多数据块。
5. 负对照：把一个条目的 `auth_seq_id` 和 `label_seq_id` 两列对调，比较必须失败。
6. 1UBQ、2PTC 进仓库当样例，其余在报告里登记校验和。

---

## 第 8 步：CHARMM

**状态（2026-12-28）**：已验收，证据见 [`charmm.md`](../reports/v0.1/charmm.md)。与下文不同的一点：`CustomNonbondedForce` 能写也能读。

目标：读 PSF + 参数文件，以及 GROMACS 的 CHARMM 拓扑，转到 GROMACS 和 OpenMM；再支持 AMBER 的 CHAMBER 格式。按 8.1 → 8.5 的顺序，每一小节单独可验收。

### 8.1 两个新势能项

| 项 | 能量 | IR 里的约定 |
|---|---|---|
| `UreyBradley { atoms: [3], … }` | 1–3 距离的谐振子 | `½k(r−r₀)²`，kJ/(mol·nm²) |
| `ImproperHarmonic { atoms: [4], … }` | improper 角的谐振子 | `½k(ψ−ψ₀)²`，角度差折回 (−π, π] |

- Urey–Bradley 单独成项，不写成 `BondHarmonic`：否则 1–3 原子对会被当成化学键，影响排除表、分子划分和约束。
- CHARMM 和 AMBER 用 `K(x−x₀)²`，转成 IR 要乘 2；GROMACS 用 `½k`，不用乘。这个错以前出现过（进度报告 A5）。
- 不同的 1–4 LJ 参数不用新增类型，现有的显式 1–4 例外可以存。
- **要同步改的地方**：`hamiltonian.rs` 的 `atoms`、`atoms_mut`、`validate_parameters`、`evaluate`；切片的 `DroppedTerms` 和重建循环；`ConversionSummary` 与规划器；三个写出器。写出器遇到不支持的新项必须报错，不能跳过。
- **测试**：有限差分力；ψ₀ = 180° 附近跨越边界时能量连续。

### 8.2 GROMACS `charmm27.ff`

先做这一步，因为 GROMACS 自己能给参考值。

- `[ angles ]` / `[ angletypes ]` 5 型：`θ₀ kθ r₁₃ k_UB`，拆成角和 Urey–Bradley 两项；`k_UB` 为 0 时只产生角。写出时合回 5 型。
- `[ dihedrals ]` / `[ dihedraltypes ]` 2 型：谐和 improper。类型匹配和通配规则按 `grompp` 源码，参考 `bonded.rs` 里已有的写法。
- `[ pairtypes ]` 的 1–4 LJ 不等于普通 LJ 乘系数，确认 `gen-pairs` 与 `[ pairtypes ]` 的优先级。
- **样例**：`gmx pdb2gmx -ff charmm27 -water none -ignh` 处理 1UBQ，再用 `grompp -pp` 展开。实测得到 1237 个键、2257 个 5 型角、3293 个 9 型和 204 个 2 型二面角、3264 个 1–4 对、74 个 CMAP。现在的 SDK 在 5 型角处报错。
- **验收**：每个能量分项（Bond、U-B、Proper、Improper、CMAP、LJ-14、Coulomb-14、LJ、Coulomb）与 `gmx energy` 比较；GROMACS → OpenMM 能量和力在容差内。

### 8.3 PSF 与参数文件

新建 `crates/mol-io/src/charmm/`：

- **`psf.rs`**：标题行标志 `EXT`、`CMAP`、`XPLOR`、`AUTOG`；段 `!NATOM`、`!NBOND`、`!NTHETA`、`!NPHI`、`!NIMPHI`、`!NCRTERM`（每项 8 个原子编号）。`!NUMLP` 非零、`DRUDE`、`CHEQ` 报错。类型写成数字的旧 PSF（没有 `XPLOR`）需要 RTF 才能还原，先报错。
- **`parameters.rs`**：读 `.prm` 和 `.str`。`!` 注释、行尾 `-` 续行、不分大小写。段 `BONDS`、`ANGLES`（第 6、7 列是 Urey–Bradley）、`DIHEDRALS`（同一组原子可有多行）、`IMPROPER`、`CMAP`、`NONBONDED`（第 5–7 列是 1–4 参数）、`NBFIX`。
- `.str` 里的 `read rtf card`、`read para card` 块要读；`set`、`if` 等脚本语句不解释。只允许 `toppar_water_ions.str` 实际用到的写法，其余报错并给行号，不猜。
- **单位**：kcal/mol → kJ/mol；Å → nm；`Rmin/2` → σ（`σ = 2·(Rmin/2)·2^(−1/6)`）；ε 在文件里是负数。
- **1–4**：所有 1–4 对都算，静电系数为 1；已是 1–2 或 1–3 的（环）不算。
- **CMAP**：参数文件从 −180° 开始，φ 为外层，按第 5 步的结论转成 IR；用 OpenMM 的 CMAP 能量核对，不凭文档。
- **坐标**：读 `.crd`（普通和 EXT 两种列宽）。PDB 坐标已支持。
- **入口**：PSF 需要多个参数文件，给 `SystemLoadOptions` 加参数文件列表，CLI 加可重复的 `--parameters`。`SystemFormat` 加 `CharmmPsf`，只读；规划器遇到把它当目标时直接拒绝。

**样例**：本地已有的 CHARMM-GUI 体系 `<local-dataset>/charmm-gui-9714394235/`（只读，不要拷进仓库）。用 `step1_pdbreader.psf/.crd`：8647 原子，纯蛋白，CHARMM36m。进仓库的小样例另外生成，参数许可先标“待确认”。

**参考值**（无截断，由 `charmm_reference.py` 算出；sander 一列由同一脚本写出的 CHAMBER prmtop 算出，已换算成 kJ/mol）：

| 分项 | OpenMM | sander |
|---|---:|---:|
| 键 | 2485.3480 | 2485.348 |
| 角 | 4161.7582 | 4161.758 |
| Urey–Bradley | 452.3601 | 452.360 |
| 二面角 | 20050.6157 | 20050.616 |
| 谐和 improper | 50.8560 | 50.856 |
| CMAP | 358.9961 | 358.996 |

两个引擎的成键项一致，可以直接当作 SDK 的对照目标。

### 8.4 写到 OpenMM

- Urey–Bradley：第二个 `HarmonicBondForce`，`name="urey_bradley"`。读取器只认这个名字；没有名字的仍按普通键处理，在能力表里写明。
- 谐和 improper：`CustomTorsionForce`。能量表达式照抄 OpenMM 自己的 `CharmmPsfFile` 生成的那一条（用 `XmlSerializer` 导出来看），读取器只接受完全相同的表达式，其他自定义表达式报错。
- **NBFIX**：C36m 蛋白就有一条（`NC2`–`OC`，精氨酸对羧基），带这两种残基的蛋白都会用到，不能跳过。`NonbondedForce` 存不下，要写 `CustomNonbondedForce`，A/B 系数放进二维表，写法同样照抄 `CharmmPsfFile`；此时 `NonbondedForce` 只管静电和 1–4 例外，粒子的 ε 置零，否则 LJ 会算两遍。
- `CustomNonbondedForce` 只写不读，读取其他来源的仍然报错。
- XML 的写法一律先让真实 OpenMM 导出一份再照着写。第 5 步就是凭猜写错过，自己写自己读的测试查不出来。

### 8.5 AMBER 的 CHAMBER 格式

- 读：`CTITLE`、`FORCE_FIELD_TYPE`、`CHARMM_UREY_BRADLEY*`、`CHARMM_NUM_IMPROPERS`、`CHARMM_IMPROPERS`、`CHARMM_IMPROPER_*`、`LENNARD_JONES_14_ACOEF/BCOEF`、`CHARMM_CMAP_*`。目前 `prmtop.rs` 的 `materialize` 遇到 `CTITLE` 和 `LENNARD_JONES_14_*` 直接拒绝。
- 写：体系含 Urey–Bradley 或谐和 improper 时写 CHAMBER 格式，否则写普通格式，不改变现有输出。
- 做完之前，规划器对 CHARMM → AMBER 报 blocker。
- **验收**：`charmm_reference.py` 写出的 `ch.prmtop` 读入再写出，sander 各分项不变；六个方向的能量和力在容差内。

### 8.6 总验收

| 用例 | 内容 |
|---|---|
| 分项能量 | PSF 读入后与上表逐项比较 |
| 转换 | PSF → GROMACS、OpenMM、AMBER；GROMACS ↔ OpenMM ↔ AMBER 六个方向；每个方向四种构型 |
| force-switch | GROMACS，1.0 → 1.2 nm，参考求值已支持；OpenMM 没有原生的 LJ force-switch，按 `RunSettings` 损失报告 |
| 负对照 | 去掉 Urey–Bradley；improper 的 ψ₀ 加 10°；去掉 NBFIX；把 1–4 LJ 换成普通 LJ。四个都必须检出 |

坐标取 1/256 nm 的整数倍再比较（见 `xtask/src/validation/cmap.rs` 的 `round_to_shared_precision`），否则键力常数会把坐标舍入放大到超过容差。

**限制**：本机没有 CHARMM 和 NAMD。报告里写明参考值来自 OpenMM、GROMACS 和 sander（经 ParmEd 转换），没有与 CHARMM 本身比较。

---

## 每一步都要做到

1. 先生成真实引擎的样例和参考值，再写代码。
2. 写出器必须由真实引擎读回，不能只靠自己写、自己读。
3. 每个新功能至少一个负对照：故意改错参数，比较必须失败。
4. 容差在跑比较之前定好，依据是实测噪声；失败后不放宽。
5. 读不懂的内容报错，不丢弃，不猜。
6. 跑完整检查（命令见 [STATE.md](../../STATE.md)）：测试、Clippy、`verify-fixtures`、`validate-native`、`validate-engines --require-all`。
7. 同一步更新 `current-progress.md`、能力表、CHANGELOG 和 `STATE.md`，再写回项目目录。

## 什么情况要停下来问用户

- 需要改动已发布接口的含义，而不只是新增字段。
- 引擎结果对不上，查完仍说不清原因。

其他事自己定，写进 ADR。

## 不在本计划内

| 内容 | 原因 |
|---|---|
| LAMMPS | 本机没有 LAMMPS，写了也无法对照 |
| AMBER NetCDF 轨迹写出 | 读取已于 2026-12-28 完成（ADR 013） |
| 自由能 B 态 | 与 A 态不同时继续报错；位置约束已于 2026-12-28 完成（ADR 018） |
| 性能优化 | 设计稿 P4-05，等格式稳定 |
| macOS、Windows、musl | 要靠 CI，目前没有运行过 |
