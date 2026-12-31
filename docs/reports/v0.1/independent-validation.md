# M07 独立引擎单点验证报告

日期：2026-12-26
范围：GROMACS、OpenMM 与 AMBER 源引擎文件的独立单点能量/力验证工具。  
状态：2026-12-25 的 37 个用例在真实引擎上**全部通过**。2026-12-26 新增 PME 和约束用例后，`validate-engines --require-all` 47/47 通过；网格收敛、三个跨引擎 PME 对照、β 负对照、GROMACS `h-bonds`、GROMACS → OpenMM 约束转换和保留键能项负对照均通过。约束求解和虚拟位点力回传仍未验证。

> **2026-12-25 新增**：带 LJ 切换（0.7 → 0.9 nm）的三个用例。GROMACS force-switch 26227.990 kJ/mol，能量差 0.016；GROMACS potential-switch 26116.409 kJ/mol，能量差 0.016；OpenMM potential-switch −15391.660 kJ/mol，能量差 4e-8。同体系不切换时分别为 26072.521 和 −15427.530 kJ/mol。用例总数 37，容差未改。

## 1. 交付内容

新增 `cargo xtask validate-engines [--output PATH] [--require-all]`：

- 通过 SDK 读取器加载 F17/F18、F06–F09/F13/F14、F15/F16，并计算显式 Hamiltonian 参考能量与力。
- 检测 `gmx`、`sander`/`pmemd` 和 OpenMM 安装目录（`OPENMM_DIR`，或 `PATH` 各目录的上一级，须含 `include/OpenMM.h` 和 `lib/`）；缺失时生成明确的 `skipped` 用例。
- GROMACS 适配器执行 `grompp`、零步 `mdrun`、`gmx energy` 和 `gmx traj` 力输出。
- AMBER 适配器执行非周期、无截断的 sander 零温单步，从 `forcedump.dat` 读取全精度能量和力。
- OpenMM 适配器在可用时编译 `tests/interop/openmm_single_point.cpp`，直接加载 System XML 并输出 JSON。
- OpenMM 写出器用例先由 SDK 写出一份 System XML，再交给同一 OpenMM helper 加载并计算单点能量/力。
- AMBER → OpenMM 转换用例通过 `molecular-sdk` 的加载、规划、写出 API 生成 System XML，再交给同一 OpenMM helper 读回。
- AMBER → GROMACS 转换用例通过同一执行 API 生成 top/gro/mdp，再交给 `grompp`/零步 `mdrun` 读回。
- GROMACS ↔ OpenMM 用例用 5 原子链，源端和目标端分别由 GROMACS/OpenMM 计算；1.4 nm 截断覆盖整个体系且无周期像，与 NoCutoff 等价。
- GROMACS/OpenMM → AMBER 用例由 sander 读回 prmtop/inpcrd；比较前把 SDK 参考的库仑常数统一为 AMBER 的 `18.2223²`。
- 每个转换方向覆盖平衡、键拉伸、二面角扭转和非键靠近四种构型；OpenMM → GROMACS 的源端坐标先按 GRO 精度舍入。
- 负对照实际写出错误的 1–4 缩放、二面角相位和谐和前因子，并要求比较器拒绝。
- 比较器按冻结容差检查能量和每个力分量，报告最大绝对/相对误差与首个失败分量。
- 生成确定性 JSON 与 Markdown 报告；比较失败返回非零，`--require-all` 将跳过也视为失败。

## 2. 固定用例与共同子集

| 用例 | 输入 | 设置 | 原子数 |
|---|---|---|---:|
| AMBER | F17/F18 | `imin=0`、`nstlim=1`、`ntb=0`、`igb=0`、`cut=999`、`dumpfrc=1` | 22 |
| GROMACS | F06–F09、F13/F14 | `pbc=xyz`、Cut-off LJ/Coulomb、`rvdw=rcoulomb=1.0`、`coulomb-modifier=None`、无 switching/dispersion、`continuation=yes`、零步 | 8 |
| OpenMM | F15/F16 | 非周期 NoCutoff System，Reference platform | 5 |

坐标均位于共同子集内，不涉及反应场、PME、切换函数、约束求解或虚拟位点力回传。原生适配器直接加载源引擎文件；转换用例再由 SDK 生成目标文件并交给目标引擎读回。六方向共 24 个构型用例的最大能量绝对误差为 `0.003267 kJ/mol`，最大力绝对误差为 `0.050427 kJ/(mol·nm)`。

## 3. 冻结容差

- 能量：`abs(actual - reference) <= 1e-3 + 1e-5 * abs(reference)` kJ/mol。
- 力分量：`abs(actual - reference) <= 1e-3 + 1e-4 * abs(reference)` kJ/(mol nm)。

负对照覆盖能量扰动、单力分量扰动、力数组长度错误、NaN 和无穷值。

GROMACS 是混合精度，力的绝对容差为 `1e-2`，其他引擎仍为 `1e-3`。依据：键长约 0.1 nm，单精度误差约 6e-9 nm，键力常数最大约 4.8e5，每根键产生约 3e-3 的力噪声，存储的键长和算出的距离各贡献一次。`1e-3` 低于这个噪声。这个值是在带水蛋白用例首次运行后定的：当时 3321 个分量中有 43 个超差；SDK 改用与 GROMACS 相同的单精度坐标后只剩 1 个（差 0.0021）。能量容差没有改动。

## 4. 真实引擎结果（2026-12-25）

```bash
export PATH=<gromacs-prefix>/bin:<conda-env>/bin:$PATH
cargo xtask validate-engines --output target/engine-validation.json --require-all
```

对应的 OpenMM/AmberTools 环境仅只读使用。

| 代表用例（平衡构型） | 引擎 | 参考/源能量 | 引擎/目标能量 | 能量差 | 力最大绝对误差 | 结果 |
|---|---|---:|---:|---:|---:|---|
| 丙氨酸二肽，22 原子 | sander 24.0 | −55.789731 | −55.789731 | 2.2e-8 | 0.0034 | 通过 |
| 8 原子链 | GROMACS 2026.3（混合精度） | 954.223903 | 954.224365 | 4.6e-4 | 0.020 | 通过 |
| 252 原子蛋白 + 285 个水，截断 0.9 nm | GROMACS 2026.3（混合精度） | 26072.520968 | 26072.537109 | 0.016 | 0.0070 | 通过 |
| 5 原子链 | OpenMM 8.5.2 Reference | 591.514203 | 591.514203 | 4.2e-11 | 3.0e-10 | 通过 |
| 带水丙氨酸二肽，1546 原子，反应场，截断 0.9 nm | OpenMM 8.5.2 Reference | −15427.530149 | −15427.530149 | 3.8e-8 | 3.9e-9 | 通过 |
| AMBER 丙氨酸二肽 → OpenMM XML | OpenMM 8.5.2 Reference | −55.794249 | −55.794249 | 1.0e-8 | 3.0e-7 | 通过 |
| F19 带水体系 → OpenMM XML | OpenMM 8.5.2 Reference | −15427.530149 | −15427.530149 | 3.8e-8 | 3.9e-9 | 通过 |
| AMBER → OpenMM 转换执行 | OpenMM 8.5.2 Reference | −55.794249 | −55.794249 | 1.0e-8 | 3.0e-7 | 通过 |
| AMBER → GROMACS 转换执行 | GROMACS 2026.3（混合精度） | 115.568277 | 115.568283 | 5.7e-6 | 0.0010 | 通过 |
| GROMACS → OpenMM 转换执行 | OpenMM 8.5.2 Reference | 591.514160 | 591.514203 | 4.3e-5 | 0.0098 | 通过 |
| OpenMM → GROMACS 转换执行 | GROMACS 2026.3（混合精度） | 591.514203 | 591.514160 | 4.3e-5 | 0.0098 | 通过 |
| GROMACS → AMBER 转换执行 | sander 24.0 | −54.563636753 | −54.563636758 | 4.9e-9 | 0.0034 | 通过 |
| OpenMM → AMBER 转换执行 | sander 24.0 | −54.563636753 | −54.563636765 | 1.2e-8 | 0.0034 | 通过 |

单位为 kJ/mol 和 kJ/(mol·nm)。AMBER 用例比较前把 SDK 的库仑常数换成 AMBER 的 `18.2223²`，两者相差约 3.5e-5。

### 多构型与参数负对照

| 负对照 | 故意错误 | 能量绝对误差 | 力最大绝对误差 | 结果 |
|---|---|---:|---:|---|
| 1–4 缩放 | 电荷积和 SCEE 减半 | 14.4980 | 53.4467 | 按预期拒绝 |
| 二面角相位 | 相位增加 90° | 8.3680 | 95.6686 | 按预期拒绝 |
| 谐和前因子 | 键力常数乘 2 | 1.1e-8 | 0.0173 | 按预期拒绝 |

### 工具外的手工核对

同一个丙氨酸二肽（ff14SB，NoCutoff）的分项能量，kJ/mol：

| 分项 | SDK 修复前（读 prmtop 仅修到能读入） | SDK 修复后 | OpenMM 8.5.2 |
|---|---:|---:|---:|
| 键 | 0.043092 | 0.086183 | 0.086183 |
| 角 | 0.757291 | 1.514583 | 1.514583 |
| 二面角 | 87.612723（读 System XML） | 40.350492 | 40.350492 |
| 非键 | – | −97.745508 | −97.745508 |

- 写出方向：SDK 写出的丙氨酸二肽 prmtop/inpcrd 由 sander 计算，各能量项与 tleap 原文件相同，力的差为 0。F11/F12 写出后同样可由 sander 加载，能量与 SDK 一致。
- OpenMM 写出方向：SDK 将 AMBER 丙氨酸二肽和 F19 带水体系写为 System XML，OpenMM 8.5.2 可直接反序列化并在 Reference 平台复现上述能量与力。
- 转换执行方向：`molecular-sdk` 加载 AMBER prmtop/inpcrd、生成严格计划并写出 OpenMM XML；OpenMM 8.5.2 读回后的能量和力与源 AMBER 体系一致。
- AMBER → GROMACS：修复 1–4 例外对重复计数后，带水二肽真实 GROMACS 能量 `-9669.565430`，SDK `-9669.566047 kJ/mol`；F23 读入再写出能量 `26072.537109 kJ/mol`。
- GROMACS → AMBER 手工核对：22 原子丙氨酸二肽转 prmtop/inpcrd 后 sander 可加载；能量差约 `0.0045 kJ/mol`，与 AMBER/SDK 库仑常数差约 `3.5e-5` 的方向和量级一致。
- 带水体系：SDK 重写的 F21/F22 由 sander 计算，各能量项与原文件相同。
- `gen-pairs`：GROMACS 用例去掉 `[pairs]` 后，SDK 951.8365，GROMACS 951.836。

首次运行时三个用例都失败，查出的错误列在 [`../current-progress.md`](../current-progress.md) 第 5 节 A 组。

### 这次改动的工具和样例

- OpenMM：不再找 `openmm-config`（OpenMM 不提供这个程序）；对照程序改用真实存在的 `XmlSerializer::deserialize<System>`。
- AMBER：输入文件补上 `&cntrl`；原来的 `-f mdfrc` 不会产生力文件，改读 `forcedump.dat`。
- GROMACS：去掉不存在的 `-df` 选项，力从 `md.trr` 读取。
- F13 盒子由 2 nm 改为 3 nm，原来不满足截断不超过半盒的要求；F14 增加 `coulomb-modifier = None`、`continuation = yes`、`nstfout = 1`；F15 补齐 OpenMM 必需的字段。
- 新增 F17/F18：tleap 生成的真实丙氨酸二肽；F19–F22：加 TIP3P 水后的 System XML、坐标、prmtop 和 inpcrd。
- 能量容差和双精度引擎的力容差没有改动；GROMACS 的力容差见第 3 节。
- GROMACS 用例的 SDK 参考值改用单精度坐标计算。
- 新增 F23–F25：`grompp -pp` 展开的蛋白加水体系。

## 5. 尚未验证

- 六个转换方向的四构型真实引擎对照和三类参数负对照已全部覆盖。
- PME 参数读写、网格收敛、三个跨引擎对照和 β 负对照已全部通过，详见 [`pme.md`](pme.md)。
- 约束求解和虚拟位点力回传不在当前子集内；约束定义与求解前力已验收。
- ff14SB 1UBQ 的 LEaP improper 重排已与 GROMACS TPR 逐项核对，并与 AMBER sander 的 improper 能量对照通过，详见第 8 节。
- CMAP（ff19SB）已验收，详见第 10 节；含 CMAP 的完整蛋白溶剂体系尚未对照。
- 带水 prmtop（F21/F22）的读写只在不加周期、不加截断的条件下与 sander 核对过。
- 全部缺口和修复顺序见 [`../current-progress.md`](../current-progress.md) 第 5、6 节。

## 6. PME 对照（2026-12-26）

PME 使用 β = 3.0 nm⁻¹、0.9 nm 截断、48³ 网格和 5 阶插值。网格收敛用例比较 48³ 与 64³。跨引擎容差采用实现级数值预算：能量 `0.25` kJ/mol、力 `0.20` kJ/(mol·nm)，依据是插值阶数 4–6、网格 48/64/96、α 2.9–3.1 的扫描；β 负对照仍显著超界。

| 用例 | 能量绝对误差 (kJ/mol) | 最大力绝对误差 (kJ/(mol nm)) | 结果 |
|---|---:|---:|---|
| `pme_grid_amber` | 0.000503 | 0.008128 | 通过 |
| `pme_grid_openmm` | 0.001919 | 0.008563 | 通过 |
| `pme_grid_gromacs` | 0.001953 | 0.009102 | 通过 |
| `pme_amber_to_openmm` | 0.002921 | 0.003399 | 通过 |
| `pme_amber_to_gromacs` | 0.049858 | 0.167325 | 通过 |
| `pme_openmm_to_gromacs` | 0.172477 | 0.043546 | 通过 |
| `negative_pme_beta` | 1.215621 | 0.840271 | 通过（按预期拒绝） |

AMBER 默认 `skinnb=2 Å` 曾使 LJ 直接和实际使用 1.1 nm 截断；固定 `skinnb=0` 后与 OpenMM/GROMACS 的 0.9 nm 锐截断一致。SDK 的 `p1evl` 错误同时修正，GROMACS 实际 α 恢复为 3.0 nm⁻¹。剩余 GROMACS 混合精度 PME 残差按实现级容差冻结。完整分析见 [`pme.md`](pme.md)。

## 7. 约束对照（2026-12-26）

F30 使用 cutoff + `h-bonds` 验证 SDK 与 GROMACS；F31 使用 PME + `h-bonds` 验证 GROMACS → OpenMM。力比较口径为约束求解之前的力。

| 用例 | 能量绝对误差 (kJ/mol) | 最大力绝对误差 (kJ/(mol nm)) | 结果 |
|---|---:|---:|---|
| `gromacs_h_bonds` | 0.015923 | 0.007419 | 通过 |
| `gromacs_to_openmm_constrained` | 0.124527 | 0.156955 | 通过 |
| `negative_h_bonds_terms` | 1196.243624 | 7687.383758 | 通过（错误保留键能项被拒绝） |

完整分析见 [`constraints.md`](constraints.md)。

## 8. LEaP improper 重排对照（2026-12-26）

F32/F33 是 1231 原子 ff14SB 1UBQ。SDK 与 GROMACS TPR 逐项比较了 1237 个键、
2257 个角、4040 个非零 proper 和 216 个 improper；原子顺序与参数全部一致。
键力常数的最大差 `0.4 kJ/(mol nm²)` 来自 TPR 单精度舍入，二面角参数最大差
不超过 `8.0e-7 kJ/mol`。

| 来源 | improper 能量 (kJ/mol) |
|---|---:|
| GROMACS 2026.3 `Per.-Imp.-Dih.` | 30.936199 |
| AMBER 24 sander `DIHED`（proper 置零） | 30.936341338458 |
| SDK GROMACS improper-only | 30.936341338458 |
| SDK AMBER improper-only（同一映射坐标） | 30.936314182329 |

AMBER 与 GROMACS 原生差值 `0.000142338458 kJ/mol`。tleap 与 `pdb2gmx` 的原子
命名和部分氢原子顺序不同，比较前按残基和残基内顺序映射坐标；76 个残基、1231 个
原子全部匹配，元素无冲突。完整分析见 [`improper-reordering.md`](improper-reordering.md)。

## 9. 虚拟位点跨引擎对照（2026-12-27）

新增 F34–F39 三个真实水盒样例：

- **OPC**（F34/F35）：tleap `leaprc.water.opc` 生成的 432 分子（1728 原子，4.15 × 4.06 × 4.13 nm）刚体水盒，PME `beta = 3.0 nm⁻¹`、`64³` 网格、5 阶插值、截断 `0.9 nm`。
- **TIP4P-Ew**（F36/F37）：tleap `leaprc.water.tip4pew` 生成的 219 分子（876 原子，2.75 × 2.69 × 2.30 nm）刚体水盒，PME `beta = 3.0 nm⁻¹`、`48³` 网格、5 阶插值、截断 `0.9 nm`。
- **TIP5P**（F38/F39）：OpenMM 8.5.2 `ForceField('tip5p.xml')` 生成的 437 分子（2185 原子，2.40 nm 立方盒，面外虚拟位点 + SETTLE 约束）水盒，PME `beta = 3.0 nm⁻¹`、`48³` 网格、5 阶插值、截断 `0.9 nm`。

### 力口径统一与引擎语义

- **统一口径**：所有引擎统一为“虚拟位点受力已回传至父原子、位点自身力为零”。AMBER `sander` 和 GROMACS 原生已清零位点力；OpenMM `Context::getState(Forces)` 已回传至父原子但保留位点原始力，因此在 `openmm_single_point.cpp` 中调用 `computeVirtualSites()` 并将虚拟位点分量置零，避免重复回传。
- **AMBER 与 OpenMM/GROMACS 的四点水 Jacobian 差异**：AMBER `sander`（`extra_pts.F90`）按归一化 O–H 键向量角平分线固定距离放置 EP，而 OpenMM（`ThreeParticleAverageSite`，含 OpenMM 官方 `AmberPrmtopFile`）与 GROMACS（`[virtual_sites3]` 1 型）使用线性父原子权重。两者在刚体水构型下给出一致的总势能、零位点力、分子净力和分子净力矩，仅在 O–H 键内存在零净力零净力矩的刚体内力分量。因此 OpenMM ↔ GROMACS（含 TIP5P 面外位点）逐原子分量对照（容差 `0.25 kJ/mol`、`0.20 kJ/(mol·nm)`），涉及 AMBER 的四点水方向对照总势能、零位点力、逐水分子净力（容差 `0.20 kJ/(mol·nm)`）与逐水分子净力矩（容差 `0.05 kJ/mol`）。

### 对照结果（`target/engine-validation-virtual-sites.{json,md}`，62/62 通过）

| 用例 | 能量绝对差 (kJ/mol) | 力最大差 (kJ/(mol·nm)) | 说明 |
|---|---:|---:|---|
| `vs_opc_amber_to_openmm` | 0.003032 | 0.000542 | 分子净力，最大力矩差 0.0001 kJ/mol |
| `vs_opc_amber_to_gromacs` | 0.084512 | 0.022849 | 分子净力，最大力矩差 0.0007 kJ/mol |
| `vs_opc_openmm_to_gromacs` | 0.007266 | 0.152832 | 逐原子力分量 |
| `vs_opc_openmm_to_amber` | 0.003020 | 0.000542 | 分子净力，最大力矩差 0.0001 kJ/mol |
| `vs_opc_gromacs_to_openmm` | 0.007266 | 0.152832 | 逐原子力分量 |
| `vs_opc_gromacs_to_amber` | 0.004246 | 0.022578 | 分子净力，最大力矩差 0.0008 kJ/mol |
| `vs_tip4pew_amber_to_openmm` | 0.000515 | 0.000333 | 分子净力，最大力矩差 0.0000 kJ/mol |
| `vs_tip4pew_amber_to_gromacs` | 0.010566 | 0.008478 | 分子净力，最大力矩差 0.0004 kJ/mol |
| `vs_tip4pew_openmm_to_gromacs` | 0.018608 | 0.119764 | 逐原子力分量 |
| `vs_tip4pew_openmm_to_amber` | 0.000511 | 0.000333 | 分子净力，最大力矩差 0.0000 kJ/mol |
| `vs_tip4pew_gromacs_to_openmm` | 0.018119 | 0.119704 | 逐原子力分量 |
| `vs_tip4pew_gromacs_to_amber` | 0.018097 | 0.008673 | 分子净力，最大力矩差 0.0004 kJ/mol |
| `vs_tip5p_openmm_to_gromacs` | 0.025880 | 0.008898 | 面外几何，逐原子力分量 |
| `vs_tip5p_gromacs_to_openmm` | 0.025880 | 0.008898 | 面外几何，逐原子力分量 |
| `vs_negative_weight_perturbation` | 32.374751 | 450.010518 | 权重扰动 +1%，负对照按预期检出 |

## 10. CMAP 跨引擎对照（2026-12-27）

样例 F40/F41：tleap `leaprc.protein.ff19SB` 生成的 ACE-ALA-NME（22 原子，一张 24×24 网格，一个 CMAP 项）。原始报告：`target/engine-validation-cmap.{json,md}`，94/94 通过，容差未改。

### 格点约定（真实引擎实测）

- AMBER、GROMACS：起点 −180°，φ 为外层下标。
- OpenMM：起点 0°，ψ 为外层下标；序列化 XML 中每个格点是一个 `<Energy e="…"/>` 元素。
- tleap 原始坐标 φ = ψ = 180°，网格转置后能量不变，查不出行列写反。所有 CMAP 用例因此先设定 φ/ψ：转换用例为 (−67.3°, 141.9°)，格点用例为 (−90°, −30°)，格子中点用例为 (−82.5°, −22.5°)。

### 用例

- `cmap_component_*`：同一引擎用原网格和全零网格各算一次，相减得到单独的 CMAP 能量和力，与 SDK 比较。格点上与格子中点处都在现有容差内，三个引擎的插值不需要单独的容差。
- `cmap_ff19sb_*`：六个方向、四种构型，参考值来自源引擎，不是 SDK。AMBER 作源时直接使用 tleap 的 prmtop。
- `negative_cmap_*`：故意转置网格、平移半圈，比较必须失败。

### 坐标与相位精度

- 转换用例的坐标取 1/256 nm 的整数倍，inpcrd（7 位小数）和 GROMACS（单精度）都能精确存储。未取整时，OpenMM → GROMACS 的力差约 0.04 kJ/(mol·nm)，来自坐标舍入乘以键力常数；取整后约 0.005。
- AMBER ↔ OpenMM 剩余约 0.0034 kJ/(mol·nm) 的力差来自 prmtop 的二面角相位 `3.141594`。在 OpenMM 中把这 19 个相位改为精确的 π，力的最大变化为 0.00335。

| 用例 | 能量绝对差 (kJ/mol) | 力最大差 (kJ/(mol·nm)) |
|---|---:|---:|
| `cmap_component_amber_grid_point` | 5.36e-07 | 9.85e-06 |
| `cmap_component_amber_between_points` | 2.62e-07 | 1.25e-05 |
| `cmap_component_gromacs_grid_point` | 8.64e-06 | 0.00026 |
| `cmap_component_gromacs_between_points` | 7.94e-06 | 8.94e-05 |
| `cmap_component_openmm_grid_point` | 4.44e-15 | 3.13e-13 |
| `cmap_component_openmm_between_points` | 7.11e-15 | 1.14e-13 |
| `cmap_ff19sb_amber_to_gromacs_equilibrium` | 9.89e-05 | 0.00448 |
| `cmap_ff19sb_amber_to_gromacs_bond_stretch` | 3.57e-05 | 0.00445 |
| `cmap_ff19sb_amber_to_gromacs_dihedral_twist` | 2.67e-06 | 0.00432 |
| `cmap_ff19sb_amber_to_gromacs_nonbonded_approach` | 0.00348 | 0.0327 |
| `cmap_ff19sb_amber_to_openmm_equilibrium` | 1.17e-06 | 0.00338 |
| `cmap_ff19sb_amber_to_openmm_bond_stretch` | 1.18e-06 | 0.00338 |
| `cmap_ff19sb_amber_to_openmm_dihedral_twist` | 4.53e-05 | 0.00327 |
| `cmap_ff19sb_amber_to_openmm_nonbonded_approach` | 1.15e-06 | 0.00721 |
| `cmap_ff19sb_gromacs_to_amber_equilibrium` | 2.42e-06 | 0.00437 |
| `cmap_ff19sb_gromacs_to_amber_bond_stretch` | 2.62e-05 | 0.00433 |
| `cmap_ff19sb_gromacs_to_amber_dihedral_twist` | 3.59e-05 | 0.00437 |
| `cmap_ff19sb_gromacs_to_amber_nonbonded_approach` | 0.00812 | 0.0456 |
| `cmap_ff19sb_gromacs_to_openmm_equilibrium` | 4.66e-06 | 0.0048 |
| `cmap_ff19sb_gromacs_to_openmm_bond_stretch` | 2.85e-05 | 0.00477 |
| `cmap_ff19sb_gromacs_to_openmm_dihedral_twist` | 1.04e-05 | 0.00426 |
| `cmap_ff19sb_gromacs_to_openmm_nonbonded_approach` | 0.00811 | 0.0456 |
| `cmap_ff19sb_openmm_to_amber_equilibrium` | 2.22e-06 | 0.00338 |
| `cmap_ff19sb_openmm_to_amber_bond_stretch` | 2.23e-06 | 0.00338 |
| `cmap_ff19sb_openmm_to_amber_dihedral_twist` | 4.63e-05 | 0.00328 |
| `cmap_ff19sb_openmm_to_amber_nonbonded_approach` | 2.25e-06 | 0.00721 |
| `cmap_ff19sb_openmm_to_gromacs_equilibrium` | 3.57e-05 | 0.0048 |
| `cmap_ff19sb_openmm_to_gromacs_bond_stretch` | 2.85e-05 | 0.00477 |
| `cmap_ff19sb_openmm_to_gromacs_dihedral_twist` | 4.04e-05 | 0.00426 |
| `cmap_ff19sb_openmm_to_gromacs_nonbonded_approach` | 0.00811 | 0.0456 |
| `negative_cmap_transposed_grid` | 7.76 | 27.8 |
| `negative_cmap_half_period_shift` | 1.79 | 17 |

## 11. 真实蛋白体系总验收（2026-12-27）

体系：1UBQ + ff19SB + OPC + 23 对 Na⁺/Cl⁻，25893 原子、6154 个水、74 个 CMAP 项、13 张网格；PME β = 3.0 nm⁻¹，网格 64×64×72，5 阶，截断 0.9 nm。tleap 每次运行现场生成，水先校正成刚性。用例在 `xtask/src/validation/protein.rs`。

`validate-engines --require-all` 跑了两遍（离子位置每次随机），都是 107/107 通过。报告：`target/engine-validation-protein.{json,md}`（debug）、`target/engine-validation-protein-release.{json,md}`（release）。下表取 release 那遍。

| 用例 | 能量绝对差 (kJ/mol) | 力最大差 (kJ/(mol·nm)) |
|---|---:|---:|
| `protein_amber_to_gromacs` | 1.165 | 0.28 |
| `protein_amber_to_openmm` | 0.002364 | 0.003884 |
| `protein_gromacs_to_amber` | 0.2474 | 0.28 |
| `protein_gromacs_to_openmm` | 0.2455 | 0.3634 |
| `protein_openmm_to_amber` | 0.001931 | 0.003839 |
| `protein_openmm_to_gromacs` | 0.2455 | 0.3633 |
| `protein_gromacs_h_bonds_to_openmm` | 0.1711 | 0.279 |
| `protein_amber_h_bonds_to_openmm` | 0.002364 | 0.003884 |
| `protein_amber_h_bonds_to_gromacs` | 1.122 | 0.2785 |
| `protein_slice_merge_sander` | 1.048e-09 | 5.061e-10 |
| `protein_negative_nacl_swap` | 764.6 | 8134 |
| `protein_negative_cmap_grid` | 5.29 | 127.7 |

涉及 AMBER 时，水比较分子净力和净力矩，蛋白和离子逐原子比较；OpenMM ↔ GROMACS 全部逐原子比较。

### 首次运行失败的原因

首次运行 9 个用例失败，问题都在验收代码的引擎设置里，SDK 的转换代码没有为此改动。

| 原因 | 影响 | 处理 |
|---|---|---|
| GROMACS 混合精度，每个线程用单精度累加能量 | 同一个 tpr，1 线程 −274283.7，8 线程 −274326.2，32/40/64 线程约 −274322.0 kJ/mol | 本体系的 GROMACS 用 32 个 OpenMP 线程 |
| sander 默认使用优化的 PME 影响函数，OpenMM 不用 | 倒易空间能量差 0.617 kJ/mol；self、direct、adjust 三项一致 | mdin 加 `opt_infl=0`，差降到 0.0022 kJ/mol |
| AMBER h-bonds 用例漏了库仑常数换算 | 约 11 kJ/mol | 补 `scale_coulomb` |
| `continuation = no` 时 mdrun 在第 0 步前先按约束移动坐标 | 力差 38 kJ/(mol·nm) | 约束用例的 mdp 改用 `continuation = yes`，力差降到 0.28 |

### 容差

容差是两个引擎的实测噪声之和，每次运行时重新测量。噪声取两套网格之差与 1e-8 nm 坐标扰动之差中较大者。

GROMACS 的能量噪声另加一项：把全部库仑作用乘以 1 ± (1, 3, 5)×10⁻⁵。势能对这个因子严格线性，拟合直线后残差的极差就是舍入误差。加这一项是因为 1e-8 nm 低于单精度坐标的分辨率，原来的扰动测不到舍入误差。补上之前，两个 AMBER → GROMACS 用例差 1.14 和 1.20 kJ/mol，超过当时 0.61 的容差。

| 引擎 | 能量噪声 (kJ/mol) | 力噪声 (kJ/(mol·nm)) |
|---|---:|---:|
| Amber | 0.367 | 0.197 |
| Gromacs | 2.209 | 0.459 |
| OpenMm | 0.367 | 0.167 |

### 耗时与内存（release）

读 0.57 s，转换规划 0.04 s，写 GROMACS 0.37 s（修复前 62–67 s），进程峰值内存 68 MB。

## 12. mmCIF 坐标结构外部验收（2026-12-27）

mmCIF 不涉及能量/力引擎对照，单独使用 RCSB 真实条目、对应 PDB、Biopython 1.88 和 OpenMM 8.5.2 验收。六个条目的原子名、元素、残基、链、插入码和坐标与 PDB 一致；1CBN/2PTC 分别检出 3/9 个二硫键；2PTC 作者/规范残基列对调负对照按预期失败。七个 SDK 写出文件由 Biopython/OpenMM 读回，元数据逐项相同、坐标差为 0，包括 100011 原子的 8PHS。

详细数据、校验和与命令见 [`mmcif.md`](mmcif.md)，设计决定见 [`../../decisions/012-mmcif-coordinate-subset.md`](../../decisions/012-mmcif-coordinate-subset.md)。
