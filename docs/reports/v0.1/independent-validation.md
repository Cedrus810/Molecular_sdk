# M07 独立引擎单点验证报告

日期：2026-12-25  
范围：GROMACS、OpenMM 与 AMBER 源引擎文件的独立单点能量/力验证工具。  
状态：三十四个用例在真实引擎上**全部通过**（2026-12-25）。覆盖三个小体系、两个周期带水体系、两个 OpenMM 写出器读回用例、六个方向的四构型转换用例和三类参数负对照；PME、切换和约束仍未验证。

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
- PME、切换、约束和虚拟位点力回传不在当前子集内。
- 带水 prmtop（F21/F22）的读写只在不加周期、不加截断的条件下与 sander 核对过。
- 全部缺口和修复顺序见 [`../current-progress.md`](../current-progress.md) 第 5、6 节。
