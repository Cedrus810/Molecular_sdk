# 力场赋参验收报告

日期：2026-12-28  
设计：[`../../decisions/015-force-field-assignment.md`](../../decisions/015-force-field-assignment.md)

`mol parameterize` 从带氢的结构和 OpenMM 力场 XML 得到完整体系，可写成 GROMACS、OpenMM、AMBER 格式。

## 1. 与 OpenMM 逐项比较

OpenMM 8.5.2 的 `ForceField.createSystem` 和 SDK 各自从同一份 PDB、同一份力场文件建体系，由 OpenMM 在相同坐标下算每个力。能量单位 kJ/mol，力单位 kJ/(mol·nm)。

| 体系 | 力场 | 键+UB、角、CMAP、谐和 improper 的能量差 | 周期二面角能量差 / 力差 | 非键能量差 |
|---|---|---:|---:|---:|
| 1UBQ，1231 原子 | ff14SB | 0 | 1.1e-3 / 1.6 | 3.6e-12 |
| 1UBQ | ff19SB | 0 | 1.1e-3 / 1.6 | 3.6e-12 |
| 1UBQ | CHARMM36 | 8.0e-13 | 0 / 0 | 7.9e-10 |
| BPTI，892 原子，3 个二硫键 | ff14SB | 0 | 1.6e-3 / 0.85 | 1.8e-11 |
| BPTI | CHARMM36 | 6.8e-13 | 0 / 0 | 7.3e-11 |
| 1UBQ + TIP3P + NaCl，13640 原子，PME | ff14SB | 1.1e-13 | 1.1e-3 / 1.7 | 2.9e-11 |

质量全部相同。水盒的非键力用双精度的 Reference 平台比较，最大差 4.5e-13。

**二面角的差别来自 OpenMM**。`ordering="amber"` 的 improper 要按残基和模板里的位置排原子。OpenMM 8.5.2 按类型缓存第一次的排列，后面同类型的原子直接套用。1UBQ 里 PHE4、PHE45、TYR59 的 CE2 因此没有按它自己的规则排。SDK 每个原子单独排，结果与 tleap 相同（见下节）。

## 2. 与 tleap 比较

tleap 生成拓扑，SDK 用同一批原子重新赋参并写成 prmtop，两份都由 sander 计算。表中五个用例在 `validate-engines` 里，其中 CHARMM36 一行对照的是 OpenMM。

| 用例 | 能量差 | 力最大差 |
|---|---:|---:|
| `forcefield_ff14sb_to_amber`，1UBQ | 0.0027 | 0.0051 |
| `forcefield_ff19sb_to_amber`，1UBQ | 0.0027 | 0.0051 |
| `forcefield_ff19sb_opc_to_amber`，1UBQ + OPC + NaCl，25893 原子，PME | 0.0027 | 0.0051 |
| `forcefield_charmm36_to_openmm`，BPTI | 7.5e-12 | 1.4e-11 |
| 负对照：ff19SB 的体系用 ff14SB 赋参 | 1988 | 523 |

- 逐条比较力项：ff14SB 的键、二面角、improper 与 tleap 全部相同。
- 剩下的 0.0027 来自键角平衡值。OpenMM 的 XML 做过舍入，最多差 5.4e-5°。容差据此定为 0.02。
- ff19SB 有一条 improper（GLN2 的 N）次序与 tleap 不同，能量差 0.0055 kJ/mol。OpenMM 与 SDK 一致。比较前把这一条换成 tleap 的次序，条数记在 `impropers_reordered` 里。

## 3. 耗时

13640 原子的水盒：读力场 0.01 s，读结构 0.02 s，找键 0.05 s，赋参 0.06 s，写出 0.05 s。CHARMM36 力场文件 5.9 MB，读取 0.17 s。

## 4. 对照查出的原有错误

都已修，并加了回归测试：

| 位置 | 错误 | 影响 |
|---|---|---|
| PDB 读取 | `CRYST1` 的 c 边少读最后两位小数 | 52.766 Å 读成 52.70 Å；所有带盒的 PDB 都受影响 |
| AMBER 写出 | 4 点水没有 H–H 键时，H–O–H 角固定取 104.52° | OPC 的虚拟位点偏 1%，6154 个水共差 1886 kJ/mol，没有警告 |
| AMBER 写出 | 水的 H–H 约束被丢掉，只有警告 | 写出的刚性水没有东西维持形状 |
| 转换到 AMBER | 已批准丢弃键级，仍因键级报错 | 有非单键的结构写不出 |

以前用 SDK 从 PDB 转出的盒子，c 边不是整 0.1 Å 的都需要重新生成。

## 5. 限制

- 不加氢，不补原子，不加溶剂，不给 4 点水的 PDB 补虚拟位点。
- 带 `<Script>` 的文件不支持：`charmm36_2024.xml`、GLYCAM、lipid21。`charmm36_2024.xml` 的脚本里是整套 improper 表。
- CHARMM36 自带的 4 点、5 点水用 `localCoords` 虚拟位点，不支持；TIP3P 可以。
- 小分子没有残基模板时，用 OpenFF 力场按化学环境赋参，见[环境匹配报告](smirnoff.md)。
- GRO 不记录元素，不能作输入。

## 6. 复现

```bash
mol parameterize protein.pdb \
  --forcefield amber14/protein.ff14SB.xml --forcefield amber14/tip3p.xml \
  -o system.prmtop --output-coordinates system.inpcrd --constraints h-bonds \
  --assignment choices.json --allow-loss structural-metadata,bond-orders,unknown-run-settings,constraints
```

`choices.json` 列出每个残基的模板和全部候选、每个原子的类型和参数及其文件行号、规则冲突和缺参。

第 1 节的脚本在 `experiments/2026-12-28_forcefield/`：`make_inputs.py` 生成输入，`all.sh` 跑六个体系，`compare.py` 逐项比较，`leapdiff.py` 与 tleap 逐条比较，`prec.py` 复核双精度受力。
