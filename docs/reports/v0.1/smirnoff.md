# 环境匹配验收报告

日期：2026-12-28  
设计：[`../../decisions/017-environment-matching.md`](../../decisions/017-environment-matching.md)

`mol parameterize 分子.sdf --forcefield openff-2.2.1.offxml` 给小分子赋参，不需要残基模板。规则、能量和写出的引擎文件都与 OpenFF 一致。

## 1. 规则逐条比较

参考标签来自 OpenFF 工具包 0.19.0，力场 `openff_unconstrained-2.2.1`。比较每个键、角、二面角、improper 和每个原子的 LJ 各用了哪条规则，以及哪些原子是芳香的。

| 分子集 | 分子数 | 不一致 |
|---|---:|---:|
| 样例 F64：杂环、稠环、离子、硝基、叠氮、糖等 | 42 | 0 |
| RDKit 自带的 NCI 前 5000 条 + OpenFF 自带的 MiniDrugBank | 5020 | 0 |
| T4 溶菌酶整条链、ACE-Ala₁₀-NME、CYX 残基、葫芦[8]脲、POPC | 5 | 0 |

第二组另有 197 个分子没有参加比较：1 个含配位键，196 个含力场没有 LJ 参数的元素，两边都判为没有参数。4 个自由基在生成参考时跳过。

45 个 SMARTS 写法在对乙酰氨基酚上的匹配与 RDKit 相同。

## 2. 能量

F64 的 42 个分子，参考值由 Interchange 0.5.4 建体系、OpenMM 8.5.2 的 Reference 平台计算。键、角、二面角、非键四项分别比较，带约束和不带约束的力场各一遍，最大差 6e-10 kJ/mol。约束的原子对和距离也相同。

## 3. 写成引擎文件

对乙酰氨基酚分别由 SDK 和 Interchange 写成引擎输入，由同一个引擎在相同坐标下计算。三个用例都在 `validate-engines` 里。

| 用例 | 能量差，kJ/mol | 力最大差，kJ/(mol·nm) | 容差 |
|---|---:|---:|---:|
| `forcefield_openff_to_amber` | 0 | 6.8e-13 | 1e-6 |
| `forcefield_openff_to_gromacs` | 3.0e-5 | 3.0e-4 | 1e-3 |
| 负对照：少一条酰胺氮的 improper 规则 | 6.7e-9 | 0.0061 | 1e-6 |

GROMACS 的差来自 Interchange：它把静电 1–4 比例写成六位小数 `0.833333`，力场里是 `0.8333333333`。负对照的能量差很小，是因为这个构象的酰胺氮几乎是平面的，靠力检出。

## 4. 蛋白加配体

BPTI 用 ff14SB 赋参，对乙酰氨基酚用 OpenFF 赋参，`mol merge` 合成 912 个原子的 prmtop，与 ParmEd 拼接的结果比较：各项能量最大差 3.4e-11 kJ/mol，力最大差 1.4e-12。

## 5. 耗时

T4 溶菌酶等五个分子合计 0.14 s（release 版，含读文件和比较）。OpenFF 工具包标同样五个分子约 100 s。

## 6. 对照查出的原有错误

| 位置 | 错误 | 影响 |
|---|---|---|
| 转换到 AMBER | 已批准丢弃形式电荷，仍因形式电荷报错 | 从 SDF 来的分子写不出 prmtop |
| 各写出器和规划器 | 五份不完整的元素表，互不相同 | GROMACS 读写丢掉 Li、Al、Rb、Cd、Cs；AMBER 拒绝 B、Si、Se 等 |

现在统一用 `mol-core` 的全表。

## 7. 测试能否抓错

在副本里改坏 16 处，全部被测试抓到。改动包括：首条规则生效、improper 不除 3、4n 个电子也算芳香、不看稠环、`rmin_half` 当成 σ、1–4 比例用错。约束距离那一处第一次没抓到，测试已补。

## 8. 限制

- **电荷要自己给**。OpenFF 用 AM1-BCC，SDK 算不了。可以用 antechamber 算出 MOL2，再用 `--charges` 传入；水和离子的电荷力场里有。
- 输入要有全部氢、形式电荷和凯库勒键级，也就是 SDF。带 `ar` 键的 MOL2 只能当电荷来源。
- 带虚拟位点的文件（TIP4P、TIP5P、OPC 的 `.offxml`）、GBSA、按键级插值的参数不支持。
- 力场文件里写的截断（0.9 nm）只提示，不自动设置。
- AMBER 的 prmtop 存不下约束。写 AMBER 时用 `openff_unconstrained-*.offxml`，否则 X–H 键的力常数是 0，必须开 SHAKE。

## 9. 复现

```bash
antechamber -i ligand.sdf -fi sdf -o ligand.mol2 -fo mol2 -c bcc -nc 0
mol parameterize ligand.sdf --charges ligand.mol2 \
  --forcefield openff_unconstrained-2.2.1.offxml \
  -o ligand.prmtop --output-coordinates ligand.inpcrd \
  --allow-loss structural-metadata,bond-orders,formal-charges,unknown-run-settings
mol merge protein.prmtop ligand.prmtop --coordinates protein.inpcrd --coordinates ligand.inpcrd \
  -o complex.prmtop --output-coordinates complex.inpcrd
```

参考值由 `experiments/2026-12-28_smirnoff/` 生成：`make_reference.py` 生成 F64、F65，`label_many.py` 给大批分子标规则，`merge_check.py` 比较合并后的体系。大批比较：

```bash
python label_many.py openff_unconstrained-2.2.1.offxml 目录 分子.smi
SMIRNOFF_LABELS=目录 cargo test --release -p mol-io --test smirnoff -- --ignored
```

## 10. 虚拟位点（2026-12-30）

设计：[`../../decisions/020-local-frame-sites.md`](../../decisions/020-local-frame-sites.md)。F71 是自拟的力场文件，四种位点类型都有；F72、F73 是 OpenFF 发布的 TIP4P-FB 和 TIP5P。

**与 OpenFF Interchange 比**：10 个分子，位点位置、全部电荷、排除与 1–4 列表相同；能量差小于 1e-6 kJ/mol，回传到原子的力差小于 1e-5 kJ/(mol·nm)。

**真实引擎**（`smirnoff_sites_*`，11 个用例，参考值是 SDK 的解析能量和力）：

| 体系 | 位点 | 引擎 | 能量差 (kJ/mol) | 力最大差 (kJ/(mol·nm)) |
|---|---|---|---:|---:|
| 氯苯 | `BondCharge`（`2fd`） | GROMACS | 3.2e-5 | 3.8e-3 |
| 丙酮 | `MonovalentLonePair`（`3fad`） | GROMACS | 5.6e-6 | 3.9e-3 |
| 吡啶 | `DivalentLonePair`（`3fd`） | GROMACS | 5.3e-6 | 7.0e-3 |
| 以上三个，加四种类型齐全的分子 | 局部坐标系 | OpenMM | ≤ 1.5e-10 | ≤ 3.4e-10 |
| TIP4P-FB 二聚体 | 换成权重 | GROMACS | 6.5e-4 | 0.015 |
| TIP4P-FB 二聚体 | 换成权重 | sander | 4.0e-5 | 0.0011（分子净力） |
| TIP5P 二聚体 | 换成面外型 | GROMACS | 2.7e-4 | 0.0097 |
| TIP5P 二聚体 | 局部坐标系 | OpenMM | 5.6e-11 | 1.1e-9 |

柔性分子用去掉氢约束的力场，坐标取整到 1/256 nm，理由同第 4 节和 CMAP 用例。
