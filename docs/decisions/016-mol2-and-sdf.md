# ADR 016：MOL2 和 SDF

日期：2026-12-28  
状态：已实现；证据见 [`../reports/v0.1/mol2-sdf.md`](../reports/v0.1/mol2-sdf.md)

## 不当轨迹读

SDF 和 MOL2 是分子库：每条记录是一个分子，原子数各不相同，还带化学信息。所以单独定义 `MoleculeRecord`，不塞进 `TrajectoryReader`。读写都按记录流式进行。

一条记录 = `Structure`（原子、键、键级、残基）+ `Frame`（坐标、盒）+ 每个原子和每个键的化学信息 + 数据项。

## 化学信息怎么存

| 内容 | 位置 |
|---|---|
| 键级 | `BondOrder`：单、双、三、芳香、未知 |
| 文件里的键类型 | `BondChemistry::source_type`，只在键级表达不了时保留，例如 MOL2 的 `am`、`du`，V3000 的配位键 9 |
| 楔形键、双键顺反不定 | `BondChemistry::stereo` |
| 形式电荷 | `Atom::formal_charge`。SDF 不写就是 0；MOL2 不记录，所以是 `None` |
| 部分电荷、原子类型 | `AtomChemistry`，只来自 MOL2 |
| 同位素、自由基、价态、手性标记、原子映射号 | `AtomChemistry`，只来自 SDF |
| SDF 数据项 | `MoleculeRecord::data`，按文件顺序 |
| 不解释的内容（S-group、集合、MOL2 其他段） | `MoleculeRecord::retained`，原文保留并给警告，写回同一格式时照写 |

**不推断**：不做芳香性识别，不做凯库勒化，不猜键级、形式电荷和 SYBYL 类型。文件写什么就是什么。

## 拒绝的内容

查询用的记录不是分子：原子列表、`A`、`Q`、`*`、`R#`，键类型 5–8，氢计数等查询字段。MOL2 的 `nc`（未连接）、V3000 的氢键 10 也拒绝。

## 元素

SDF 直接给元素，`D`、`T` 读成氢的同位素。MOL2 只有原子类型：

1. SYBYL 类型：点号前的部分（`C.ar`、`Cl`）；
2. GAFF 类型（小写）：`cl`、`br` 是氯、溴，其余看首字母；
3. 都不是：元素留空并警告。`CA`、`CD` 这类名字有歧义，不猜。

## 写出

- SDF 默认 V2000；原子或键超过 999，或坐标超出列宽时用 V3000。
- 目标格式存不下的内容先列出来。没有明确同意（`drop_unrepresentable`，命令行 `--drop chemistry`）就报错。
- MOL2 的形式电荷写进 `UNITY_ATOM_ATTR` 段，Open Babel 也用这个写法。
- MOL2 要求 SYBYL 类型。没有类型时写元素符号，并列为损失。
- MOL2 转 SDF 时形式电荷未知，SDF 不写就等于声明为 0，所以也列为损失。
