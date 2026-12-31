# ADR 014：CHARMM

日期：2026-12-28  
状态：已实现；证据见 [`../reports/v0.1/charmm.md`](../reports/v0.1/charmm.md)

## 势能项

- `UreyBradley` 单独成项，不写成键：否则 1–3 原子对会被当成化学键，影响排除、分子划分和约束。
- `ImproperHarmonic` 为 `½k(ψ−ψ₀)²`，角度差折回 (−π, π]。
- 1–4 的独立 LJ 参数放在现有的显式例外里。

## PSF 和参数文件

- 段名按 CHARMM 的方式用前四个字母识别，所以 `IMPROPER` 和 cgenff 的 `IMPROPERS` 都认。除 `NONBONDED`、`NBFIX`、`HBOND` 外，段名必须独占一行，避免与 RTF 语句 `BOND A B` 混淆。
- `END` 只结束当前块。`toppar_water_ions.str` 的钠–羧基 NBFIX 在第二个 `read para` 块里。
- 同一组类型重复出现时，后面的覆盖前面的；二面角只有周期数相同才覆盖。OpenMM 和 ParmEd 也这样处理。
- NBFIX 省略 1–4 列时，1–4 用同样的值。NBFIX 通配符报错。
- 元素按质量判断，不按原子名：`CLA`、`SOD`、`CAL` 的首字母会误导。
- PSF 各段的条数必须与声明一致，截断的文件报错。

## OpenMM

- Urey–Bradley 写成名为 `urey_bradley` 的 `HarmonicBondForce`。其他程序写的同类力没有这个名字，仍按键处理。
- 谐和 improper 和 NBFIX 沿用 OpenMM 自己的 `CharmmPsfFile` 生成的表达式。两个表达式的参数约定与 IR 不同：improper 的 `k` 是 IR 力常数的一半；LJ 的 `acoef` 是 `2√ε·σ⁶`，因为表达式里会平方。
- `CustomNonbondedForce` 没有 PME 方法。`NonbondedForce` 用 PME 时，它用 `CutoffPeriodic`（编号 2）。
- 有类型对覆盖时，全部 LJ 移到 `CustomNonbondedForce`。规划器只给警告，不再算损失。

## AMBER（CHAMBER）

- 体系含 Urey–Bradley 或谐和 improper 时写 CHAMBER 格式，否则写普通格式。
- CHAMBER 按类型对存 1–4 LJ。OpenMM 按普通 LJ 参数区分类型，两个 CHARMM 类型可能因此合并，而它们的 1–4 参数不同；写出前把这样的类型拆开，直到每个类型对只有一组值。
- `CHARMM_IMPROPER_PHASE` 的单位是弧度，由 sander 核对。
- sander 对 CHAMBER 文件仍用 AMBER 的库仑常数。ParmEd 写出的文件把电荷乘了 √(332.0716/332.0522)，SDK 按文件内容读，不还原。

## prmtop 与坐标文件的盒子

两者相差超过 1e-4 nm 时用坐标文件的盒子并给警告，不再报错。恒压模拟之后 prmtop 里的盒子总是过期的，AMBER 也从坐标文件开始。

## 盒子

PSF 和 CRD 都没有盒子。2026-12-30 起有两个来源：`--coordinates` 给 PDB、GRO、mmCIF 等带盒子的文件；或者用 `--box-nm A,B,C[,ALPHA,BETA,GAMMA]`，它优先于坐标文件。坐标文件里的原子名与 PSF 不同时给警告，因为次序错了结果就全错。都没有时仍按非周期体系读。

## 没有做

- 不写 PSF。不支持 Drude、CHEQ、孤对电子和用数字写类型的旧 PSF。
- 不解释 `.str` 里的 `set`、`if` 等脚本语句。
- 本机没有 CHARMM 和 NAMD，参考值来自 OpenMM、GROMACS 和 sander。
