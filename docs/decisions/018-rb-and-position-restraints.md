# ADR 018：Ryckaert–Bellemans 二面角和位置约束

日期：2026-12-28，2026-12-30 加平底约束  
状态：已实现；证据见 [`../reports/v0.1/gromacs.md`](../reports/v0.1/gromacs.md) 第 7 节

用户要求：「gromacs 可以做。。。。（ 我们有 gmx」（2026-12-28）

## Ryckaert–Bellemans 二面角

- 新势能项 `DihedralRyckaertBellemans`，六个系数，能量 `Σ Cₙ cosⁿ(φ−180°)`。OPLS-AA 全靠它。
- GROMACS 3 型直接读写。5 型（Fourier）读入时换成 3 型，和 `grompp` 做法相同。
- OpenMM 写 `RBTorsionForce`。
- AMBER 没有这个函数，展开成周期项。角度部分完全相等，力不变。常数部分靠选各项的正负号去凑，OPLS 的参数都能凑上；凑不上的差额写进警告。

## 位置约束

- 新势能项 `PositionRestraint`：每个轴一个力常数，加一个固定参考点。
- 拓扑里只有力常数。参考点来自 `grompp -r` 的那个文件，命令行用 `--restraint-coordinates` 给。不给就报错，不拿当前坐标顶替。
- 写 GROMACS 时，参考坐标写到 `--output-restraint-coordinates`。写出的约束不带 `#ifdef`，总是生效。
- OpenMM 写 `CustomExternalForce`。共四种表达式，按有没有周期边界、三个轴的力常数是否相同来选，读取器也只认这四种。非矩形盒加各轴不同的力常数无法正确表达，拒绝。
- AMBER 的约束写在 mdin 里，prmtop 存不下，要用 `--allow-loss position-restraints` 同意丢弃。

## 平底位置约束（2 型，2026-12-30）

- 新势能项 `FlatBottomRestraint`：能量 `½k(d−r)²`，只在 `d > r` 时有；`inverted` 时只在 `d < r` 时有。`d` 只算 `axes` 里打开的轴。
- GROMACS 的八种几何都归结成"哪些轴参与算距离"：1 球是三个轴，2 和 8 是沿 z 的圆柱（x、y），6 沿 x，7 沿 y，3、4、5 是垂直于 x、y、z 的平板。半径写负数就是 `inverted`。写出时沿 z 的圆柱统一写 8。
- 参考点的来源和 1 型相同，用 `--restraint-coordinates` 给。
- OpenMM 写成另一个 `CustomExternalForce`，也是四种表达式：是否周期、是否全是球形。非矩形的周期盒加少轴的约束无法正确表达，拒绝。
- AMBER 同样要 `--allow-loss position-restraints`。
- 3 型及以上 GROMACS 自己也不认，报错。

## 查表二面角（8 型，2026-12-30）

用户要求：「GROMACS 查表二面角（8 型）：主要是粗粒化模型用，需要时再做。👉做了吧」（2026-12-30）

- 新势能项 `DihedralTabulated`，引用 `Hamiltonian::torsion_tables` 里的表。表存 −180° 到 180° 等距点上的能量和斜率，两点之间是同时满足两端能量和斜率的三次多项式，和 GROMACS 的 `copy2table` 相同。
- 拓扑里只有表号和系数。表文件用 `--table table_d0.xvg` 给，等于 `mdrun -tableb`；缺了就报错，并说出缺哪个文件名。多给的不管。
- 写 GROMACS 时用 `--output-tables 前缀` 写出 `前缀_d0.xvg` 等，表号从 0 重新编。跑的时候要用 `-tableb` 交给 `mdrun`，警告里会提醒。
- `[dihedraltypes]` 里的 8 型只做完全匹配。`grompp` 只对 1、2、3、4、9 型认通配符 `X`（5 型读入时已换成 3 型）。
- 力那一列全是 0 而能量不是 0 的表，GROMACS 拒绝，SDK 也拒绝。
- 表里的角度写得太粗时，GROMACS 用取整后的间距插值，SDK 用等距，会给警告。
- OpenMM 写成 `CustomCompoundBondForce`。`CustomTorsionForce` 不能带表；连续表函数是另一种样条，数值不同。所以把每段的四个系数放进离散表，得到同一个多项式。读取器只认这个写法。
- AMBER 没有这种项，拒绝。
- 合并时相同的表只留一份，切片时去掉没用到的表。
- 查表的键和角（`table_b`、`table_a`）没有做。

## MDP 的 `define`

`define = -DPOSRES -DFLEXIBLE` 这样的宏在读拓扑之前生效。以前被忽略，没有提示。

GROMACS 自带的柔性水把 B 态写成和 A 态一样的数。这不是微扰，接受；两态不同的仍然拒绝。

## 混合规则

OPLS 用几何混合。OpenMM 和 AMBER 的写出器本来就写全部类型对的参数，所以几何混合不损失任何东西。规划器不再把它当损失拦下，只提示一句。
