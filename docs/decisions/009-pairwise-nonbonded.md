# ADR 009: 非键相互作用按规则表达

日期：2026-12-24  
状态：已实现；五个外部引擎用例通过

## 背景

原来三个读取器把每一对原子都展开成 LJ126 和 Coulomb 项，默认上限 100 万对，约 1400 个原子就到顶，带水体系读不了。

## 决定

`Hamiltonian` 增加 `pairwise: Option<PairwiseNonbonded>`：

- `charges_e`：每个原子一个电荷。
- `type_indexes`、`type_count`、`lj`：每个原子一个类型编号，加一张按类型对存放的 σ/ε 三角表。表中是混合后的数值，GROMACS `nonbond_params` 和 AMBER A/B 表这类覆盖值可以原样保留。
- `excluded`：不参与求和的原子对，等于拓扑中排除与例外的并集，已排序。

语义：除 `excluded` 外的所有原子对都按电荷和类型表相互作用。`terms` 只存成键项和显式非键项（主要是 1–4 例外），两部分相加。

- `evaluate_reference`：全部原子对求和，不用盒子和截断。
- `evaluate_reference_in_cell`：最小镜像加截断，支持普通截断势能平移和反应场，不支持力切换、势能切换和 PME。截断超过盒子半宽时报错。显式项直接用给定坐标，所以分子必须完整；排除对不计反应场。GROMACS Verlet 的 Coulomb `Potential-shift` 还会对排除对和自相互作用施加常量，参考求值按同一规则补上该常量。GROMACS 会对排除对计入反应场，两者不能直接比较。
- `max_nonbonded_pairs` 现在限制“例外对 + 类型对”的数量，与体系大小基本无关。

## 影响

- 读取后的 `terms` 不再包含普通非键对。遍历 `terms` 查找非键参数的代码要改用 `pairwise`。
- AMBER 写出器从 `pairwise` 取参数，只接受 1–4 例外作为显式非键项，其他显式非键项会被拒绝。
- 切片保留完整类型表，重排电荷、类型和排除对；报告新增 `pairwise_atoms`。
- 转换规划器新增检查：类型对参数偏离 Lorentz–Berthelot 时，转到 OpenMM 会报告 `NonbondedCombinationRule` 损失。以前这种损失没有被发现。
- JSON 中缺少 `pairwise` 时按 `None` 读取。

## 已知限制

- 参考能量是 O(N²)，只用于验证。
- 逐项线性查重造成的平方级耗时已解决：读取器和切片改用 `StructureBuilder`、`TopologyBuilder`（哈希查重）。release 版本读 OpenMM 水盒：4.8 万原子 5.3 s → 0.17 s，48 万原子 1.7 s。`Structure`、`Topology` 自身的 `add_*` 仍逐项扫描，只适合少量修改。
