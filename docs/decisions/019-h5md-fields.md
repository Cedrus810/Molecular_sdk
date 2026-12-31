# ADR 019：H5MD 的速度、力、粒子名和键

日期：2026-12-30  
状态：已实现；证据见 [`../reports/v0.1/h5md.md`](../reports/v0.1/h5md.md)

## 读

- 接受 1.x 版。次版本号只表示新增内容，GROMACS 和 MDAnalysis 写的都是 1.1。
- 坐标决定帧。速度和力有自己的 `step`，与坐标 `step` 相同才归入该帧；没有就缺失，不插值。读完整条轨迹后，对不上坐标的速度、力帧数写进警告。
- 支持规范里的两种时间存法：逐帧列表，或固定步长加 `offset`。
- `id` 随时间变化时，粒子次序也在变（LAMMPS 的写法），按第一帧的次序还原。粒子集合变了就报错。
- 单位按 `units` 模块的写法解析：`kJ mol-1 nm-1`、`kcal mol-1 Angstrom-1`、`Angstrom fs-1`、`pN` 等，量纲不符报错。每粒子的力乘阿伏伽德罗常数。没有单位仍然报错。

## 粒子名

H5MD 规范没有定义粒子名。

- 读 GROMACS 的 `h5md/modules/gromacs_topology`，按分子块展开；单残基分子接着最大的残基号往下编，与 GROMACS 相同。
- **GROMACS 2026 到 2026.3 写的 `residue_id` 大 1**（源码是 `resind + 1`），2026.4 改正。按 `h5md/creator` 的版本减回去。
- SDK 写自己的模块 `h5md/modules/molecular_sdk`：每个字段一列，文字存成索引加 `<字段>_table`，-1 表示缺失。键写在规范的 `/connectivity/bonds`，键级在模块的 `bond_order`。
- 没用 VMD 的 `/parameters/vmd_structure`：它拿残基号当残基名表的下标，存不了真实残基号。

## 写

- 粒子组叫 `system`，不再叫 `all`：GROMACS 只认这个名字。读取时组名不限。
- 默认双精度，无损。GROMACS 只读单精度，用 `--h5md-precision single`。
- `unit` 用变长字符串：MDAnalysis 把定长字符串读成字节，认不出单位。
- 有的帧没有速度或力时，步数必须递增，否则对不上帧，直接报错。

MDAnalysis 2.10.0 按帧号取速度和力，不看 `step`，所以读不了力比坐标稀疏的文件，SDK 和 GROMACS 写的都一样。
