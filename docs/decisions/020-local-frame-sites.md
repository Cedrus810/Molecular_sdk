# ADR 020：固定距离的虚拟位点和 SMIRNOFF `VirtualSites`

日期：2026-12-30  
状态：已实现；证据见 [`../reports/v0.1/smirnoff.md`](../reports/v0.1/smirnoff.md) 第 10 节

## 几何

新增 `VirtualSiteGeometry::LocalFrame`，定义与 OpenMM `LocalCoordinatesSite` 相同：三组权重给出原点和两个方向，位点在随父原子转动的坐标系里坐标固定。它与已有的线性权重不同：线性权重的位点离父原子的距离随键长变，局部坐标系的不变。

| 引擎 | 写成 |
|---|---|
| OpenMM | `LocalCoordinatesSite`，原样 |
| GROMACS | 能对应时写 `2fd`、`3fd`、`3fad`；离开父原子平面的、四个父原子的没有对应类型，规划器拦下 |
| AMBER | 只支持刚性水 |

GROMACS 的这三种类型也能读。

## 刚性分子

父原子两两都有约束时，局部坐标系等于一组固定权重，转 GROMACS 和 AMBER 时先换成权重（`simplify_rigid_virtual_sites`）。TIP4P、OPC 变成三父原子线性型，TIP5P 变成面外型，三个引擎都能写。能量、净力、力矩不变；位点力在三个原子间的分法不同，差别是约束内力。C 接口打开体系时也先换，所以水模型不会出现新的位点类型。

## SMIRNOFF 规则

- 每个父原子（标号 1）按名字各取最后一条匹配的规则。`all_permutations` 每种原子次序放一个位点，`once` 只放一个。
- `charge_increment` 从位点移给各标号原子，叠加在输入电荷或 `LibraryCharges` 上。
- 位点沿用父原子的排除和 1–4。只支持 `exclusion_policy="parents"`，已发布的文件都是它。
- 位点排在所有原子之后，和 Interchange 一样。转 GROMACS、AMBER 时会移到各自分子里。
- 没有照搬 OpenFF 工具包对父原子连接数的限制，那是它限制测试范围用的。

## 顺带改掉的检查

GROMACS 读写器原来要求 `[ pairs ]` 里都是 1–4 对，带位点的分子因此过不去。写出时每一对都写明参数并列入排除，任意距离都成立，检查删除。读取时改为要求这一对已被排除（`nrexcl` 或 `[ exclusions ]`）：没排除的话 GROMACS 会把它和普通非键相加，而 IR 的例外是替换。原来 `nrexcl = 2` 加 1–4 对会读错，现在报错。
