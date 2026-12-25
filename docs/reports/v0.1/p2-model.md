# P2 拓扑与 Hamiltonian IR 验证报告

日期：2026-12-24  
范围：M01 Topology、M02 Hamiltonian IR 与显式项参考评估。  
状态：已实现并通过本地 Rust 测试、格式检查和严格 Clippy；尚未接入 GROMACS、OpenMM 或 AMBER 适配器，不属于 P2 跨引擎验收。

## 1. 交付内容

新增 `mol-model` crate，并通过 `molecular-sdk` 统一出口公开：

- Topology：键、角、proper/improper 二面角、排除对、例外对、约束、虚拟位点。
- 强类型项 ID：`BondTermId`、`AngleTermId`、`DihedralTermId`、`ExclusionId`、`ExceptionPairId`、`ConstraintId`、`VirtualSiteId`。
- Hamiltonian：带原子顺序、函数、参数、单位和来源的显式势能项。
- 非键组合规则与运行设置：边界条件、长程静电、截断、切换函数和介电常数。
- `Hamiltonian::validate` 与 `Hamiltonian::evaluate_reference`。

Topology 校验覆盖 ID 与向量下标一致性、原子引用、重复项、排除/例外冲突、约束参数和虚拟位点依赖环。Builder 对键、角、proper 二面角和成对项使用规范化顺序检测反向重复；improper 二面角保留来源顺序。

## 2. 参考公式与单位

内部单位沿用 Core 契约：长度 nm、角度 rad、能量 kJ/mol、力 kJ/(mol·nm)。

| 函数 | 能量公式 | 参数维度 |
|---|---|---|
| 谐和键 | `U = ½ k (r − r₀)²` | `k`: kJ mol⁻¹ nm⁻²；`r₀`: nm |
| 谐和角 | `U = ½ k (θ − θ₀)²` | `k`: kJ mol⁻¹ rad⁻²；`θ₀`: rad |
| 周期二面角 | `U = k [1 + cos(nφ − phase)]` | `k`: kJ/mol；`n`: 正整数；`phase`: rad |
| LJ126 | `U = 4ε[(σ/r)¹² − (σ/r)⁶]` | `σ`: nm；`ε`: kJ/mol |
| Coulomb | `U = 138.9354576440765 q₁q₂ / r` | `q₁q₂`: 元电荷平方；`r`: nm |

参考评估接收 `[x0, y0, z0, x1, ...]` 顺序的 Cartesian nm 坐标，返回同布局力数组。力按 `F = −∂U/∂r` 计算；键、角、二面角、LJ 和 Coulomb 均使用解析梯度。

非键组合规则目前只保存和校验，不用于隐式生成原子对。调用者必须把要评估的非键相互作用实例化为显式 `NonbondedLj126` 或 `NonbondedCoulomb` 项。

## 3. 测试证据

`crates/mol-model/tests/topology.rs`：

1. 四原子链加第二独立分子的完整 Topology 校验。
2. Builder 拒绝反向重复键、角、proper 二面角、排除、例外和约束。
3. Builder 拒绝自引用、重复父节点、非有限缩放和非正约束距离。
4. 公开可变状态中的 ID 错位和越界原子引用。
5. 公开可变状态中的重复计数。
6. 排除与例外重叠、虚拟位点依赖环。

`crates/mol-model/tests/hamiltonian.rs`：

1. 谐和键手算能量 `0.2 kJ/mol` 与力 `±20 kJ/(mol·nm)`。
2. 谐和角手算能量及逐坐标有限差分力。
3. 正、负和跨 ±π 附近的周期二面角有限差分力，并检查合力为零。
4. LJ126 手算能量及有限差分力。
5. Coulomb 手算能量及有限差分力。
6. 跨分子显式键与 Coulomb 项累加，不生成未声明隐式对。
7. 非法周期数、越界引用、坐标长度、非有限坐标、零距离和非法运行设置。

二面角有限差分测试发现并修正了第四原子力符号及中间原子力组合项符号。修正后三类构型的全部分量均通过中心有限差分，容差为 `2×10⁻⁶ (1 + |F_numeric|)`。

## 4. 本地验证

```text
cargo fmt --all -- --check                         passed
cargo test -p mol-model                            passed：13 tests，0 failed
cargo clippy -p mol-model --all-targets -- -D warnings  passed
```

测试分布：Topology 6、Hamiltonian 7。完整 workspace 验证结果记录在 [`current-progress.md`](current-progress.md)。

## 5. 当前限制

- 只评估显式势能项；不生成非键对、不应用组合规则、截断、切换、PME 或反应场。
- 约束和虚拟位点只做拓扑校验，不执行约束求解或虚拟位点力回传。
- improper 项保存中心原子和来源顺序，但当前参考函数按传入四原子顺序计算周期二面角；来源适配器必须负责 improper 次序映射。
- GROMACS 与 OpenMM 已有声明读取子集，见 [`gromacs.md`](gromacs.md) 和 [`openmm.md`](openmm.md)；AMBER 和 LAMMPS 适配器尚未实现。
- 尚无独立引擎单点能量/力对照；M07 仍需在适配器接入后执行。
