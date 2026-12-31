# GROMACS LEaP improper 原子重排验收

日期：2026-12-26  
状态：**已实现，并通过真实 GROMACS 2026.3 与 AmberTools 24 sander 对照**

## 1. 实现内容

`GromacsTopologyReader` 现在按 `grompp` 的规则处理
`_FF_AMBER_LEAP_ATOM_REORDERING`，不再拒绝含 improper 的 ff14SB/ff19SB 拓扑。

- 预处理器为每条数据行记录当时的宏状态，因此支持按行 `#define`/`#undef`。
- 默认参数查找返回匹配项的类型串方向；`X` 在重排时按空格处理。
- 力常数非零时，先按匹配类型串执行整体正反序置换。
- improper 额外维护按类型和按原子索引的首次出现集合；首次出现保持顺序，
  后续出现仅排序第 0、1、3 个原子，第 2 个中心原子固定。
- 显式写出参数的扭转项仍使用默认类型信息决定是否重排；没有匹配默认类型时
  保持显式项原顺序。这与 `grompp` 的 `defaultInteractionsOfType` 调用顺序一致。

主要改动：

- `crates/mol-io/src/gromacs/preprocess.rs`：逐行保存 LEaP 宏状态。
- `crates/mol-io/src/gromacs/bonded.rs`：匹配方向、LEaP 重排状态与置换。
- `crates/mol-io/src/gromacs/parse.rs`：在默认类型查找阶段应用重排。
- `crates/mol-io/src/gromacs/mod.rs`：移除旧拒绝路径。
- `crates/mol-io/tests/gromacs.rs`：新增 5 个回归测试。

## 2. 真实样例

F32/F33 是蛋白-only 1UBQ 经 GROMACS 2026.3 `pdb2gmx -ff amber14sb -water none -ignh`
生成的 1231 原子体系，再由 `grompp -pp` 展开。由于 `grompp -pp` 会剥掉预处理器指令，
F32 在展开文件开头恢复了 `_FF_AMBER_LEAP_ATOM_REORDERING`。

- 1237 个谐和键。
- 2257 个谐和角。
- 4040 个非零 proper 周期二面角。
- 216 个 improper 周期二面角。

## 3. 自动验证

```text
cargo fmt --all -- --check                         passed
cargo test --workspace                             passed: 261 tests
cargo clippy --workspace --all-targets -- -D warnings  passed
cargo xtask verify-fixtures                        F01–F33 passed
cargo xtask validate-native                        39 exports; C/C++ sanitizers passed
cargo xtask validate-engines --require-all         47/47 cases passed
```

新增测试覆盖首次 improper 不变、后续 improper 重排、中心原子固定、通配符按空格
排序、显式参数使用默认类型信息、逐行宏开关和关闭重排时的行为。F32 回归还冻结了
SDK improper 总能 `30.936341338458 kJ/mol`。

## 4. 与 GROMACS 逐项对照

用 `gmx dump -s ubq.tpr` 读出 GROMACS 实际相互作用列表，与 SDK Hamiltonian
按原子组和参数逐项比较；proper 二面角允许整体反序等价。

| 分项 | 数量 | 最大绝对误差 | 结果 |
|---|---:|---:|---|
| 键长 | 1237 | 0 | 通过 |
| 键力常数 | 1237 | 0.4 kJ/(mol nm²) | 通过（TPR 单精度舍入） |
| 角平衡值 | 2257 | 4.96e-13 rad | 通过 |
| 角力常数 | 2257 | 0 | 通过 |
| proper 相位 | 4040 | 2.07e-13 rad | 通过 |
| proper 力常数 | 4040 | 3.7e-7 kJ/mol | 通过 |
| improper 相位 | 216 | 2.07e-13 rad | 通过 |
| improper 力常数 | 216 | 8.0e-7 kJ/mol | 通过 |

GROMACS 原生 `Per.-Imp.-Dih.` 为 `30.936199 kJ/mol`，SDK 为
`30.936341338458 kJ/mol`，绝对差 `0.000142338458 kJ/mol`。

## 5. 与 AMBER 对照

同一蛋白-only 1UBQ 由 AmberTools 24 `tleap` 的 `leaprc.protein.ff14SB` 建立，
同样产生 216 个 improper。为排除坐标差异，将 F33 的 GROMACS 坐标按残基和残基内
原子顺序映射到 AMBER 原子顺序；76 个残基、1231 个原子全部匹配，元素无冲突。
HIS/HIE 仅作残基名归一化，不改变原子或参数。

随后将 proper 二面角力常数置零，只用 sander 的 `DIHED` 分量读取 improper 能量：

| 来源 | improper 能量 (kJ/mol) |
|---|---:|
| GROMACS 2026.3 `Per.-Imp.-Dih.` | 30.936199 |
| AMBER 24 sander `DIHED`（proper 置零） | 30.936341338458 |
| SDK GROMACS improper-only | 30.936341338458 |
| SDK AMBER improper-only（同一映射坐标） | 30.936314182329 |

GROMACS 与 AMBER 原生差值 `0.000142338458 kJ/mol`。AMBER 的 kcal/mol 结果按
`1 kcal = 4.184 kJ` 转换。

复现时使用的主要命令：

```bash
gmx pdb2gmx -f protein.pdb -o ubq.gro -p topol.top -ff amber14sb -water none -ignh
gmx grompp -f energy.mdp -c ubq.gro -p topol.top -o energy.tpr
gmx mdrun -s energy.tpr -deffnm energy -rerun ubq.gro
printf '4\n' | gmx energy -f energy.edr -o improper-energy.xvg

tleap -f tleap.in
sander -O -i sander.in -o sander.out -p improper-only.prmtop -c mapped.inpcrd
```

`mapped.inpcrd` 使用 F33 坐标，按残基和残基内原子顺序映射到 tleap 的原子顺序；
`improper-only.prmtop` 由 SDK 读取 tleap 原始 prmtop 后将 proper 力常数置零写出。

## 6. 当前限制

- ff19SB 的 CMAP 仍拒绝；ff14SB 的不含 CMAP 蛋白拓扑已可读取。
- 只支持当前声明的二面角函数 1/4/9；其他函数仍明确拒绝。
- 重排状态与 `grompp` 一样跨越同一预处理过程中的所有分子类型定义。
- 本次比较 improper 能量和全部成键分项；没有把 improper 力单独导出为原生引擎报告。
