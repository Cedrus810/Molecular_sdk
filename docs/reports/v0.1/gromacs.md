# M03 GROMACS 拓扑读取验证报告

日期：2026-12-24  
范围：GROMACS `.top`/`.itp` 与必要 `.mdp` 设置的声明子集。  
状态：已实现并通过本地 Rust 测试、fixture 校验和严格 Clippy；2026-12-24 的 M07 已用一个小体系完成真实 `gmx grompp` 加载与单点能量/力对照，2026-12-26 又完成 ff14SB 1UBQ 的 LEaP improper 重排和 GROMACS/AMBER 对照，详见 [`independent-validation.md`](independent-validation.md) 第 4 节与 [`improper-reordering.md`](improper-reordering.md)。

2026-12-25 收尾补充：top/gro/mdp 写出器、AMBER → GROMACS 转换执行和 CLI 多文件事务输出已实现。修复 `nrexcl 0` 下 1–4 例外对未同时排除导致的双重计数后，带水二肽真实 GROMACS 能量为 `-9669.565430 kJ/mol`，与 SDK `-9669.566047 kJ/mol` 在冻结容差内一致。F23 的 SETTLE H–H 约束不再被误判为缺失化学键；读入再写出后真实 GROMACS 能量为 `26072.537109 kJ/mol`。严格 Clippy 通过。

## 1. 交付内容

`mol-io::gromacs` 新增：

- `GromacsTopologyReader::read_path`：从顶层 `.top` 读取受控 include 图，解析参数和分子模板，展开 `[molecules]` 实例。
- `GromacsTopology`：同时持有 `Structure`、`Topology`、`Hamiltonian`、defaults、原子类型、分子实例、警告和来源文件。
- `GromacsMdp::read_path`：解析必要运行设置并可通过 `GromacsTopology::apply_mdp` 应用到 Hamiltonian。
- `GromacsReadOptions`：限制 include 根目录、深度、文件数、扩展字节数、原子数和显式非键对数。

公开入口经 `mol-io` 和 `molecular-sdk` 重新导出。

## 2. 声明子集

- 预处理器：对象宏 `#define`/`#undef`、`#ifdef`/`#ifndef`/`#else`/`#endif`、引号或尖括号 include、分号注释和反斜杠续行。
- Include 必须位于调用者批准的根目录内；绝对路径、根目录逃逸、循环、过深和过多文件均拒绝。
- `[defaults]`：非键函数 1，组合规则 1/2/3。
- `[atomtypes]`：质量、电荷、粒子类型、V/W，以及可选 bonded type 和原子序数。
- `[moleculetype]`、`[atoms]`、`[bonds]`、`[angles]`、`[dihedrals]`、`[constraints]`、`[exclusions]`、`[pairs]`、`[pairtypes]`、`[nonbond_params]`、`[system]`、`[molecules]`。
- 函数子集：谐和键 1、谐和角 1、proper 周期二面角 1、improper 周期二面角 4、约束 1。
- 分子实例展开时重映射局部原子索引；同一四原子组上的多个二面角势保留在 Hamiltonian，Topology 只保留一个几何关系。
- 根据化学键和约束的最短图距离生成 `nrexcl` 排除；`[pairs]` 列出的 1-4 对替换相应排除并成为例外；`gen-pairs` 只提供参数，不增加原子对。
- 普通非键对按原子电荷、类型和类型对表保存（见 ADR 009），1-4 例外为显式 LJ126/Coulomb 项；组合规则 1 的 C6/C12 先几何组合再转换为 σ/ε。
- MDP 映射 `pbc`、`coulombtype`、`rvdw`/`rcoulomb`、`vdw-modifier` 和 `rvdw-switch`。冲突截断保留警告，不猜测单一截断。

未知 section、函数类型、自由能 B 态列、虚拟位点构造参数和当前 IR 无法表示的长程算法均拒绝。

## 3. 样例与测试

样例位于 `tests/fixtures/gromacs/`，并登记为 F06–F09：

- 四原子链，含两个同组 proper 二面角势和显式 1-4 对。
- 第二个受限分子实例化两份，验证跨分子普通非键作用。
- include、对象宏和条件编译。
- 组合规则 2 的 σ/ε、`pairtypes` 覆盖和 `nonbond_params` 覆盖。
- MDP 周期边界、cut-off Coulomb 和 force-switch。

`crates/mol-io/tests/gromacs.rs` 的 7 个集成测试覆盖：

1. include/宏/模板展开、原子顺序、重复二面角势和项计数。
2. MDP 应用、显式项能量评估和合力为零。
3. include 根目录逃逸、循环和不支持的函数类型。
4. 原子数与显式非键对安全上限。
5. 1-4 对的 fudgeLJ/fudgeQQ，以及未列入 `[pairs]` 的对保持排除。
6. 组合规则 1 的 C6/C12 到 LJ126 转换。
7. MDP 截断冲突警告和非法切换距离。

## 4. 本地验证

```text
cargo test -p mol-io --test gromacs             passed：7 tests，0 failed
cargo test -p mol-io                             passed：39 tests，0 failed
cargo clippy -p mol-io --all-targets -- -D warnings  passed
cargo xtask verify-fixtures                      passed：F01–F09
cargo xtask package --output target/package-m03-final  passed
```

最终发布包为 `target/package-m03-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `82b7a6468fb5100c4e295b7692ec821555e55bc92cb8400448a7c0a563dfee47`。包内校验包含 `docs/decisions/002-gromacs-subset.md`、`docs/reports/v0.1/gromacs.md` 和嵌套的 `fixtures/gromacs/`；`SHA256SUMS` 全部通过，CLI XYZ 冒烟通过。完整 workspace 结果记录在 [`current-progress.md`](../current-progress.md)。首次并行 workspace 测试曾遇到 rustc `SIGBUS`，串行重跑通过；未观察到测试断言失败。

## 5. 当前限制

- 这是非流式拓扑读取器；写出器覆盖声明的 top/gro/mdp 子集。
- 只支持声明子集，不是完整 GROMACS 力场语言。
- 例外对与类型对的总数默认上限 1,000,000；超限失败而不静默截断。
- 不执行约束求解、虚拟位点构造或力回传。
- MDP 保存当前 IR 能表达的设置，包括 PME 的 `ewald-rtol`、`fourierspacing`、`fourier-nx/ny/nz` 和 `pme-order`；`h-bonds`/`all-bonds` 会物化为显式约束，角度约束仍拒绝。
- M07 已完成小体系、周期带水体系、六个转换方向的四构型、参数负对照、PME 和约束跨引擎验收。

## 6. 2026-12-26 LEaP improper 重排

- 实现 `_FF_AMBER_LEAP_ATOM_REORDERING` 的逐行宏状态、匹配类型方向、整体反序、improper 首次出现集合和非中心原子排序；显式参数项也按默认类型信息重排。
- 新增 F32/F33：`pdb2gmx -ff amber14sb` 生成的 1231 原子 1UBQ。1237 个键、2257 个角、4040 个非零 proper 和 216 个 improper 均与 GROMACS TPR 逐项一致。
- SDK GROMACS improper-only 为 `30.936341338458 kJ/mol`；GROMACS 原生为 `30.936199`，AMBER sander 为 `30.936341338458`，原生引擎差 `0.000142338458 kJ/mol`。
- 当前 `crates/mol-io/tests/gromacs.rs` 共 27 个集成测试；完整 workspace 为 261 个测试。详细命令、误差表和限制见 [`improper-reordering.md`](improper-reordering.md)。

## 7. 2026-12-28 OPLS-AA、位置约束和 `define`

设计见 [ADR 018](../../decisions/018-rb-and-position-restraints.md)。

`gmx pdb2gmx -ff oplsaa` 生成 1UBQ：1231 原子，3293 个 RB 二面角，几何混合规则。MDP 写 `define = -DPOSRES`，602 个重原子有位置约束，参考坐标比当前坐标偏 0–0.02 nm。源拓扑由 GROMACS 2026.3 计算，转换后的文件由目标引擎计算。总能约 −2044 kJ/mol。

| 用例 | 能量差，kJ/mol | 力最大差，kJ/(mol·nm) |
|---|---:|---:|
| `opls_gromacs_to_gromacs` | 0 | 0.0010 |
| `opls_gromacs_to_openmm` | 0.012 | 0.047 |
| `opls_gromacs_to_amber`，不带约束 | 0.013 | 0.047 |
| 负对照：RB 角从顺式量起 | 2222 | 1256 |
| 负对照：参考坐标换成当前坐标 | 127 | 21.9 |

容差沿用 GROMACS 单精度那一套：力 0.01 + 1e-4 × 力，能量 0.001 + 1e-5 × 能量。

小体系由 gmx 给参考值，写进单元测试：

| 内容 | GROMACS | SDK 或转成 OpenMM 后 |
|---|---:|---:|
| 5 型二面角 | 2.39914 | 相差小于 1e-5 |
| 3 型，六个系数都不为零 | 3.61704 | 3.61704 |
| 三个轴力常数不同的约束，含跨边界的分子 | 2.93999 | 2.94000 |
| `-DFLEXIBLE` 的 TIP3P，键 + 角 | 0.15730 | 0.15730 |

查出的原有错误：

| 位置 | 错误 | 影响 |
|---|---|---|
| MDP 读取 | `define` 被忽略，没有提示 | `-DPOSRES` 的约束丢失；`-DFLEXIBLE` 的水仍按刚性处理 |
| 规划器，OpenMM、AMBER 写出器 | 几何混合被当成无法表达；同意损失后写出器仍拒绝 | OPLS 体系转不出去 |

12 处变异全部被测试抓到。

## 8. 2026-12-30 平底位置约束

体系同第 7 节。把 `pdb2gmx` 写的 602 条约束改成 2 型：八种几何轮流用，半径轮流取 0.005、−0.012、0.015、−0.03 nm，力常数 800–1401 kJ/mol/nm²。参考坐标比当前坐标偏 0–0.02 nm，所以有的约束起作用，有的不起作用。源拓扑由 GROMACS 2026.3 计算，总能 −2138.63 kJ/mol。

| 转换到 | 能量差 kJ/mol | 最大力差 kJ/mol/nm |
|---|---|---|
| GROMACS | 0.0 | 0.0010 |
| OpenMM | 0.0118 | 0.0488 |

误差和第 7 节的 1 型约束一样大，来自 GROMACS 的单精度。引擎用例 `flat_bottom_gromacs_to_gromacs`、`flat_bottom_gromacs_to_openmm`。

## 9. 2026-12-30 查表二面角

体系同第 7 节。把每三个 RB 二面角里的一个改成 8 型，用两张表：0 号 36 段，2 号 75 段，系数 0.5–2.0。表里的斜率故意不等于能量的差分，换成别的插值方式就对不上。源拓扑由 GROMACS 2026.3 计算，总能 −2205.25 kJ/mol。

| 用例 | 能量差 kJ/mol | 最大力差 kJ/mol/nm |
|---|---:|---:|
| `tabulated_dihedrals_gromacs_to_gromacs` | 0.0 | 0.0010 |
| `tabulated_dihedrals_gromacs_to_openmm` | 0.0112 | 0.046 |
| 负对照：斜率取反 | 0.87 | 261 |

误差和第 7 节一样大，来自 GROMACS 的单精度。单独试 OpenMM：同一个多项式在 Reference 和 CPU 平台上，303 个角度的能量差 1e-13 kJ/mol，力差 1e-11。

两个丁烷的小体系，GROMACS 给出 0.421206 kJ/mol，SDK 是 0.421214；用单精度重算是 0.421210。
