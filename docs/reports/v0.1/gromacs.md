# M03 GROMACS 拓扑读取验证报告

日期：2026-12-24  
范围：GROMACS `.top`/`.itp` 与必要 `.mdp` 设置的声明子集。  
状态：已实现并通过本地 Rust 测试、fixture 校验和严格 Clippy；2026-12-24 的 M07 已用一个小体系完成真实 `gmx grompp` 加载与单点能量/力对照，详见 [`independent-validation.md`](independent-validation.md) 第 4 节。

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

未知 section、函数类型、自由能 B 态列、虚拟位点构造参数、SETTLE 和当前 IR 无法表示的长程算法均拒绝。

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
- MDP 只保存当前 IR 能表达的设置；PME、长程色散校正和约束算法仍只作元数据或警告。
- M07 已完成小体系、周期带水体系和六个转换方向的四构型及参数负对照；PME 等更广范围的数值验收仍未完成。
