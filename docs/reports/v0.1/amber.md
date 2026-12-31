# M05 AMBER prmtop/inpcrd 读写验证报告

日期：2026-12-24  
范围：AMBER 现代 prmtop 与 ASCII inpcrd 的 M05 声明子集。  
状态：读取器、写出器、IR 映射和本地回归已实现；2026-12-24 的 M07 已补上真实 sander 加载与单点能量/力对照，详见 [`independent-validation.md`](independent-validation.md) 第 4 节。ParmEd 参数回读和更广范围的外部验证仍未执行。

## 1. 交付内容

`mol-io::amber` 新增：

- `AmberTopologyReader::read_path`：解析 `%FLAG`/`%FORMAT` 定宽 prmtop，物化为 `Structure`、`Topology` 和 `Hamiltonian`。
- `AmberInpcrdReader::read_path`：读取 ASCII inpcrd 的标题、原子数、时间、坐标、可选速度和可选盒。
- `AmberSystemReader::read_paths`：组合读取两种文件，检查原子数及盒矢量一致性。
- `AmberTopologyWriter::write_path`：从 IR 写出现代 prmtop，反转换单位并生成 packed 索引、排除/1–4 和 LJ A/B。
- `AmberInpcrdWriter::write_path`：写出 ASCII inpcrd 的坐标、可选速度/时间及正交或三斜盒。
- `AmberSystemWriter::write_paths`：组合写出两种文件；三斜系统由 inpcrd 保存盒。
- `AmberReadOptions`：限制输入字节数、原子数、势能项数和显式非键对数。
- `AmberTopology`/`AmberTopologyData` 保存原子电荷；`AmberCoordinates` 和 `AmberSystem` 为组合结果类型。

公开入口经 `mol-io` 和 `molecular-sdk` 重新导出。

## 2. 声明子集

- 接受现代 `%VERSION`/`%FLAG`/`%FORMAT` prmtop；拒绝旧式拓扑、CMAP、AMOEBA、扰动和额外位点文件。
- 解析 POINTERS、原子/残基/链、原子类型、键、角、proper/improper 二面角、排除列表和 LJ A/B 矩阵。
- 支持 `10I8`、`5E16.8`、`20a4` 等定宽记录；packed 原子索引解码为内部零基索引。
- 键、角、二面角能量分别按 `4.184`、`4.184`、`4.184` 从 kcal/mol 单位转换到 kJ/mol 单位；键、角力常数再乘 2，因为 AMBER 用 `K(x−x₀)²`，IR 用 `½k(x−x₀)²`；键长度从 Å 转为 nm。
- 电荷除以 AMBER 的 `18.2223`；LJ 参数使用 `sigma = (A/B)^(1/6)`、`epsilon = B²/(4A)`，再转换长度和能量单位。
- 由连接关系和显式列表构建排除；活动二面角生成 1–4 例外。SCEE/SCNB 是除数，电荷与 LJ 缩放分别为 `1/SCEE`、`1/SCNB`。
- 多个二面角势保留为独立 Hamiltonian 项，但同一 1–4 对只在缩放一致时去重。
- 普通对按原子电荷、类型和类型对表保存（见 ADR 009），1–4 对为显式 LJ126/Coulomb 项；例外对与类型对的总数默认最多 1,000,000。
- inpcrd 坐标从 Å 转为 nm，速度按 `20.455` 转为 Å/ps 后再转为 nm/ps；盒角从度转为弧度。
- prmtop 支持正交和截断八面体盒；一般三斜盒要求 inpcrd 提供盒。组合读取时两处盒必须一致。
- 写出器支持现代 prmtop 的谐和键/角、周期 proper/improper 二面角、排除、1–4 SCEE/SCNB 和 LJ A/B；inpcrd 支持 lower-triangular 三斜盒。
- 写出前验证结构键与拓扑键、1–2/1–3 排除、活动二面角与例外对、原子类型 LJ 参数及 Coulomb 乘积；无法表达的设置明确拒绝。
- prmtop 写出为正交盒；三斜系统使用无盒 prmtop 加含盒 inpcrd。原子名、原子类型、残基名和链名限制为 4 个 ASCII 字符。
- 源字符串、警告和来源文件列表由格式重新生成，不作为 AMBER 物理语义保存。

## 3. 样例与测试

F11/F12 为 `tests/fixtures/amber/chain.prmtop` 和 `chain.inpcrd`，包含 4 个原子、3 个键、2 个角、1 个 proper 二面角、5 个排除和 1 个 1–4 例外。

`crates/mol-io/tests/amber.rs` 的 14 个集成测试覆盖：

1. packed 索引、原子/残基/链、拓扑计数和势能单位。
2. inpcrd 坐标、速度、时间与盒。
3. 组合读取的原子数和盒一致性。
4. 旧式、损坏、越界、负 LJ、零 SCEE 和负周期数拒绝。
5. 输入、原子、项和非键对安全上限。
6. LJ A/B 到 sigma/epsilon 的转换及 1–4 缩放。
7. 谐和角单位和电荷缩放。
8. 系统写出后读回的结构、拓扑、电荷、坐标、速度、能量和力。
9. 同组多个二面角势及 improper 标志往返。
10. inpcrd 三斜盒、可选字段及力/步数/标题损失拒绝。
11. 三斜系统使用 inpcrd 保存盒并往返。
12. 约束近似为键、非单键键级和不一致 Coulomb 项拒绝。

## 4. 本地验证

```text
cargo fmt --all -- --check                         passed
cargo test -p mol-io --test amber                 passed：14 tests，0 failed
cargo test --workspace                             passed：110 tests，0 failed
cargo clippy --workspace --all-targets -- -D warnings  passed
cargo build --workspace                            passed（独立目标目录，见下方）
cargo xtask verify-fixtures                       passed：F01–F12
cargo xtask package --output target/package-m05-writer-final  passed
```

110 个测试的分布为 Core 19、I/O 58（32 单元 + 12 AMBER + 7 GROMACS + 7 OpenMM）、CLI 单元测试 1、CLI 集成测试 19、Topology 6、Hamiltonian 7。默认 target 目录的 workspace build 曾出现 lld `Stale file handle` 链接诊断；使用 `CARGO_TARGET_DIR=/tmp/molecular-sdk-m05-build cargo build --workspace -j 1` 从独立目标目录完整构建通过。

最终发布包为 `target/package-m05-writer-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `e30665968eaed6328e65b5ea2771170887b002a9f7b531a5f92785ca8e735a87`。包内 `SHA256SUMS` 全部通过，包含 AMBER ADR、报告和 F11/F12 样例，CLI XYZ 冒烟通过。

## 5. 当前限制

- 这是非流式读取器和写出器；不提供 CLI AMBER 转换路径。
- 不支持 CMAP、AMOEBA、10–12、扰动、额外位点、约束求解或力回传；约束写出近似为键，需外部 `ntc`/`ntf`。
- prmtop 不定义截断和长程静电算法；参考评估器只计算显式项。
- 1–4 缩放不一致时保留 conventional defaults 并发出警告，显式例外项才是权威值。
- M07 已用一个真实丙氨酸二肽完成 sander 加载、单点能量/力对照和写出文件回读；ParmEd 参数回读、周期体系及多分子写出仍未验证。
