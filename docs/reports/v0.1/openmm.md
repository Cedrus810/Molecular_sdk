# M04 OpenMM System XML 读写验证报告

日期：2026-12-25  
范围：OpenMM 序列化 `System` XML 的 M04 声明子集。  
状态：读取器和写出器均已实现，并通过本地 Rust 测试、fixture 校验和严格 Clippy；M07 已用真实 OpenMM 完成源文件单点对照和两个写出器读回对照，详见 [`independent-validation.md`](independent-validation.md) 第 4 节。

## 1. 交付内容

`mol-io::openmm` 新增：

- `OpenMMSystemReader::read_path`：使用纯 Rust `roxmltree` DOM 读取序列化 System XML。
- `OpenMMSystemWriter::write_path`：写出声明子集的完整 System XML，使用最短可往返浮点格式，并在写盘前严格验证 IR。
- `OpenMMSystem`：同时持有 `Structure`、`Topology`、`Hamiltonian`、可选 `Cell`、Force 类型列表和警告。
- `OpenMMReadOptions`：限制输入字节数、原子数、Force 数、势能项数和显式非键对数。
- `ExceptionPair` 新增显式电荷乘积覆盖，与显式 LJ σ/ε 一起保存 OpenMM 例外参数。

公开入口经 `mol-io` 和 `molecular-sdk` 重新导出。

## 2. 声明子集

- 根元素 `System`、`type="System"`、`version="1"`；`ForceField` 模板 XML 明确拒绝。
- `PeriodicBoxVectors/A|B|C` 映射为 `Cell`，`Particles/Particle/@mass` 按序列化顺序创建原子。
- `Constraints/Constraint/@p1,@p2,@d` 映射为拓扑约束，不假设为化学键。
- `HarmonicBondForce` 1–2：`Bonds/Bond/@p1,@p2,@d,@k`。
- `HarmonicAngleForce` 1–2：`Angles/Angle/@p1,@p2,@p3,@a,@k`。
- `PeriodicTorsionForce` 1–2：`Torsions/Torsion/@p1,@p2,@p3,@p4,@periodicity,@phase,@k`。
- `NonbondedForce` 1–4，方法 0/1/2/4：NoCutoff、CutoffNonPeriodic、CutoffPeriodic、PME。Ewald 与 LJPME 拒绝。
- 非键粒子参数 `q`、`sig`、`eps` 使用 OpenMM 内部单位；普通对采用 Lorentz–Berthelot 混合。
- 非键例外保存显式 `q`、`sig`、`eps`；零电荷乘积且零 ε 的例外映射为排除，其他映射为显式例外对。
- `CMMotionRemover` 作为已知无势能力接受并记录警告；其他 Force 类型拒绝。
- 虚拟位点、非空全局参数/参数偏移、`includeDirectSpace=false`、未知元素和重复 section 均拒绝。
- 输入、原子、Force、项和非键对数量均有上限。

OpenMM System XML 不保存原子名称、元素、残基或链；读取器创建 `Particle1` 等通用名称，其他元数据保持缺失，调用者可另行附加已验证的结构标识。

## 3. 样例与测试

F10 位于 `tests/fixtures/openmm/system.xml`，包含 5 个粒子、1 个约束、3 个谐和键、2 个谐和角、同一四原子组的两个周期扭转、标准 NonbondedForce、6 个例外和 CMMotionRemover。

`crates/mol-io/tests/openmm.rs` 的 11 个集成测试覆盖：

1. System、Force、约束、例外和显式非键项计数及参数。
2. 多个扭转势保留、参考能量/力评估和合力为零。
3. ForceField 模板、未知 Force、Ewald/LJPME 拒绝。
4. 虚拟位点、参数偏移、关闭直接空间和未知 section 拒绝。
5. 输入、原子、项和非键对安全上限。
6. NoCutoff、缺少 NonbondedForce 和显式无静电设置。
7. 损坏 XML 和非法切换距离。
8. F10 写出/读回、必需 XML section 和参考能量/力一致性。
9. F19 带水体系写出/读回和参考数值一致性。
10. AMBER 丙氨酸二肽转为 OpenMM System 后的写出/读回一致性。
11. NBFIX、plain cutoff、force switch、potential shift 和虚拟位点拒绝。

## 4. 本地验证

```text
cargo fmt --all -- --check                         passed
cargo test -p mol-io --test openmm                 passed：11 tests，0 failed
cargo test -p mol-model --test topology            passed：6 tests，0 failed
cargo clippy -p mol-io --all-targets -- -D warnings  passed
cargo test --workspace                             passed：168 tests，0 failed
cargo clippy --workspace --all-targets -- -D warnings  passed
cargo build --workspace                           passed
cargo xtask verify-fixtures                      passed：F01–F25
cargo xtask package --output target/package-m04-final  passed
```

168 个测试的分布为 Core 19、I/O 73、CLI 单元测试 1、CLI 集成测试 20、Topology 6、Hamiltonian 12、Conversion Planner 15、Selection 9、System Slice 10、xtask 3。`cargo xtask` 曾出现 stale-file-handle 链接诊断，但 Cargo 重试后成功执行 fixture 校验。

最终发布包为 `target/package-m04-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `664f795705a754ff0d67bb99b1cfca581346941262d739bb0d66d17311eb3776`。包内 `SHA256SUMS` 全部通过，包含 OpenMM ADR、报告和 F10 样例，CLI XYZ 冒烟通过。

## 5. 当前限制

- 这是非流式读写器；不提供自定义 Force、CMAP、RB torsion 或 AMOEBA 写出。
- 只支持声明 Force 子集；CustomForce、CMAP、RB torsion、AMOEBA 等均拒绝。
- 不执行约束求解、虚拟位点构造或力回传。
- 普通非键对按原子电荷、类型和类型对表保存（见 ADR 009）；例外对与类型对的总数默认上限 1,000,000。
- PME 的 `alpha`/`ewaldTolerance` 和显式网格可读写到 IR；参考评估器不执行 PME、力切换或势能切换。OpenMM 固定五阶插值，部分网格和 GROMACS `fourierspacing` 明确拒绝。
- 受约束拓扑键可以没有谐和键项；若两者同时存在则拒绝，避免约束键被重复计算。
- M07 已完成源文件单点对照、丙氨酸二肽和 F19 带水体系的写出器真实 OpenMM 读回对照，以及六个转换方向的四构型和参数负对照。
