# M06 严格转换规划器验证报告

日期：2026-12-25  
范围：GROMACS、OpenMM System XML 与 AMBER prmtop/inpcrd 目标的语义转换规划。  
状态：`mol-convert`、公开 API 和 15 个回归测试已实现；六个方向的转换执行和真实引擎单点对照已全部通过。

## 1. 交付内容

新增 `mol-convert` crate，仅依赖 `mol-core`、`mol-model` 和 Serde：

- `ConversionPlanner::plan(&ConversionRequest) -> MolResult<ConversionPlan>`。
- `ConversionRequest`：源/目标格式、Structure、Topology、Hamiltonian、可选 cell/coordinates、坐标是否单独保存和策略。
- `ConversionPolicy`：默认不批准任何损失；`LossKind` 必须逐项显式批准。
- `ConversionPlan`：`Ready`、`ReadyWithApprovedLosses` 或 `Blocked`，以及 `Exact`、`Approximate` 或 `NotEstablished` 等价性。
- `Mapping`、`UnitChange`、`FieldLoss`、`PlanIssue`、`ConversionSummary` 和 `ImplementationStatus`。
- 稳定 snake_case Serde 标签，可直接序列化为 JSON 报告。
- 公开入口经 `molecular-sdk` 重新导出。

规划器与文件 I/O 分离。OpenMM 与 AMBER 已有写出器；GROMACS 仍只有读取器，因此语义可表达但 `execution_ready = false`。

## 2. 严格规则

- 所有请求先验证 Structure、Topology、Hamiltonian、坐标粒子数和双处盒一致性。
- 所有目标都要求正有限原子质量；周期边界必须有盒；截断静电必须有 cutoff；力切换必须有 switch distance。
- 未知边界或未知长程静电设置默认阻断精确等价；只有显式批准 `UnknownRunSettings` 后才形成近似计划。
- 非键 1–2/1–3 非零缩放、组合规则不匹配、不可表达元数据、约束、虚拟位点、坐标字段损失均进入 `FieldLoss`。
- 未批准的损失产生 `loss_not_approved` 阻断；已批准损失仍使等价性为 `Approximate`。
- GROMACS 目标支持声明内的键、角、proper/improper 扭转、约束、排除、例外、三种组合规则和 MDP 设置；键级、形式电荷、虚拟位点及坐标 time/step/forces 有损失。
- OpenMM 目标支持粒子/质量、约束、谐和键角、周期扭转、例外和方法 0/1/2/4；名称/元素/残基/链、键级、形式电荷、improper 分类、虚拟位点和坐标不保留。
- 当 `coordinates_preserved_separately = true` 时，OpenMM 目标不再报告坐标损失。
- AMBER 目标额外检查 4 字符 ASCII 名称、已知元素、顺序源编号、残基连续有序、链完全使用、结构键与拓扑键一致、1–2/1–3 排除及活动二面角与例外对一致。
- AMBER 组合规则必须为 Lorentz–Berthelot；prmtop 不保存 cutoff、switching、dielectric 或长程静电设置。三斜盒由 inpcrd 保存，当前写出器要求 lower-triangular cell。

## 3. 单位与映射报告

- GROMACS：内部 rad 转为拓扑角度 degrees。
- OpenMM：声明子集沿用内部 nm、kJ/mol、e、ps、rad。
- AMBER：nm→Å、kJ/mol→kcal/mol、kJ mol⁻¹ nm⁻²→kcal mol⁻¹ Å⁻²、电荷×18.2223、速度÷2.0455、盒角 rad→degrees。
- 映射覆盖原子、残基、链、键、角、二面角、排除、例外、约束、虚拟位点、非键项、盒和坐标，并给出目标字段和数量。

## 4. 回归测试

`crates/mol-convert/tests/planner.rs` 的 15 个集成测试覆盖：

1. 语义就绪与目标 writer 可用性分离。
2. AMBER 单位反转换和已批准损失。
3. OpenMM 元数据与键级损失审批。
4. GROMACS 坐标 time/step/forces 损失。
5. 未知运行设置默认阻断和显式近似。
6. 非 Lorentz–Berthelot 组合规则及 O(N²) 替代方案。
7. AMBER 元数据、约束和运行设置损失。
8. 无效 IR 与坐标数量不一致返回错误。
9. 周期盒和 cutoff 缺失的稳定阻断码。
10. 汇总与映射的确定性。
11. OpenMM plain cutoff 与 potential shifting 损失。
12. AMBER 拓扑分类与原子质量校验。
13. JSON Serde 往返和稳定 snake_case 标签。
14. OpenMM potential shifting 的 `RunSettings` 损失。
15. AMBER 例外对可为 proper 二面角端点对的子集。

## 5. 本地验证

```text
cargo fmt --all -- --check                         passed
cargo test -p mol-convert                          passed：13 tests，0 failed
cargo clippy -p mol-convert --all-targets -- -D warnings  passed
cargo test --workspace                             passed：123 tests，0 failed
cargo clippy --workspace --all-targets -- -D warnings  passed
cargo build --workspace                            passed（独立目标目录）
cargo xtask verify-fixtures                       passed：F01–F12
cargo xtask package --output target/package-m06-final  passed
```

123 个测试的分布为 Core 19、I/O 58、CLI 单元测试 1、CLI 集成测试 19、Topology 6、Hamiltonian 7、Conversion Planner 13。默认 target 目录曾出现 lld `Stale file handle` 链接诊断；独立目标目录构建用于确认 workspace 构建结果。

最终发布包为 `target/package-m06-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `adea967f6afb563b489213900fccfe742fcc2c306bf98e3628f5dad8e44acdc8`。包内 `SHA256SUMS` 全部通过，包含 M06 ADR、报告和 F01–F12 样例，CLI XYZ 冒烟通过。

## 6. 当前限制

- 规划器不读写文件、不转换 IR、不调用引擎，也不证明数值等价。
- GROMACS writer 尚未实现；OpenMM 与 AMBER writer 已实现。`molecular-sdk` 已执行 AMBER → OpenMM，但规划器本身仍不读写文件。
- 批准损失仅改变计划状态，不会自动应用替代方案；实际转换必须另行实现并生成 ConversionReport。
- M07 已记录三类源引擎的小体系单点对照，并验证了一个 AMBER → OpenMM 规划结果的真实 OpenMM 读回；其余方向仍待实现。
