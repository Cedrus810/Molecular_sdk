# 跨格式转换执行验证报告

日期：2026-12-25  
范围：`molecular-sdk` 库级转换执行和 `mol convert` 的 GROMACS、OpenMM、AMBER 六方向路径。  
状态：六个方向均已实现，并通过四构型真实引擎对照和三类参数负对照。

## 1. 交付内容

- `molecular_sdk::load_system`：按扩展名加载 AMBER、OpenMM 或 GROMACS 体系，返回统一的 Structure、Topology、Hamiltonian、Cell、Frame 和警告。
- `molecular_sdk::prepare_conversion`：调用严格规划器；AMBER 源会明确选择目标运行设置，所有未批准损失保持为阻断。
- `molecular_sdk::write_prepared_system`：仅在 `execution_ready` 时写出 OpenMM System XML、GROMACS top/gro/mdp 或 AMBER prmtop/inpcrd。
- AMBER 目标会派生确定的原子名、残基/链和 1–4 缩放；无法表示的 LJ σ 覆盖、约束、虚拟位点和运行设置继续拒绝或要求显式损失许可。
- `mol convert` 系统格式路由：支持 `.prmtop`/`.parm7`、`.xml`、`.top`/`.itp`，以及 `--coordinates`、`--output-coordinates`、`--output-mdp`、`--mdp`、`--include-dir`、`--allow-loss`、`--openmm-method`、`--gromacs-method`、`--cutoff-nm`、`--rf-dielectric`。
- 转换报告包含完整 `ConversionPlan`、损失审批、警告和单独坐标输出路径。

## 2. 严格规则

- 计划被阻断时不创建目标文件或报告；CLI 退出码为 4，并列出所需 `--allow-loss`。
- 多文件输出先写临时文件，全部写成功后再提交；后续提交失败会回滚已提交的输出。
- `ConversionRequest.coordinates_preserved_separately = true` 时，不再把单独写出的坐标视为损失。
- 非周期 AMBER 默认使用 OpenMM NoCutoff；周期 AMBER 必须显式选择 ReactionField 或 PME 并提供 cutoff。
- 非周期 AMBER 写 GRO 时使用 2 nm 非周期占位盒，并在报告中明确警告。
- GROMACS 的 1–4 例外对同时写入 `[pairs]` 和 `[exclusions]`，避免 `nrexcl 0` 下重复计算。

## 3. 命令行示例

```bash
mol convert ala.prmtop --coordinates ala.inpcrd -o ala.xml \
  --output-coordinates ala.gro \
  --allow-loss structural-metadata,bond-orders,dihedral-kind --report r.json

mol convert source.top --mdp source.mdp --coordinates source.gro \
  -o target.prmtop --output-coordinates target.inpcrd \
  --allow-loss structural-metadata,bond-orders,topology-classification,run-settings,coordinate-metadata \
  --report r.json
```

丙氨酸二肽包含 improper 扭转，因此需要显式批准 `dihedral-kind` 元数据损失。

## 4. 测试与引擎对照

- `crates/molecular-sdk/tests/convert.rs`：7 个测试覆盖执行往返、阻断不写文件、单独坐标输出、周期 AMBER 方法选择，以及 GROMACS/OpenMM → AMBER。
- `crates/mol-cli/tests/cli.rs`：系统转换测试覆盖端到端命令、阻断不写文件、多输出失败回滚和非法损失类型。
- `cargo xtask validate-engines --require-all`：34 个真实引擎用例全部通过，覆盖六个方向的四构型和三类参数负对照。
- GROMACS ↔ OpenMM 使用 5 原子链和覆盖全体系的 1.4 nm plain-cutoff / NoCutoff 共同子集，避开两种引擎反应场排除对修正差异。
- GROMACS/OpenMM → AMBER 由 sander 读回；比较前统一 AMBER 与 SDK 的库仑常数。

## 5. 当前限制

- 六个方向已覆盖平衡、键拉伸、二面角扭转、非键靠近四种构型，以及 1–4 缩放、二面角相位、谐和前因子负对照。
- PME 只写出并交由目标引擎评估，SDK 参考评估器不计算 PME。
- CLI 的 `--coordinates` 对 OpenMM/GROMACS 当前按 GRO 读取；AMBER 使用 inpcrd。
- AMBER prmtop 不保存运行设置；转换报告会明确要求另行提供运行控制文件。
