# 约束支持与独立引擎验收

日期：2026-12-26  
状态：**GROMACS/OpenMM 约束转换与 AMBER 近似写出已通过本地及真实引擎验收**

## 1. 已实现

### GROMACS

- `GromacsTopology::apply_mdp` 支持：
  - `constraints = h-bonds`：把含氢键转为显式约束，并移除对应谐和键项；
  - `constraints = all-bonds`：把所有拓扑键转为显式约束，并移除全部谐和键项；
  - `h-angles` / `all-angles`：明确拒绝；
  - 显式约束与键平衡长度冲突：明确拒绝。
- 写出器跳过已约束键的 `[bonds]` 项。
- 连续的 O/H/H 三角形约束还原为 `[settles]`。
- 坐标不满足约束长度时，`GromacsWriteSummary` 报告最大偏差，不拒绝写出。

### OpenMM

- 写出器允许拓扑键存在但没有谐和项，只要该键已写入 `<Constraints>`。
- 已约束键仍保留谐和项时明确拒绝，避免重复计数。

### AMBER

- 约束近似为键和平衡长度：
  - 已有谐和项时保留力常数并更新平衡长度；
  - 没有力常数时写零占位值，并在摘要中明确报告；
  - 非键 H-H 约束无法表示时报告丢失。
- `AmberWriteSummary` 提示需要在 mdin 中设置 `ntc`/`ntf`。
- 转换规划器继续把 AMBER `Constraints` 作为需批准的损失报告。

## 2. 自动验证

```text
cargo fmt --all -- --check                         passed
cargo test --offline --workspace                   passed: 256 tests
cargo clippy --offline --workspace --all-targets -- -D warnings  passed
cargo xtask verify-fixtures                        F01–F31 passed
cargo xtask validate-native                        39 exports; C/C++ sanitizers passed
cargo xtask validate-engines --require-all         47/47 cases passed
```

新增测试覆盖 `h-bonds`/`all-bonds` 物化、冲突距离、角度约束拒绝、SETTLE 写出、坐标偏差警告、OpenMM 受约束键写出和 AMBER 约束近似/损失提示。

## 3. 真实引擎结果

| 用例 | 能量绝对误差 (kJ/mol) | 最大力绝对误差 (kJ/(mol nm)) | 结果 |
|---|---:|---:|---|
| `gromacs_h_bonds` | 0.015923 | 0.007419 | 通过 |
| `gromacs_to_openmm_constrained` | 0.124527 | 0.156955 | 通过 |
| `negative_h_bonds_terms` | 1196.243624 | 7687.383758 | 通过（错误保留键能项被拒绝） |

F30 使用 cutoff + `h-bonds` 验证 SDK 与 GROMACS；F31 使用 PME + `h-bonds` 验证 GROMACS → OpenMM。力比较口径为约束求解之前的力。

## 4. 当前限制

- SDK 不执行约束求解；只保持约束定义并比较求解前的能量/力。
- AMBER prmtop 不保存 `ntc`/`ntf`，约束写出是近似，必须由外部运行控制文件启用。
- 零力常数约束使用占位值，不能恢复原始力常数。
- 角度约束和虚拟位点力回传仍未实现。
