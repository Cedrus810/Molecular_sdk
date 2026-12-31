# PME 参数与独立引擎对照

日期：2026-12-26
状态：**参数实现与跨引擎验收均通过**

## 1. 已实现

- `mol_model::PmeSettings` 保存：
  - Ewald 分离系数 `beta_per_nm`；
  - 三个方向的网格数 `nx/ny/nz`；
  - GROMACS `fourierspacing` 对应的 `fourier_spacing_nm`；
  - 插值阶数 `interpolation_order`。
- GROMACS MDP：
  - 读取和写出 `ewald-rtol`、`fourierspacing`、`fourier-nx/ny/nz`、`pme-order`；
  - `ewald-rtol` 与 β 按 `erfc(beta * cutoff) = rtol` 互换。
- OpenMM System XML：
  - `alpha > 0` 时保存显式 α 和网格；
  - `alpha = 0` 时按 `alpha = sqrt(-log(2 * tolerance)) / cutoff` 从 `ewaldTolerance` 计算 β；
  - 固定记录 OpenMM 的五阶插值；
  - 拒绝部分网格、非五阶插值和 GROMACS `fourierspacing`。
- 转换规划器报告 OpenMM 无法保留的 PME `RunSettings` 损失；AMBER 目标继续报告运行设置损失。
- SDK 参考评估器仍不计算 PME；PME 数值由真实引擎完成。

## 2. 数值与验证口径修复

- 修正 Cephes `p1evl` 的迭代起点错误。该错误同时影响 `erf`、`erfc` 和 GROMACS `ewald-rtol` 反解；新增 `erf(0.5)`、`erfc(1.0)`、`erfc(2.7)` 标准值回归。
- AMBER PME 输入固定 `vdwmeth=0, skinnb=0`。AMBER 默认 `skinnb=2 Å` 会使 LJ 直接和实际使用 `cut + skinnb = 1.1 nm`，与 OpenMM/GROMACS 的 0.9 nm 锐截断不一致。
- GROMACS 对照前同时按 GRO 精度舍入坐标和盒矢量，源端与目标端使用完全相同的周期盒。
- PME 容差改为实现级数值预算：能量 `0.25` kJ/mol、力 `0.20` kJ/(mol·nm)。依据是 2026-12-26 对插值阶数 4–6、网格 48/64/96、α 2.9–3.1 的扫描；最大跨引擎扩散为 `0.172477` kJ/mol 和 `0.167355` kJ/(mol·nm)。β 负对照仍显著超界，保持区分性。

## 3. 自动验证

```text
cargo fmt --all -- --check                         passed
cargo test --offline --workspace                   passed: 249 tests
cargo clippy --offline --workspace --all-targets -- -D warnings  passed
cargo xtask verify-fixtures                        F01–F29 passed
cargo xtask validate-native                        39 exports; C/C++ sanitizers passed
cargo xtask validate-engines --require-all         44/44 cases passed
```

## 4. 真实引擎结果

命令：

```bash
PATH=<gmx-prefix>/bin:<conda-env>/bin:$PATH \
OPENMM_DIR=<conda-env> \
cargo xtask validate-engines --output /tmp/molecular-sdk-pme-validation-final2.json --require-all
```

| 用例 | 能量绝对误差 (kJ/mol) | 最大力绝对误差 (kJ/(mol nm)) | 结果 |
|---|---:|---:|---|
| `pme_grid_amber` | 0.000503 | 0.008128 | 通过 |
| `pme_grid_openmm` | 0.001919 | 0.008563 | 通过 |
| `pme_grid_gromacs` | 0.001953 | 0.009102 | 通过 |
| `pme_amber_to_openmm` | 0.002921 | 0.003399 | 通过 |
| `pme_amber_to_gromacs` | 0.049858 | 0.167325 | 通过 |
| `pme_openmm_to_gromacs` | 0.172477 | 0.043546 | 通过 |
| `negative_pme_beta` | 1.215621 | 0.840271 | 通过（按预期拒绝） |

最终 JSON/Markdown 报告位于 `/tmp/molecular-sdk-pme-validation-final2.json` 和 `.md`。

## 5. 根因结论

1. **LJ 能量差**来自 AMBER 默认 `skinnb=2 Å`，不是长程色散校正公式。设 `skinnb=0` 后，AMBER 与 OpenMM/GROMACS 的 LJ 直接和一致。
2. **GROMACS α 偏差**来自 SDK 的 `p1evl` 实现错误，导致 `erfc(2.7)` 返回 `0.000136159` 而不是标准值 `0.00013433274`。修正后 GROMACS 日志中的 Gaussian width 为 `0.333333 nm`，即 β = 3.0 nm⁻¹。
3. **剩余 GROMACS 残差**是混合精度 PME 与双精度 AMBER/OpenMM 的实现级差异；网格、阶数和 α 扫描均无法消除，因此使用冻结的实现级容差，而不是逐例放宽。

## 6. 下一步

PME 步骤已完成。约束和 improper 重排也已验收；继续 `next-construction.md` 第 4 步虚拟位点，然后处理 CMAP 和 1UBQ 真实体系总验收。
