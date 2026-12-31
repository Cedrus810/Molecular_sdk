# CHARMM 验收报告

日期：2026-12-28  
设计：[`../../decisions/014-charmm.md`](../../decisions/014-charmm.md)

## 1. 分项能量

单位 kcal/mol，非周期、无截断。参考程序各自读原始文件。

**CHARMM36m 蛋白**（`step1_pdbreader.psf`，8647 原子）和它的 CHAMBER 版本：

| 分项 | SDK 读 PSF | OpenMM 读 PSF | SDK 读 CHAMBER | sander |
|---|---:|---:|---:|---:|
| 键 | 594.0124 | 594.0124 | 594.0124 | 594.0124 |
| 角 | 994.6841 | 994.6841 | 994.6841 | 994.6841 |
| Urey–Bradley | 108.1167 | 108.1167 | 108.1167 | 108.1167 |
| 二面角 | 4792.2122 | 4792.2122 | 4792.2122 | 4792.2122 |
| 谐和 improper | 12.1549 | 12.1549 | 12.1549 | 12.1549 |
| CMAP | 85.8021 | 85.8021 | 85.8021 | 85.8021 |
| 1–4 LJ | 2786.6442 | 2786.6442 | 2786.6442 | 2786.6442 |
| LJ | 6217.1230 | — | 6217.1222 | 6217.1222 |

**加水和离子**：同一蛋白加 60 个 TIP3P 水、4 个 Na⁺、4 个 Cl⁻，离子放在羧基旁边。LJ 总能 731988.4819，与 OpenMM 相同；这里原子靠得很近，漏掉一条 NBFIX 就会差很多。

**周期体系**：盐桥小体系，PME，截断 1.0 nm，带 NBFIX。SDK 写出的 XML 与 OpenMM 自己由 PSF 建的体系都是 −2021.716274 kJ/mol，力最大差 4.1e-12 kJ/(mol·nm)。

**给定盒子（2026-12-30）**：`mol convert --box-nm` 写出的 PME 体系，与 OpenMM 由同一 PSF 建的体系比（`experiments/2026-12-30_charmm-cell/pme.py`）：

| 盒子 | OpenMM (kJ/mol) | SDK (kJ/mol) | 力最大差 (kJ/(mol·nm)) |
|---|---:|---:|---:|
| 4 × 4 × 4 nm | −2021.716274 | −2021.716274 | 4.1e-12 |
| 4, 4.5, 5 nm；80°, 95°, 70° | −2018.164678 | −2018.164678 | 4.1e-12 |

`validate-engines` 新增周期反应场用例 `charmm_psf_with_cell_to_openmm_reaction_field`，能量差 5.0e-9 kJ/mol。

## 2. 引擎对照

`validate-engines` 新增 41 个用例，体系为 F52–F54：泛素（1UBQ）里 ARG74 与 ASP39 的盐桥，两侧各取 5 个残基，155 原子。沿用原有容差。每行取四种构型中的最大值。

| 用例 | 能量差 (kJ/mol) | 力最大差 (kJ/(mol·nm)) |
|---|---:|---:|
| PSF → OpenMM | 5.6e-9 | 4.2e-9 |
| PSF → AMBER | 1.1e-5 | 6.7e-5 |
| PSF → GROMACS | 0.012 | 0.1 |
| AMBER → OpenMM | 2.8e-7 | 2.2e-6 |
| AMBER → GROMACS | 9.2e-3 | 0.1 |
| GROMACS → AMBER | 0.012 | 0.1 |
| GROMACS → OpenMM | 0.012 | 0.1 |
| OpenMM → AMBER | 1.1e-5 | 6.7e-5 |
| OpenMM → GROMACS | 0.012 | 0.1 |
| PSF → GROMACS，力切换 1.0–1.2 nm | 1.1e-3 | 7.2e-3 |

GROMACS 的差来自混合精度。

| 负对照（PSF → OpenMM） | 能量差 | 力最大差 |
|---|---:|---:|
| 去掉 Urey–Bradley | 15.2 | 511 |
| improper 相位加 10° | 188 | 2512 |
| 去掉 NBFIX | 9.7 | 391 |
| 1–4 LJ 换成普通 LJ | 256 | 1182 |

## 3. 真实引擎查出的错误

这些错误的读写两端对称，或者不报错，往返测试查不出来：

| 位置 | 错误 | 结果 |
|---|---|---|
| OpenMM 读写 | `acoef` 写成 `4εσ¹²`，没有开方 | 带 NBFIX 的体系 LJ 完全错误 |
| OpenMM 读写 | improper 的 `k` 没有除以 2 | 能量翻倍 |
| OpenMM 读写 | PME 时 `CustomNonbondedForce` 的方法写成 4 | 该类没有编号 4 |
| 参数文件 | 遇到 `END` 停止读整个文件 | 漏掉 `.str` 后面的参数块 |
| 参数文件 | NBFIX 按文件顺序存、按字母顺序查 | `SOD OC` 等条目不生效 |
| 参数文件 | 不认 `IMPROPERS` | cgenff 的 improper 被当成二面角读 |

## 4. 复现

生成脚本和输入在 `experiments/2026-12-28_charmm-validation/`：`ubq_salt_bridge.py` 生成小样例（1UBQ 坐标加氢、极小化后截取，按 `top_all36_prot.rtf` 拼 PSF），`cut.py` 是换掉的旧做法，`mkpsf.py` 加水和离子，`ref.py` 计算 OpenMM 分项，`mkch.py` 用 ParmEd 写 CHAMBER，`pme.py` 做周期对照。

真实 CHARMM-GUI 体系的测试默认跳过：

```bash
MOL_CHARMM_GUI_DIR=<目录> cargo test --offline --release -p mol-io --test charmm -- --ignored
```
