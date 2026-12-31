# P2 收尾计划：写出器与引擎互转

日期：2026-12-24　状态：进行中；步骤 0–3 已完成（2026-12-25），步骤 4 尚未完成

> 步骤 4 的剩余工作已移到 [`next-construction.md`](next-construction.md)，本文只作记录。

## 目标

`mol convert` 能在 GROMACS、OpenMM、AMBER 之间互转完整体系。目标引擎读入结果后，单点能量和力与源引擎一致；存不下的内容必须先得到许可，并写进报告。

完成标准：六个方向都有真实引擎对照。做不到的方向写明原因，不算完成。

## 步骤 0：修正运行设置的含义（先做）

状态：已完成。验收结果见 `docs/reports/current-progress.md` 的 2026-12-25 小节。

现在有两处会让转换悄悄出错。

| 问题 | 现状 | 改法 |
|---|---|---|
| 切换函数混为一谈 | GROMACS `force-switch` 和 OpenMM 的势能切换都读成 `SwitchFunction::Switch`，公式不同 | 拆成 `ForceSwitch` 和 `PotentialSwitch`；GROMACS 同时支持 `potential-switch`。两者互转报 `RunSettings` 损失 |
| MDP 默认值读错 | 省略 `vdw-modifier` 时当成无修正；`coulomb-modifier` 完全没读。GROMACS 两者默认都是 `Potential-shift` | 按 GROMACS 默认值解释；IR 分开记录 LJ 和库仑的平移 |

顺带处理：
- 读 `epsilon-r`、`epsilon-rf`（GROMACS 中 0 表示无穷大）。
- 规划器的 AMBER 检查要求例外对等于全部二面角端点对，与修过的写出器不一致。改为“例外对是 proper 二面角端点对的子集”。

验收：
- 用同一个体系分别跑带平移、不带平移的 GROMACS，SDK 能分清。已有数据：8 原子链的库仑项，默认 −5.144，`None` 为 −2.365 kJ/mol。
- 五个现有引擎用例照样通过。

## 步骤 1：OpenMM System XML 写出器

状态：已完成。验收结果见 `docs/reports/current-progress.md` 的 2026-12-25 小节。

位置：`crates/mol-io/src/openmm/`，把现在的 `openmm.rs` 拆成 `reader.rs` 和 `writer.rs`。
接口：`OpenMMSystemWriter::write_path(path, &OpenMMSystem) -> MolResult<()>`。

| 内容 | 怎么写 |
|---|---|
| 盒子 | `PeriodicBoxVectors` 必写；无盒体系写 2 nm 立方，OpenMM 不使用它 |
| 约束 | `Constraints` 必写，可以为空 |
| 键、角 | IR 与 OpenMM 都用 ½k，数值直接写 |
| 二面角 | 每个周期项一行，improper 按原子顺序写 |
| 粒子 | σ/ε 取类型表对角线；ε=0 时 σ 写 1 |
| 排除 | `Exception`，`q=0 sig=1 eps=0` |
| 例外 | `Exception`，写显式电荷积和 σ/ε |
| 方法 | 无截断→0，非周期反应场→1，周期反应场→2，PME→4 |
| 浮点 | 用能无损读回的最短十进制 |

直接报错：类型对偏离 Lorentz–Berthelot（NBFIX、`nonbond_params`）、普通截断静电、`ForceSwitch`、势能平移、虚拟位点。
属性要写全，缺一个 OpenMM 就拒读；对照样例 F19。

验收：
1. 丙氨酸二肽 prmtop → XML：OpenMM 8.5.2 能加载，能量与它直接读 prmtop 的结果一致（−55.794249 kJ/mol），力也一致。
2. 带水二肽 F19 读入再写出：与 −15427.530149 kJ/mol 一致。
3. 上面每个“直接报错”的情形各有一个测试。

## 步骤 2：执行转换，先通 AMBER → OpenMM

状态：已完成。验收结果见 `docs/reports/current-progress.md` 的 2026-12-25 小节。

`mol-convert` 只管规划，不碰文件。执行放在 `crates/molecular-sdk/src/convert.rs`：

```text
load_system(路径, 选项)              → 统一的体系（结构、拓扑、势能、盒、坐标）
ConversionPlanner::plan(请求)        → 计划
write_system(体系, 计划, 输出路径)   → 仅当 execution_ready 时写
```

规则：计划被阻断就不写任何文件；多文件输出先写临时文件，全部成功才提交，沿用 `PendingFile`。

命令行：

```bash
mol convert ala.prmtop --coordinates ala.inpcrd -o ala.xml \
  --output-coordinates ala.gro \
  --allow-loss structural-metadata,bond-orders,dihedral-kind --report r.json
```

非周期 AMBER 写出 GRO 时没有真实盒，CLI 会使用 2 nm 非周期占位盒并在报告中明确警告。

- 按扩展名识别：`.prmtop`/`.parm7`、`.xml`、`.top`。现有轨迹转换的行为不变。
- GROMACS 输入另需 `--mdp`、可选 `--include-dir`。
- 损失未获许可时退出码为 4，stderr 列出需要加的 `--allow-loss` 值。
- 写出器做好一个，就把 `writer_implemented` 打开一个。

验收：上面的命令端到端跑通；没有许可时目标文件不存在；报告列出全部损失。

## 步骤 3：GROMACS top/gro/mdp 写出器

状态：已完成。1–4 例外对重复计数与 F23 SETTLE 校验问题已修复；验收结果见 `docs/reports/current-progress.md` 和 `docs/reports/v0.1/gromacs.md`。

位置：`crates/mol-io/src/gromacs/writer.rs`。
接口：`GromacsSystemWriter::write_paths(top, gro, mdp, &体系)`。

| 内容 | 怎么写 |
|---|---|
| `[defaults]` | 函数 1，组合规则取自 IR，`gen-pairs no` |
| `[atomtypes]` | 每个 LJ 类型一条，名称自动生成 |
| `[nonbond_params]` | 只写偏离组合规则的类型对，所以 NBFIX 不丢 |
| 分子 | 按连通分量拆开，内容相同的合并成一种 `moleculetype` 加数量；分子内原子必须连续 |
| 键、角、二面角 | 函数 1 / 1 / 9 / 4，参数全部显式写出 |
| 排除 | `nrexcl 0` 加显式 `[exclusions]`，与 IR 完全一致，不靠 GROMACS 推断 |
| 1–4 | `[pairs]` 函数 2，显式写电荷缩放、电荷和 V/W，允许每对不同 |
| 约束 | `[constraints]` 函数 2；水先不还原成 SETTLE |
| mdp | 只写 IR 里已知的设置；`coulomb-modifier`、`vdw-modifier` 必须显式写，避免落到默认值 |

读取器要同步支持 `nrexcl 0` 和 `[pairs]` 函数 2，否则读不回自己写的文件。
GRO 只有 3 位小数，坐标会舍入，要在报告里注明。对照时源端和目标端用同一份舍入后的坐标。

验收：
1. 带水二肽 AMBER → GROMACS：`grompp` 无错误，能量与 sander 一致（先统一库仑常数）。
2. 带水蛋白 F23 读入再写出：能量与 26072.537 kJ/mol 在容差内一致。

## 步骤 4：六个方向的对照

状态：进行中。六个方向的四构型真实引擎对照和三类参数负对照已进入 `validate-engines --require-all` 并全部通过；LJ 切换函数的对照已于 2026-12-25 加入并通过（GROMACS 两种、OpenMM 一种）。PME 和约束步骤已于 2026-12-26 全部通过，见 [`../reports/v0.1/pme.md`](../reports/v0.1/pme.md) 和 [`../reports/v0.1/constraints.md`](../reports/v0.1/constraints.md)。

在 `validate-engines` 增加转换用例。源引擎算源文件，目标引擎算转换后的文件，两边直接比较，SDK 的参考能量只用来定位差异。

| 方向 | 体系 | 主要限制 |
|---|---|---|
| AMBER → OpenMM | 丙氨酸二肽、带水二肽 | 无 |
| AMBER → GROMACS | 同上 | 库仑常数差 3.5e-5 |
| GROMACS → OpenMM | 8 原子链去掉 `nonbond_params` | 普通截断存不了，用无截断或反应场；反应场下 GROMACS 对排除对也计修正，能量会差一个可算的常数项，力也不同，要单独核对 |
| GROMACS → AMBER | 同上 | prmtop 不存运行设置；1–4 参数必须等于类型表乘缩放 |
| OpenMM → GROMACS | 带水二肽 F19 | 没有原子名和残基，用占位名并报损失 |
| OpenMM → AMBER | 丙氨酸二肽 XML | 同上，另需原子类型名 |

每个体系至少四组构型：平衡附近、键拉伸、二面角扭转、非键靠近。
负对照：故意改 1–4 缩放、二面角相位、力常数的 2 倍，对照必须失败。
PME：SDK 不能计算，只做两个引擎之间的比较，容差按 PME 设置单独定，开跑前写明。

容差沿用现有规则：能量 `1e-3 + 1e-5·|E|`；力 `1e-3 + 1e-4·|F|`，GROMACS 的绝对项为 `1e-2`。

## 不在这次范围

CMAP、虚拟位点（TIP4P）、位置约束、自由能 B 态、LEaP improper 重排。遇到就报错，不丢弃。

## 做事方式

- 每步做完：全部测试、Clippy、`validate-engines --require-all` 通过，再更新 `current-progress.md`。
- 写出器的测试必须由真实引擎读回，不能只靠自己写、自己读。
