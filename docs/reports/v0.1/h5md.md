# H5MD 验收报告

日期：2026-12-30  
设计：[`../../decisions/019-h5md-fields.md`](../../decisions/019-h5md-fields.md)

## 1. 改之前

GROMACS 2026.3 和 MDAnalysis 2.10.0 写的 H5MD 都读不了：版本是 1.1，读取器只认 1.0。SDK 写的文件这两个程序也都读不了：单位是定长字符串，粒子组名不是 `system`，坐标是双精度。原来的互读只用了按同一理解写的 C 程序，没有查出来。

## 2. 读

| 文件 | 参考 | 结果 |
|---|---|---|
| F66，GROMACS，264 原子 5 帧，力每两帧一次 | 同一次可复现模拟写的 TRR（F67） | 坐标、速度、力、盒子逐位相同 |
| F66 的原子名、残基名、残基号 | 同一次模拟的 GRO（F68） | 264 个全部相同 |
| F69，MDAnalysis，`Angstrom fs-1`、`kcal mol-1 Angstrom-1`、`fs` | MDAnalysis 自己的单位换算（F70） | 在单精度舍入之内 |

随时间变化的 `id`、固定步长存法、对不上坐标的力帧用手写文件测试。

## 3. 写

| 读回程序 | 文件 | 结果 |
|---|---|---|
| GROMACS `gmx check` | 单精度 | 5 帧坐标、速度、盒子，3 帧力，全部识别 |
| MDAnalysis | 单、双精度，每帧都有力 | 时间、坐标、速度、力、盒子与原 TRR 的差都是 0 |
| h5py | 力稀疏的文件 | 数值和 `step` 与 GROMACS 原文件相同；`particles_group` 引用指向 `/particles/system` |
| libhdf5 C 程序 | XTC 切片 | 哈希与以前相同 |

## 4. 复现

`experiments/2026-12-30_h5md/`：`make.py` 生成 MDAnalysis 参考文件，`md.mdp`、`s.top`、`s.gro` 是 GROMACS 输入，`readback.py` 做读回对照。GROMACS 命令：`gmx mdrun -reprod -ntmpi 1 -ntomp 1 -nb cpu`。

## 5. 没有做

多个粒子组、`image`（给警告后忽略）、不随时间变化的速度和力、随时间变化的键。
