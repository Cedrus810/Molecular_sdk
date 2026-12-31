# 下游需求与 TODO：支撑 SSTMap-NG 接入

日期：2026-12-25  
下游项目：`<workspace>/SSTMap`（`sstmap-ng`）  
目标：让 `Molecular_sdk` 能够替代 `MDTraj + ParmEd`，为 `sstmap-ng`（Python 主体及后续原生/GPU 后端）提供跨 AMBER / GROMACS / OpenMM 的统一拓扑、力场参数、流式轨迹与 PBC/几何预处理底座。

## 1. 已就绪、可直接复用的能力

- **三引擎拓扑与力场读取（Rust 层）**：`mol-io` + `mol-model` 已支持 AMBER `prmtop/inpcrd`、GROMACS `.top/.itp/.mdp`、OpenMM `System XML`，统一输出逐原子电荷、LJ 类型与类型对表、键、排除表、1–4 例外，并经 47 个真实引擎用例核对。
- **流式轨迹与零拷贝张量**：XTC、TRR、DCD、H5MD、PDB、GRO、XYZ 已支持流式读取；`mol-capi` 已提供 `mol_frame_dlpack`（只读零拷贝 `float64 [N, 3]`，nm）给 NumPy/PyTorch。
- **几何与选择原语**：`mol-core` 已实现精确三斜盒最小镜像；`mol-capi` 已导出 `mol_frame_make_whole`、`mol_superpose`、`mol_structure_select`（含 `water`、`protein`、`ion`）。

## 2. TODO 清单

### P0：最小接入阻塞项（解锁 `sstmap-ng` 通过 C/Python 读取三引擎拓扑与力场）

- [x] **C ABI 只读 System / Topology / Hamiltonian 接口（2026-12-28）**（`crates/mol-capi`、`bindings/c/molecular_sdk.h`、`bindings/cpp/molecular_sdk.hpp`）
  - 新增统一加载入口：支持加载 AMBER `prmtop`（可选 `inpcrd`）、GROMACS `.top/.itp`（可选 `.mdp`、include 根目录）、OpenMM `System XML`，返回只读 `mol_system` 句柄及释放函数。
  - 从 `mol_system` 获取 `mol_structure` 视图（复用现有 `mol_structure_atom` / `mol_structure_select` 获取原子名、元素、残基名/号、链、水分子与溶质划分）。
  - 导出非键参数：
    - 逐原子电荷 `q`（单位 `e`，`[N]` `float64`）。
    - 非键组合规则（Lorentz–Berthelot / Geometric / C6–C12）与类型对 LJ 参数表（`sigma` nm、`epsilon` kJ/mol，含逐原子类型索引与类型对查询，覆盖 NBFIX）。
    - 运行设置元数据（边界条件、静电方法、cutoff、switching、PME 参数；缺失时显式标记而非猜测）。
  - 导出拓扑连通性与例外：
    - 化学键列表（`[n_bonds, 2]` `uint32`，供下游识别溶质氢键 donor–H 及整分子重构）。
    - 排除对列表（`[n_excl, 2]` `uint32`）与 1–4 例外表（`atom_i, atom_j, charge_prod, sigma_nm, epsilon_kj_mol`）。
  - 验收：在 `cargo xtask validate-native` 增加 C/C++（及可选 Python `ctypes`）用例，读入真实 AMBER / GROMACS / OpenMM 样例，核对原子数、总电荷、键数、排除数、1–4 例外数与 LJ 参数。

- [x] **C ABI 批量 PBC 最小镜像接口（2026-12-28）**（`crates/mol-capi`）
  - 导出 `mol_minimum_image`（输入位移数组 `[M, 3]`、盒矩阵 `[9]` 与周期标志 `[3]`，输出最短镜像位移 `[M, 3]`，单位 nm），直接复用 `mol-core` 精确三斜盒最小镜像，避免 Python 侧维护慢速实现。
  - 验收：加入正交盒与偏斜三斜盒的 `validate-native` 回归用例。

### P1：现代蛋白与四点水支持（与 [`next-construction.md`](next-construction.md) 第 1–6 步对齐）

- [x] **虚拟位点 / 四点水（TIP4P-Ew、OPC）（2026-12-28）**：`mol_system_virtual_site` 导出位点索引、父原子索引、几何类型与权重，支撑 SSTMap M4 的 4 点水模型。
- [x] **GROMACS `ff14SB` / `ff19SB` 蛋白拓扑**：ff14SB improper 重排与 ff19SB CMAP 均已完成（`next-construction.md` 第 5、6 步）。
- [x] **PME 精度参数进 C ABI（2026-12-28）**：`mol_system_get_settings` 给出 `alpha`（`pme_beta_per_nm`）、网格尺寸、网格间距和插值阶数。

### P0/P1 接口与下游字段的对应

| SSTMap 需要 | 接口 | 注意 |
|---|---|---|
| 电荷 | `mol_system_charges` | e |
| LJ | `mol_system_lj_types` + `mol_system_lj_sigma/epsilon`（`[T, T]` 对称表） | 表里已含 NBFIX，直接用 `sigma[type_i, type_j]`，不要再套组合规则 |
| donor–H、整分子重构 | `mol_system_bonds` **加** `mol_system_constraints` | OpenMM 的刚性水和含氢键约束不在键表里，只看键会漏 |
| 排除 / 1–4 | `mol_system_exclusions` / `mol_system_exceptions` | 两张表不重叠；例外值已乘好缩放系数 |
| 截断、PME | `mol_system_get_settings` | prmtop 和不带 mdp 的 top 没有这些信息，返回 `MOL_UNKNOWN` / NaN |
| 原子名、水和溶质划分 | `mol_system_structure` → `mol_structure_select` | OpenMM System XML 不存名字，改用 `mol_structure_open` 打开对应的 PDB/GRO |

### P2：AMBER 常规工作流闭环

- [x] **AMBER NetCDF (`.nc` / `.ncrst`) 流式轨迹读取器（2026-12-28）**（`crates/mol-io`、`crates/mol-capi`）；证据见 [`netcdf.md`](../reports/v0.1/netcdf.md)
  - 完成纯 Rust NetCDF 后端选型并接入 `TrajectoryReader` 与 `mol_reader_open`（SSTMap M1–M3 主线输入为 `prmtop + .nc/.dcd`；未完成前 AMBER 用户需先转为 DCD/XTC/H5MD）。
  - 验收：与 AMBER / MDTraj 互读坐标（nm）、时间（ps）、正交及三斜盒（nm），覆盖多帧流式常量内存检查。
- [x] **（可选）帧跳过 / 步长读取辅助（2026-12-28）**：`mol_reader_skip`。NetCDF 直接跳过，XTC 不解码，DCD/TRR 等仍会读完再丢弃。

### 接入时会碰到的事

- `sstmap_ng/io/amber.py` 的 `topology_from_amber` 目前不能用：第 41 行 `atom.residue.idx`（MDTraj 是 `.index`），第 58 行 `atom.element.name`（ParmEd 的 `element` 是整数）。改接 SDK 时整段替换即可。
- NPT 之后 prmtop 里的盒子已过期。同时给 prmtop 和坐标文件时，`mol_system_open` 用坐标文件的盒并给警告；分析轨迹时每帧的盒仍应从轨迹里取。
- CHARMM 力场的 CHAMBER prmtop 可以直接读。ParmEd 写出的 CHAMBER 文件，电荷比原值大 2.9e-5，这是文件本身的内容。
- AMBER 刚性水的键表含 H–H。

## 3. 交付里程碑对应

1. **完成 P0**：`sstmap-ng` 可立即接入 `Molecular_sdk`，在 TIP3P + DCD/XTC/TRR/H5MD 体系上替换 `MDTraj + ParmEd`，同时获得 AMBER / GROMACS / OpenMM 三引擎输入能力。
2. **完成 P0 + P1 + P2**：完整支撑真实蛋白体系（ff14SB/ff19SB）、四点水（OPC/TIP4P-Ew）、AMBER NetCDF 轨迹与后续 PME-GIST 扩展。
