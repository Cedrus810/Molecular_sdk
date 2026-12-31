# Molecular SDK 文档索引

[English](README.md) | 简体中文

本索引整理了 Molecular SDK 的用户指南、格式能力矩阵、架构决策记录（ADR）以及验证报告。

## 用户指南与参考

- [项目概览与快速上手](../README_zh.md)
- [格式能力与声明子集](formats/capabilities.md) — 各格式的精确读写支持、流式保证与已知限制。
- [C/C++ 与 DLPack 原生绑定指南](bindings.md) — C ABI、仅头文件 C++17 封装与零拷贝 DLPack 集成。
- [总体架构与设计文档](../molecular_sdk.md) — 系统架构、领域模型原则与设计不变量。
- [变更日志](../CHANGELOG.md) — 版本与功能变更记录。

## 架构决策记录（ADR）

| ADR | 主题 |
|---|---|
| [001](decisions/001-hdf5.md) | 纯 Rust HDF5 / H5MD 子集 |
| [002](decisions/002-gromacs-subset.md) | GROMACS 拓扑与 MDP 子集 |
| [003](decisions/003-openmm-system-subset.md) | OpenMM System XML 子集 |
| [004](decisions/004-amber-subset.md) | AMBER `prmtop`/`inpcrd` 子集 |
| [005](decisions/005-conversion-planner.md) | 严格跨引擎转换规划器 |
| [006](decisions/006-independent-validation.md) | 独立真实引擎验证框架 |
| [007](decisions/007-selection-dsl.md) | 强类型原子选择 DSL |
| [008](decisions/008-system-slicing.md) | 语义体系切片与边界策略 |
| [009](decisions/009-pairwise-nonbonded.md) | 非键相互作用的逐类型对表示 |
| [010](decisions/010-merge-and-geometry.md) | 体系合并与 PBC/轨迹几何 |
| [011](decisions/011-native-interface.md) | C ABI、C++17 封装与 DLPack |
| [012](decisions/012-mmcif-coordinate-subset.md) | mmCIF 坐标结构子集 |
| [013](decisions/013-amber-netcdf.md) | AMBER NetCDF 轨迹读取 |
| [014](decisions/014-charmm.md) | CHARMM PSF/CRD/prm/str 支持 |
| [015](decisions/015-force-field-assignment.md) | 力场模板与补丁分配 |
| [016](decisions/016-mol2-and-sdf.md) | MOL2 与 SDF 小分子格式 |
| [017](decisions/017-environment-matching.md) | SMARTS 化学环境匹配 |
| [018](decisions/018-rb-and-position-restraints.md) | Ryckaert-Bellemans 二面角与位置约束 |
| [019](decisions/019-h5md-fields.md) | H5MD 扩展字段 |
| [020](decisions/020-local-frame-sites.md) | 局部坐标系虚拟位点 |

## 验证报告

单元测试、属性测试、模糊测试、互操作性与真实引擎单点核对报告（位于 `docs/reports/v0.1/`）：

- **核心与几何**：[first-batch.md](reports/v0.1/first-batch.md)、[pbc.md](reports/v0.1/pbc.md)、[selection.md](reports/v0.1/selection.md)、[slice.md](reports/v0.1/slice.md)、[editing.md](reports/v0.1/editing.md)
- **模拟模型与物理项**：[p2-model.md](reports/v0.1/p2-model.md)、[constraints.md](reports/v0.1/constraints.md)、[pme.md](reports/v0.1/pme.md)、[improper-reordering.md](reports/v0.1/improper-reordering.md)
- **引擎与格式适配器**：[amber.md](reports/v0.1/amber.md)、[gromacs.md](reports/v0.1/gromacs.md)、[openmm.md](reports/v0.1/openmm.md)、[charmm.md](reports/v0.1/charmm.md)、[h5md.md](reports/v0.1/h5md.md)、[mmcif.md](reports/v0.1/mmcif.md)、[netcdf.md](reports/v0.1/netcdf.md)、[mol2-sdf.md](reports/v0.1/mol2-sdf.md)
- **力场与跨引擎转换**：[forcefield.md](reports/v0.1/forcefield.md)、[smirnoff.md](reports/v0.1/smirnoff.md)、[conversion-planner.md](reports/v0.1/conversion-planner.md)、[conversion-execution.md](reports/v0.1/conversion-execution.md)、[independent-validation.md](reports/v0.1/independent-validation.md)
- **原生接口、模糊测试与资源**：[native.md](reports/v0.1/native.md)、[fuzzing.md](reports/v0.1/fuzzing.md)、[t10.md](reports/v0.1/t10.md)

## 开发记录与计划

内部工程进度记录与规划文档：

- [当前开发进度](reports/current-progress.md)
- [规划文档目录](plans/)
