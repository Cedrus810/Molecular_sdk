# Molecular SDK

[English](README.md) | 简体中文

**Molecular SDK** 是一个纯 Rust 实现、面向分子结构、轨迹、拓扑与力场的**语义保持型（semantics-preserving）**分子数据基础设施。同一套 Rust 核心同时驱动库接口（`molecular-sdk`）、独立命令行工具（`mol`）以及 C/C++ 与 DLPack 原生接口，构建与运行均不依赖 Python 或外部科学计算库。

## 核心特点

- **默认语义保持与显式损失报告**：AMBER、GROMACS、OpenMM 之间的跨引擎转换均经过严格规划器（`mol-convert`），自动追踪单位换算、势能项映射与信息损失；任何有损转换默认阻断，必须显式批准并输出机器可读报告。
- **真实引擎单点核对**：持续通过原生 `sander`、`gmx` 和 OpenMM 对 107 个单点用例进行能量与力数值验证（覆盖 6 个跨格式双向转换方向、PME、LJ 切换函数、虚拟位点、CMAP、约束及负对照）。
- **流式处理与零拷贝互操作**：轨迹读写采用恒定内存流式架构；提供 C ABI、仅头文件 C++17 封装及只读零拷贝 DLPack 张量导出，便于无缝接入 Python / PyTorch / GPU 工作流。
- **纯 Rust、单二进制交付**：无需配置 C/C++ 工具链或 Python 环境即可编译和运行 Rust SDK 与 `mol` CLI。

---

## 支持格式

| 类别 | 格式 | 读取 | 写入 | 说明 |
|---|---|:---:|:---:|---|
| **结构与轨迹** | XYZ, PDB, GRO | 支持 | 支持 | 流式读写；XYZ 需通过 `--xyz-unit` 显式指定单位 |
| | mmCIF | 支持 | 支持 | 坐标结构子集（非流式） |
| | XTC, TRR, DCD | 支持 | 支持 | 流式二进制轨迹（XTC 为有损压缩） |
| | H5MD | 支持 | 支持 | 纯 Rust HDF5 子集；与 GROMACS、MDAnalysis 互操作 |
| | AMBER NetCDF (`.nc`, `.ncrst`) | 支持 | — | 流式读取 |
| **模拟体系** | GROMACS (`.top`, `.itp`, `.mdp`) | 支持 | 支持 | 声明子集，含预处理器与运行参数 |
| | OpenMM System XML | 支持 | 支持 | 声明子集；支持独立坐标文件输出 |
| | AMBER (`prmtop`, `inpcrd`) | 支持 | 支持 | 声明子集（支持 CHAMBER 读取） |
| | CHARMM (`.psf`, `.crd`, `.prm`, `.str`) | 支持 | — | 只读，支持向其他引擎转换 |
| **小分子库** | SDF / MOL (V2000, V3000), MOL2 | 支持 | 支持 | 按分子流式读写，保留键级与化学信息 |
| **力场参数** | OpenMM ForceField XML, OpenFF SMIRNOFF (`.offxml`) | 支持 | — | 支持残基模板/补丁匹配与 SMARTS 规则参数化 |

各格式的精确声明子集、流式保证与已知限制详见 [格式能力矩阵](docs/formats/capabilities.md)。

---

## 核心能力

- **核心几何与周期边界（`mol-core`）**：强类型 ID 与单位、经校验的 `Structure` / `Frame` / `Cell`、分数坐标、周期折回以及正交/三斜盒精确最小镜像搜索。
- **模拟体系中间表示（`mol-model`）**：拓扑校验与显式哈密顿量 IR（谐振键/角、周期与 Ryckaert-Bellemans 二面角、CMAP 双三次样条、位置约束、LJ126、库仑、虚拟位点、距离约束），内置解析参考能量与力求值。
- **严格转换规划（`mol-convert`）**：面向 GROMACS、OpenMM、AMBER 的确定性转换规划，提供单位换算、稳定阻断码与显式损失审批策略。
- **力场分配与参数化（`mol-forcefield`）**：基于 OpenMM XML 的残基模板/补丁匹配及基于 OpenFF `.offxml` 的 SMARTS 规则匹配，逐项报告参数来源。
- **选择、编辑与轨迹几何（`mol-ops`）**：强类型选择表达式（`protein`、`water`、`backbone`、通配符、范围与布尔逻辑）、带边界策略的语义切片、无冲突体系合并、分子完整性修复（whole）、轨迹解缠（unwrap）、居中与 Kabsch 叠合 / RMSD 计算。
- **原生接口（`mol-capi`, `bindings/`）**：C ABI、仅头文件 C++17 封装与只读零拷贝 DLPack 导出（`float64 [N, 3]`，单位 nm）。详见 [原生绑定指南](docs/bindings.md)。

---

## 快速上手

### 编译与测试

需要 Rust **1.89** 或更高版本：

```bash
cargo build --workspace
cargo test --workspace
```

### 命令行工具（`mol`）

```bash
# 检查与校验轨迹或结构文件
mol inspect trajectory.xtc --json
mol validate trajectory.xtc --structure system.gro --json

# 跨引擎体系转换（显式批准允许的损失并输出报告）
mol convert system.prmtop --coordinates system.inpcrd \
  -o system.xml --output-coordinates system.gro \
  --allow-loss structural-metadata,bond-orders,dihedral-kind \
  --report convert-report.json

# 按帧范围与原子选择对轨迹或模拟体系切片
mol slice run.xtc --structure system.gro --frames 0:100:10 \
  --select "protein and not name H*" -o protein.xtc

# 合并两个模拟体系
mol merge solute.prmtop water.prmtop \
  --coordinates solute.inpcrd --coordinates water.inpcrd \
  -o combined.prmtop --output-coordinates combined.inpcrd

# 修复周期性断键、居中、叠合并计算 RMSD
mol transform run.xtc --structure system.prmtop --whole --center protein --wrap -o clean.xtc
mol rmsd run.xtc --structure system.prmtop --whole --fit backbone --select "resname LIG"

# 使用 OpenMM XML 或 OpenFF SMIRNOFF 对结构进行参数化
mol parameterize input.pdb --forcefield amber14-all.xml -o system.xml
```

退出码约定：`0` 成功、`2` 参数无效、`3` 输入无效或校验失败、`4` 不支持的能力、`5` 文件 I/O 失败。输出文件默认采用事务写入且不覆盖已有文件。

### Rust 库接口（`molecular-sdk`）

```rust
use molecular_sdk::{
    NewAtom, Selection, SelectionOptions, SliceInput, SliceOptions, Structure, SystemSlicer,
};

fn main() -> molecular_sdk::MolResult<()> {
    let mut structure = Structure::new();
    let atom = structure.add_atom(NewAtom::new("C1").with_element("C"))?;

    let selected = Selection::parse("name == C*")?
        .evaluate(&structure, SelectionOptions::default())?;
    assert_eq!(selected.atoms, vec![atom]);
    Ok(())
}
```

对完整模拟体系（结构、拓扑、哈密顿量与帧）执行语义切片，并保持一致的原子重映射：

```rust
let result = SystemSlicer::slice(
    &SliceInput {
        structure: &structure,
        topology: &topology,
        hamiltonian: &hamiltonian,
        cell: frame.cell().copied(),
        frame: Some(&frame),
    },
    &selected.atoms,
    SliceOptions::default(), // 默认拒绝跨边界键合项，除非显式设置 BoundaryPolicy::DropCrossingTerms
)?;
```

---

## 验证与质量保障

```bash
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo xtask verify-fixtures
cargo xtask validate-native
cargo xtask validate-engines --output target/engine-validation.json
cargo run --profile fuzz -p xtask -- fuzz --seconds 60
cargo bench -p mol-benches
```

`validate-engines` 会自动检测本机安装的 `gmx`、`sander`/`pmemd` 与 OpenMM；未安装的引擎会如实标记为跳过（skipped），不会伪装为通过。

---

## 仓库结构

```text
crates/mol-core        ID、单位、元素表、结构、帧、晶胞、PBC 与诊断
crates/mol-model       拓扑、哈密顿量 IR、CMAP、PME 元数据与参考求值器
crates/mol-io          流式读写接口与多格式适配器（轨迹、引擎、小分子、力场）
crates/mol-forcefield  力场模板/补丁与 SMIRNOFF SMARTS 参数分配
crates/mol-convert     严格跨引擎转换规划器与损失报告
crates/mol-ops         选择 DSL、体系切片、合并与 PBC/叠合几何操作
crates/molecular-sdk   统一对外导出的 Rust 公共 API crate
crates/mol-capi        C ABI 与零拷贝 DLPack 导出
crates/mol-cli         独立 `mol` 命令行工具
bindings/              C 头文件（`molecular_sdk.h`）与 C++17 封装（`molecular_sdk.hpp`）
benches/               性能基准测试
xtask/                 夹具校验、真实引擎验证、模糊测试与发布打包任务
docs/                  用户文档、格式能力矩阵、架构决策记录与验证报告
tests/                 测试夹具、C/C++ 互操作测试与 CLI 集成测试
```

---

## 文档导航

完整文档索引请见 **[docs/README_zh.md](docs/README_zh.md)**（[English Index](docs/README.md)）：

- [格式能力与声明子集](docs/formats/capabilities.md)
- [C/C++ 与 DLPack 原生绑定指南](docs/bindings.md)
- [总体架构与设计文档](molecular_sdk.md)
- [架构决策记录（ADR 001–020）](docs/README_zh.md#架构决策记录adr)
- [验证报告归档](docs/README_zh.md#验证报告)
- [变更日志](CHANGELOG.md)

## 致谢

Molecular SDK 的开发使用了由阶跃星辰（StepFun）的「阶跃科研助力计划」（StepThesis）提供的大语言模型支持。
