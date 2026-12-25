# P3 E02 System Slice 验证报告

日期：2026-12-24  
范围：`mol-ops` 的语义系统切片与索引重映射。  
状态：已实现并通过本地回归、完整 workspace、严格 Clippy、无 Python PATH 和样例校验；尚未接入 CLI，也没有针对切片结果的专用外部引擎数值验收。

## 1. 交付内容

新增 `mol-ops::SystemSlicer`，并重新导出到 `molecular-sdk`：

- `SliceInput`：借用 `Structure`、`Topology`、`Hamiltonian`、可选 `Cell` 和可选 `Frame`。
- `SliceOptions` / `BoundaryPolicy`：默认 `RequireComplete`，也可显式选择 `DropCrossingTerms`。
- `SliceMappings`：原子、残基和链的旧到新、新到旧映射。
- `DroppedTerms`：结构键、拓扑项、非键项、约束、虚拟位点和势能项的分类丢失计数。
- `SlicedSystem` / `SliceResult` / `SliceReport`：重建后的系统及可序列化报告。

## 2. 语义契约

- 原子顺序严格等于调用方给出的旧 `AtomId` 顺序；重复和越界索引被拒绝。
- 仅保留被选原子使用的链和残基，按源顺序重编号；原子、链、残基、结构键和拓扑项 ID 保持密集连续。
- 保留原子名称、元素、源编号、形式电荷、质量、残基/链元数据、键级、拓扑参数、势能参数和来源字符串。
- 帧的位置、速度和力按同一原子映射重排；step、time 和帧盒保留。帧粒子数与结构原子数不一致时拒绝。
- 默认策略拒绝切断结构键、拓扑键、角、二面角、约束或成键势能项。
- `DropCrossingTerms` 显式允许丢弃上述跨边界项，并在报告中计数。
- 排除、例外、LJ 和 Coulomb 项只要有一个原子未被选择就丢弃，因为与已删除原子的相互作用不能继续保留。
- 被选虚拟位点缺少任一父节点时始终拒绝；未被选中的虚拟位点丢弃并计数。
- 不推断新的非键对，不修改输入，不承诺断裂分子的化学有效性。
- 完整置换后执行逆置换必须精确恢复原系统，包括项顺序和帧数据。

## 3. 回归测试

`crates/mol-ops/tests/slice.rs` 的 9 个集成测试覆盖：

1. 任意顺序子集的双向映射、元数据、拓扑、Hamiltonian 和帧数据保留。
2. 所有跨边界类别的显式丢弃与计数。
3. 完全位于选择外的项在严格策略下丢弃且不报边界错误。
4. 默认策略逐类拒绝跨边界结构键、拓扑项、约束和成键势能。
5. 非键项和排除/例外在严格策略下仍按契约丢弃。
6. 虚拟位点父节点保护及未选位点计数。
7. 重复/越界选择、帧数量冲突、损坏结构和非法盒拒绝。
8. 空选择生成有效空系统并报告所有移除项。
9. `SliceReport` JSON 往返，以及完整置换加逆置换的精确恢复。

## 4. 本地验证

```text
cargo fmt --all -- --check                         passed
cargo test -p mol-ops                              passed：17 tests，0 failed
cargo clippy -p mol-ops --all-targets -- -D warnings  passed
cargo test --workspace                             passed：143 tests，0 failed
cargo clippy --workspace --all-targets -- -D warnings  passed
cargo build --workspace                           passed
cargo xtask verify-fixtures                       passed：F01–F16
tests/interop/check_no_python.sh                   passed：143 tests
cargo xtask validate-engines --output target/engine-validation.json
                                                  status: Skipped（本机无原生引擎）
cargo xtask package --output target/package-e02-accepted  passed
```

143 个测试的分布为 Core 19、I/O 58、CLI 单元测试 1、CLI 集成测试 19、Topology 6、Hamiltonian 7、Conversion Planner 13、xtask 3、Selection 8、System Slice 9。

续接时的基线为 134 个测试通过；严格 Clippy 因 `slice.rs` 中未使用的 `remap_atoms` 失败。该函数已删除，E02 聚焦测试和完整 workspace Clippy 均已通过。

## 5. 当前限制

- 这是内存 API，尚未接入 CLI 选择参数或文件导出工作流。
- `DropCrossingTerms` 是显式有损操作；报告计数不代表物理等价已经验证。
- 不重建力场参数，不生成与删除原子的新相互作用，不求解约束。
- E03 Merge、E04 Geometry、C ABI、C++ 和 DLPack 尚未实现。
- M07 的三类引擎单点对照针对源样例，不是 System Slice 的专用验收；切片后系统的外部数值对照仍待执行。

设计依据见 [`../../decisions/008-system-slicing.md`](../../decisions/008-system-slicing.md)。
