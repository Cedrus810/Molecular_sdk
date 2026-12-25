# P3 E01 Selection DSL 验证报告

日期：2026-12-24  
范围：`mol-ops` 的 Selection DSL v1。  
状态：词法、语法、类型检查、求值、诊断和 8 个集成测试已实现并通过本地检查；尚未接入 CLI 或 E02 Slice。

## 1. 交付内容

新增 `mol-ops` crate，并重新导出到 `molecular-sdk`：

- `Selection::parse`：词法、语法分析和类型检查。
- `Selection::evaluate`：按 `Structure::atoms` 顺序返回匹配的 `AtomId`。
- `SelectionExpression`：Predicate、And、Or、Not 强类型 AST。
- `SelectionField`：`name`、`element`、`resid`。
- `SelectionComparator`：`==`、`!=`。
- `SelectionValue`：通配符字符串或 `u32` 残基号。
- `SelectionOptions`/`MissingFieldPolicy`：缺失字段默认报错，也可显式跳过。
- `SELECTION_VOCABULARY_VERSION = 1`。

## 2. 语法与语义

```text
expression := or
or         := and (OR and)*
and        := unary (AND unary)*
unary      := NOT unary | primary
primary    := '(' expression ')' | predicate
predicate  := FIELD ('==' | '!=') VALUE
```

- 优先级固定为 `not` > `and` > `or`，括号可覆盖。
- 字段名和布尔关键字不区分大小写。
- `name` 区分大小写；`element` 使用 ASCII 不区分大小写。
- `name`/`element` 支持 `*` 和 `?` 通配符；引号字符串支持 `\\`、`\'`、`\"`、`\n`、`\r`、`\t`。
- `resid` 匹配 `Residue::source_number`，只接受非负 `u32` 整数。
- 缺失 `element` 或残基/源编号时，默认返回包含原子 ID、字段、行列的 Diagnostic；`Skip` 策略将该谓词视为不匹配。
- 未知字段（如 `protein`）、错误比较符、类型错误、尾随 token 和损坏字符串均被拒绝。
- 求值不修改结构，结果保持原子顺序且不重复。

## 3. 回归测试

`crates/mol-ops/tests/selection.rs` 的 8 个集成测试覆盖：

1. `not`/`and`/`or` 优先级与括号。
2. `*`/`?` 通配符、大小写规则和重复匹配去重。
3. 单双引号及转义。
4. 缺失字段 Error/Skip。
5. `resid` 源编号匹配。
6. 未知词表、类型错误和源位置。
7. 损坏字符串、比较符和空输入。
8. 强类型 AST 值与 span。

## 4. 本地验证

```text
cargo fmt --all -- --check                         passed
cargo test -p mol-ops                              passed：8 tests，0 failed
cargo clippy -p mol-ops --all-targets -- -D warnings  passed
cargo test --workspace                             passed：134 tests，0 failed
cargo clippy --workspace --all-targets -- -D warnings  passed
cargo build --workspace                            passed（独立目标目录）
tests/interop/check_no_python.sh                   passed
cargo xtask package --output target/package-e01-final  passed
```

134 个测试的分布为 Core 19、I/O 58、CLI 单元测试 1、CLI 集成测试 19、Topology 6、Hamiltonian 7、Conversion Planner 13、xtask 3、Selection 8。最终发布包为 `target/package-e01-final/molecular-sdk-0.1.0-x86_64-unknown-linux-gnu.tar.gz`，SHA-256 `c18249413034cf9aab14d2d709b2ea2f9ff210cb4886a5bc79d18a299135ce8f`。包内 `SHA256SUMS` 全部通过，包含 Selection ADR、报告和 F01–F16 样例，CLI XYZ 冒烟通过。

## 5. 当前限制

- 尚未接入 CLI 选择参数；E02 Slice 已实现，但 Selection 与其组合尚无专用工作流。
- 不支持数值范围、空间谓词、链选择、正则表达式或 `protein` 等分类词表。
- v1 只决定原子集合，不负责重建 Topology、Hamiltonian 或帧数据。
