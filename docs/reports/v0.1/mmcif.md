# mmCIF 坐标结构适配器验收报告

日期：2026-12-27  
状态：第 7 步已实现并通过真实 RCSB 文件、PDB 对照、Biopython/OpenMM 外部读回和 C ABI 检查。

## 1. 交付范围

新增 `mol-io::mmcif`：

- `tokenizer.rs`：CIF 1.1 语法层，支持 `data_`、`loop_`、标签、注释、单/双引号、行首分号多行文本、`?`/`.`、大小写不敏感关键字和带行列的诊断。
- `reader.rs`：`_atom_site`、`_cell`、`_struct_conn` 坐标结构子集。
- `writer.rs`：最短可往返坐标、作者/规范编号、盒子、`_struct_conn` 键和多模型输出。
- `altloc.rs`：从 PDB 移出的备选构象选择逻辑，PDB/mmCIF 共用。
- `Format::Mmcif`、SDK 轨迹入口、CLI 报告/单位说明、C ABI 扩展名识别。

设计决定见 [ADR 012](../../decisions/012-mmcif-coordinate-subset.md)。

## 2. 声明子集

- 只做坐标结构，不做化学组件字典、分数坐标或对称操作展开。
- 作者编号优先，缺失时回退到 `label_*`；规范编号保存在 `ParticleMetadata.canonical`。
- 非聚合物实体的 `label_seq_id` 为 `.`，用 `Option<i32>` 保留“不适用”，不伪造编号。
- 多模型按 `pdbx_PDB_model_num` 的变化分帧；原子身份必须一致，但允许 `_atom_site.id` 跨模型重新编号。
- 备选构象默认拒绝，`--altloc highest|标签` 按残基选择并记录警告。
- `_struct_conn` 只转换 `covale` 和 `disulf`；其他类型按计数警告；不同 symmetry 的键跳过并警告。
- 整文件读入内存，默认上限 256 MiB、每模型 100 万原子；非流式、非随机访问。
- 不保留占有率、B 因子和各向异性位移；不存速度、力或物理时间。

## 3. 真实文件与对照

下载日期均为 2026-12-27，来源 `https://files.rcsb.org/download/<ID>.cif`。

| 条目 | 原始 `_atom_site` 行数 | SDK 原子/帧 | 用途 | mmCIF SHA-256 |
|---|---:|---:|---|---|
| 1UBQ | 660 | 660 / 1 | 水与规范/作者链名差异 | `056f98710cb2b36f633c45e41902a02eb446e82871da21ff2dd44f74a56ca0f6` |
| 1HSG | 1686 | 1686 / 1 | 配体、两条链 | `d2ba73b5c4be05c45275571bbb4dd042347927f91c6c05038c0df5d1ce23c268` |
| 4W53 | 1521 | 1447 / 1 | 备选构象 | `9c9600b7f7050aeab6fc09daf2ac4ac6d14ebb1ccb26c647ebb1633cb9c098e6` |
| 1CBN | 777 | 644 / 1 | 备选构象、二硫键 | `83d45c1ea0f0f9f352fda9502522fa674a11c4af7edcd568ca0a646862f33883` |
| 2PTC | 2241 | 2241 / 1 | 插入码、编号差异、二硫键 | `4b663a459fbbcb1052892c1ac2a1278ad8695f446e757133cbda0b780497e2df` |
| 1D3Z | 12310 | 1231 / 10 | 多模型、跨模型重新编号 | `7242859f3508ff1711e5b38a78b14c960f137c096f36302406223c93b909c407` |
| 8PHS | 100011 | 100011 / 1 | 超过 PDB 99999 原子上限 | `14eb57a0f511a5b19fb639d8077abaacf3484c022d47473aef57a87e830db815` |

对应 PDB 校验和：

| 条目 | PDB SHA-256 |
|---|---|
| 1UBQ | `d4a6812d8951cf6594e6a0763f089e35f5a80b62acb3c117b2c5565228a7b161` |
| 1HSG | `d430675c358060808ef614002cfdcfcfa824714d89f1240adf5749d2ba60fed2` |
| 4W53 | `72259fdc1e9a72bfcd5f1289258f0e896d987c02c0374230db9060275ee96b08` |
| 1CBN | `ee7936e9fa19132f7e8a39915332c82cae6c5691e1d84d28174983fcdc16b54e` |
| 2PTC | `0b3880b05cfba506159267e7e2f3c851b89ea736e9ce822e0c0102d720e26ee9` |
| 1D3Z | `21099cb88231455fdfab4095dddfadcc85cc4213e105cf5f9cfff2ca21993378` |

1UBQ 和 2PTC 已作为 F44/F45 存入 `tests/fixtures/mmcif/` 并登记 manifest；其余文件保留在 `experiments/2026-12-27_mmcif-validation/`。

## 4. PDB 对照与负对照

`crates/mol-io/tests/mmcif_real.rs` 的两个 ignored 测试需要上述实验目录：

```bash
cargo test --offline -p mol-io --test mmcif_real -- --ignored
```

结果：

- 前六个条目与对应 PDB 的原子名、元素、残基名/编号、插入码、链名逐项相同。
- 坐标逐分量比较，容差 `0.000051 nm`（PDB 0.001 Å 的半步长加浮点余量）；全部通过。原子序号不直接比较，因为 PDB `TER` 会占号。
- 1CBN 检出 3 个二硫键，2PTC 检出 9 个二硫键。
- 2PTC 的 6 个 `metalc` 连接按警告跳过，不与 PDB `CONECT` 比较。
- 负对照：把 2PTC 的 `_atom_site.auth_seq_id` 与 `_atom_site.label_seq_id` 两列对调，SDK 与 PDB 的比较按预期失败。

首次真实文件失败是 1D3Z：10 个模型的原子身份相同，但 `_atom_site.id` 从 1 重新编号到 12310。修复为多模型元数据比较忽略 `source_number`，每个模型内部仍检查重复 ID。

## 5. 外部写出器读回

SDK 将七个条目分别转换为 mmCIF，再由 Biopython 1.88 `MMCIFParser` 和 OpenMM 8.5.2 `PDBxFile` 读回。

| 条目 | Biopython 原子数 | 元数据逐项相同 | 最大坐标差 (Å) | OpenMM 原子/帧 |
|---|---:|---|---:|---:|
| 1UBQ | 660 | 是 | 0.0 | 660 / 1 |
| 1HSG | 1686 | 是 | 0.0 | 1686 / 1 |
| 4W53 | 1447 | 是 | 0.0 | 1447 / 1 |
| 1CBN | 644 | 是 | 0.0 | 644 / 1 |
| 2PTC | 2241 | 是 | 0.0 | 2241 / 1 |
| 1D3Z | 12310 | 是 | 0.0 | 1231 / 10 |
| 8PHS | 100011 | 是 | 0.0 | 100011 / 1 |

外部对照还促成了两个修正：非聚合物实体必须保留 `label_seq_id = .` 并写 `HETATM`，否则 Biopython 会把水/配体的残基类型从 `W`/`H_*` 变成空白；`_struct_conn` 的键 ID 改为逐行递增，避免重复。

## 6. 自动检查

```text
cargo fmt --all -- --check                 passed
cargo test --offline --workspace           307 tests passed
cargo clippy --offline --workspace --all-targets -- -D warnings  passed
cargo xtask verify-fixtures                F01–F45 passed
cargo xtask validate-native                39 exports; C/C++ ASan+UBSan passed
cargo test -p mol-io --test mmcif_real -- --ignored  2 passed
```

`validate-engines --require-all` 107/107 通过，报告：`target/engine-validation-mmcif.{json,md}`。
