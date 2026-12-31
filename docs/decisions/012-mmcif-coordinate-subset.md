# ADR 012: mmCIF 坐标结构子集

日期：2026-12-27  
状态：已实现并通过 RCSB 真实文件、Biopython 与 OpenMM 外部读回

## 决定

- `mol-io::mmcif` 只实现坐标结构，不读取化学组件字典，也不展开对称操作。
- CIF 语法层与分子层分开：`tokenizer.rs` 负责 `data_`、`loop_`、标签、三种字符串、注释、`?`/`.` 和带行列的诊断；`reader.rs` 只按标签名取 `_atom_site`、`_cell`、`_struct_conn`。
- 一个文件只允许一个 `data_` 块；多个块在错误中列出全部块名。未知 CIF 控制结构明确拒绝，不猜测。
- 读取器整文件读入内存，因为 `_struct_conn` 可能出现在 `_atom_site` 后面。默认输入上限 256 MiB、每模型 100 万原子，与 OpenMM/AMBER 读取器一致；能力表标记为非流式。
- 作者编号优先：`auth_asym_id`、`auth_seq_id`、`auth_comp_id`、`auth_atom_id`；缺失时回退到对应 `label_*`。
- `ParticleMetadata.canonical` 保存 `label_atom_id`、`label_asym_id`、`label_seq_id`、`label_entity_id`。非聚合物实体的 `label_seq_id` 为 `.`，因此 `seq_id` 必须是 `Option<i32>`，不能伪造连续编号。
- 多模型按 `pdbx_PDB_model_num` 的变化分帧。原子身份必须一致，但 `_atom_site.id` 可以跨模型重新编号；1D3Z 的 10 个模型就是这种情况，比较元数据时忽略 `source_number`。
- 备选构象选择逻辑从 PDB 移到 `altloc.rs`，PDB 与 mmCIF 共用 `AltLocPolicy`、`AltLocChoice` 和警告格式。
- `_struct_conn` 只把 `covale` 和 `disulf` 转成键；`disulf` 记录为单键。`metalc`、`hydrog` 等按类型计数并写入警告。两端 `symmetry` 不同则跳过该键并计数。
- 写出器保留作者与规范编号，坐标用最短可往返十进制。非聚合物实体写 `HETATM`，聚合物写 `ATOM`。键写进 `_struct_conn`，类型统一为 `covale`。
- mmCIF 不存速度、力或物理时间；写出器拒绝速度和力，CLI 的 `--drop velocities,forces` 流程负责显式丢弃。

## 兼容性

- `Format` 新增 `Mmcif`，扩展名为 `cif`/`mmcif`，内容识别 `data_`。
- `ParticleMetadata` 新增 `canonical` 字段；旧的字面量构造需要补 `canonical: None`。
- C/C++ ABI 的函数签名不变，现有按扩展名打开轨迹的接口自动支持 `.cif`/`.mmcif`。

## 没有做

- 化学组件字典、键级芳香性、分数坐标展开、对称操作展开。
- 占有率、B 因子、各向异性位移等非坐标元数据的完整保留。
- mmCIF 流式读取或随机访问。
