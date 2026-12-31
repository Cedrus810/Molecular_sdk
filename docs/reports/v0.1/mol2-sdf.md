# MOL2 和 SDF 验收报告

日期：2026-12-28  
设计：[`../../decisions/016-mol2-and-sdf.md`](../../decisions/016-mol2-and-sdf.md)

## 1. 样例

RDKit 2025.09.6 由 SMILES 生成 10 个分子，同时写 V2000、V3000 和逐原子参考值：咖啡因、丙氨酸两性离子、硝基苯、氘代甲醇、TEMPO 自由基、乙腈、溴氯氟碘甲烷、反式二苯乙烯、乙酸钠、带磷酸根的磺酰胺。另有 1022 原子的长链，只能用 V3000。

MOL2 由 antechamber 生成：前三个分子，SYBYL 和 GAFF2 两种类型，Gasteiger 电荷。

## 2. 对照

| 检查 | 结果 |
|---|---|
| SDK 读 V2000 和 V3000，与 RDKit 比元素、形式电荷、同位素、自由基、坐标、键级、数据项 | 10/10，两种版本都通过 |
| SDK 重写后由 RDKit 读回，做同样的比较；再由坐标重建立体化学，比较规范 SMILES | 10/10，两种版本都通过 |
| 1022 原子长链重写后由 RDKit 读回 | 自动用 V3000，坐标差小于 2e-6 Å |
| SDF → MOL2，由 RDKit 读 | 10/10，元素和键数一致 |
| SDF → MOL2 → SDF | 键级、坐标、形式电荷一致 |
| antechamber 的 MOL2 重写后由 ParmEd 比较名字、类型、残基、电荷、坐标、键级，再交给 antechamber 读 | 6/6 |

变异检查：把电荷码反号、对调自由基码、不清旧电荷、改双键立体码、把 MOL2 的未知电荷当 0，五处都被测试查出。

## 3. 限制

- 不做芳香性识别、凯库勒化、加氢，不推断 SYBYL 类型和形式电荷。
- 查询分子、R 基、反应不支持。S-group 和集合只保留原文。
- 只能互相转换，不能转成 PDB 等不存键级的格式。
- 只含一个分子的文件可以作 `mol parameterize` 的输入。
- 没有与 Open Babel 对照，本机没装。形式电荷用的 `UNITY_ATOM_ATTR` 写法只由 SDK 自己读回过；RDKit 和 ParmEd 不读这一段。

## 4. 复现

```bash
mol inspect ligands.sdf --json
mol convert ligands.sdf -o ligands.mol2 --drop chemistry --report losses.json
```

脚本在 `experiments/2026-12-28_mol2-sdf/`：`make_samples.py` 生成样例，`check.py` 做第 2 节的外部读回。
