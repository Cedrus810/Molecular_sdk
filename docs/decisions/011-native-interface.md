# ADR 011: C ABI、C++ 封装与 DLPack

日期：2026-12-25  
状态：已实现；`cargo xtask validate-native` 通过

## 决定

- 新 crate `mol-capi` 生成 `libmolecular_sdk_c` 动态库和静态库。workspace 禁止 `unsafe`，只有这个 crate 单独放开，并要求每个 `unsafe` 块写明理由。
- 头文件 `bindings/c/molecular_sdk.h` 手写，不用 `cbindgen`：接口很小，手写头文件同时就是契约文档。`validate-native` 逐个比对头文件声明与导出符号，防止两边不一致。
- C++ 封装 `bindings/cpp/molecular_sdk.hpp` 只有头文件，需要 C++17。
- `mol_abi_version()` 在不兼容改动时加一。选项结构带 `struct_size`，以后只在末尾追加字段。

## 帧的所有权

读取器复用缓冲与调用方长期持有数组互相冲突。做法：

1. 帧句柄共享一份不可变数据（`Arc<Frame>`）。
2. 读取器读下一帧时，只有在没人持有上一帧的情况下才复用内存，否则换新缓冲。所以先释放再读可以省内存，不释放也不会读到被改写的数据。
3. setter 写时复制：数据被别处共享时先复制，其他句柄、读取器和张量看不到改动。

因此读取器、帧句柄、张量可以按任意顺序释放。

## DLPack

- `mol_frame_dlpack` 零拷贝，用 DLPack 1.x 结构并标为只读，因为这份内存可能还有其他持有者。
- `mol_frame_dlpack_copy` 给只认旧结构的消费方。旧结构没有只读标志，所以必须复制。
- 内存按 `f64` 对齐，不保证 DLPack 建议的 256 字节对齐；numpy 2.4.6 和 torch 2.12.0 可以直接使用。

## 错误

返回码沿用 `mol` 的退出码，另加 6 表示内部 panic。panic 不会越过 ABI。错误信息按线程保存；JSON 形式带行列、帧号或字节位置。

## 引擎系统（2026-12-28）

`mol_system` 只读，供 SSTMap 一类分析程序取拓扑和力场参数。

- 打开时一次排好 C 布局，访问函数只返回指针，系统释放前有效。结构和坐标是独立句柄，可以比系统活得久。
- LJ 给完整的 `[T, T]` 对称表，不给逐原子 sigma/epsilon：NBFIX 等类型对覆盖无法用逐原子参数加组合规则表达。
- 例外对给最终生效的数值，不给缩放系数。来源是 IR 里展开后的 `terms`，与参考求值和写出器一致。
- 约束和键分开给。OpenMM 会省掉被约束的键，只给键表会让下游漏掉含氢键。
- 输入文件没写的设置返回 `MOL_UNKNOWN` 或 NaN。读取器对没有运行设置的文件把切换方式填成 `None`，接口按"静电方法未知则切换方式也未知"处理。
- 加载走新的 `load_parameters`：不要求 AMBER 坐标和 GROMACS mdp。转换用的 `load_system` 仍然要求。

`mol_minimum_image` 批量调用时每个盒只检查和求逆一次（`MinimumImage`），算法与 `Cell::minimum_image` 是同一份代码。

## 系统转换（2026-12-30）

- `mol_convert_system` 从文件到文件，等于 `mol convert`。不接受内存里的体系：`mol_system` 是只读的分析视图，没有保留写出要用的全部内容。
- 损失要用和 `--allow-loss` 相同的名字逐项同意，缺哪个写在错误信息里。
- 先写到临时文件，全部成功才用硬链接换成正式名字。不覆盖已有文件，失败不留文件。
- `mol_convert_options` 里 0 一律表示没有给，所以 `memset` 清零就能用。
- 原子次序变了时由 `mol_conversion_atom_order` 给出，旧次序的轨迹要照它重排。
- `mol_system_options` 末尾加了约束参考坐标和 CHARMM 的盒子。`struct_size` 比现在小的旧调用方仍能用，缺的字段按 0 处理。

## 没有做

Windows 上的原生验收没有实现。几何操作只有 `mol_superpose`、`mol_minimum_image` 和补全分子，其余用命令行或 Rust。
