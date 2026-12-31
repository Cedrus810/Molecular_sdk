# C/C++ 接口与 DLPack 验证报告

日期：2026-12-25  
范围：E05、E05a、E06。设计见 [`../../decisions/011-native-interface.md`](../../decisions/011-native-interface.md)，用法见 [`../../bindings.md`](../../bindings.md)。

`cargo xtask validate-native` 做三件事：

1. 编译动态库，核对导出函数与头文件一致。
2. 编译并运行独立的 C 程序 [`native_c.c`](../../../tests/interop/native_c.c)，DLPack 结构在程序里另行声明。
3. 编译并运行 C++ 程序 [`native_cpp.cpp`](../../../tests/interop/native_cpp.cpp)。

两个程序都以 `-Wall -Wextra -Werror` 编译，并带 AddressSanitizer、LeakSanitizer 和 UndefinedBehaviorSanitizer 运行（编译器不支持时退回普通编译并注明）。

| 要求 | 验证 |
|---|---|
| 保留第 1 帧视图，读第 2 帧，释放读取器后第 1 帧不变 | 通过 |
| 张量的指针、类型、形状、步幅、设备 | 通过；零拷贝指针与帧指针相同 |
| 释放回调恰好执行一次，释放顺序任意 | 通过；无泄漏、无重复释放 |
| panic 不越过 ABI | 单元测试通过 |
| 空指针、错误参数、错误文件 | 各有对应返回码 |
| 外部数组库 | numpy 2.4.6 识别为只读，零拷贝；torch 2.12.0 零拷贝（手动运行，不在自动任务里） |

## 引擎系统与最小镜像（2026-12-28）

`native_c.c` 读 7 个样例，参考值由别的程序读同一份文件得到，不经过本 SDK：AMBER 用 ParmEd 4.3.1，GROMACS 和 System XML 用 OpenMM 8.5.2。

| 样例 | 原子 | 键 | 约束 | 排除 | 例外 | 虚拟位点 | 例外 Σqq (e²) | 例外 Σε (kJ/mol) |
|---|---|---|---|---|---|---|---|---|
| `amber/ala-dipeptide.prmtop` | 22 | 21 | 0 | 57 | 41 | 0 | 0.46602 | 5.41028 |
| `amber/solvated.prmtop` | 1546 | 1545 | 0 | 1581 | 41 | 0 | 0.46602 | 5.41028 |
| `amber/opc-box.prmtop` | 1728 | 1296 | 0 | 2592 | 0 | 432 | 0 | 0 |
| `gromacs/ff14sb-ubq.top` | 1231 | 1237 | 0 | 3494 | 3264 | 0 | 30.34734 | 427.83980 |
| `gromacs/solvated.top` | 1107 | 824 | 855 | 1566 | 650 | 0 | 6.68366 | 87.16505 |
| `openmm/solvated-system.xml` | 1546 | 21 | 1524 | 1581 | 41 | 0 | 0.46602 | 5.41028 |
| `openmm/tip5p-box.xml` | 2185 | 0 | 1311 | 4370 | 0 | 874 | 0 | 0 |

- 总电荷与求和值的容差为 1e-6 e、1e-6 e²、1e-5 kJ/mol，来自 prmtop 的 8 位有效数字。
- `opc-box` 在 ParmEd 里是 1728 个键，多出的 432 个是 O–EP 零键；SDK 把它们读成虚拟位点。
- `gromacs/solvated.top` 的 824 = 254 个溶质键 + 285 个 SETTLE 水各 2 个 O–H。
- 另测：类型对覆盖（NBFIX）进入 LJ 表；没有 mdp 时设置为未知；有 mdp 时 PME 参数与文件一致；结构和坐标句柄比系统活得久。
- 最小镜像速度（100 万个位移，单线程）：正交盒 107 ns/个，截角八面体 160 ns/个。SSTMap 现有的 Python 实现分别是 40 ns 和约 112,000 ns，所以正交盒用 numpy 仍然更快。
- 加速后的实现与改动前逐位比较：6 种盒、8 种周期组合、288 万个位移（含半盒等长镜像），没有不同。
- 最小镜像：正交盒和强偏斜三斜盒各 500 个位移，与 17³ 个晶格点的穷举一致（距离平方差 < 1e-12 nm²）。偏斜盒里确有"分数坐标取整"会算错的位移，测试要求至少出现一个。

环境：Linux x86_64，GCC。macOS、Windows 和发布包内的动态库都没有运行过。
