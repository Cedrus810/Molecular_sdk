# 从 C、C++ 和 Python 调用

```bash
cargo build --release -p mol-capi     # target/release/libmolecular_sdk_c.so 或 .dylib
cargo xtask validate-native           # 编译并运行 C、C++ 验收程序
```

接口说明见 [`molecular_sdk.h`](../bindings/c/molecular_sdk.h)。长度单位 nm，时间 ps。
轨迹和结构打开接口按扩展名识别格式，现有 C/C++ 函数无需改动即可读取 `.cif`/`.mmcif`；`validate-native` 已加入 1UBQ mmCIF 检查。

## C++

```cpp
#include "molecular_sdk.hpp"

molecular_sdk::Structure names("system.gro");
const auto atoms = names.select("protein and not name H*");
molecular_sdk::Reader reader("run.xtc");
molecular_sdk::Writer writer("protein.xtc");
while (auto frame = reader.next()) {
    writer.write(frame->select(atoms));
}
writer.finish();
```

```bash
c++ -std=c++17 -Ibindings/c -Ibindings/cpp example.cpp -Ltarget/release -lmolecular_sdk_c
```

## Python（只用标准库）

SDK 不依赖 Python，也不启动解释器。已有的 Python 进程可以按路径加载动态库：

```python
import ctypes as C

lib = C.CDLL("/path/to/libmolecular_sdk_c.so")
lib.mol_abi_version.restype = C.c_uint32
assert lib.mol_abi_version() == 1

lib.mol_last_error.restype = C.c_char_p
lib.mol_reader_open.argtypes = [C.c_char_p, C.c_void_p, C.POINTER(C.c_void_p)]
lib.mol_reader_next.argtypes = [C.c_void_p, C.POINTER(C.c_void_p)]
lib.mol_reader_free.argtypes = lib.mol_frame_free.argtypes = [C.c_void_p]
lib.mol_reader_free.restype = lib.mol_frame_free.restype = None
lib.mol_frame_particle_count.argtypes = [C.c_void_p]
lib.mol_frame_particle_count.restype = C.c_size_t
lib.mol_frame_positions.argtypes = [C.c_void_p]
lib.mol_frame_positions.restype = C.POINTER(C.c_double)


def check(status):
    if status != 0:
        raise RuntimeError(lib.mol_last_error().decode())


reader, frame = C.c_void_p(), C.c_void_p()
check(lib.mol_reader_open(b"run.xtc", None, C.byref(reader)))
while True:
    check(lib.mol_reader_next(reader, C.byref(frame)))
    if not frame:
        break
    count = lib.mol_frame_particle_count(frame)
    positions = lib.mol_frame_positions(frame)  # 3 * count 个 double，释放帧之前有效
    print(count, positions[0], positions[1], positions[2])
    lib.mol_frame_free(frame)
lib.mol_reader_free(reader)
```

指针参数必须声明 `argtypes`，否则 64 位指针会被截成 32 位。

也可以用 `subprocess` 调用 `mol … --json`，读取标准输出的 JSON。

## 按步长读轨迹

`mol_reader_skip` 跳过若干帧，配合 `start:stop:stride`：

```python
lib.mol_reader_skip.argtypes = [C.c_void_p, C.c_uint64, C.POINTER(C.c_uint64)]
check(lib.mol_reader_skip(reader, start, None))
# 每读一帧之后：
check(lib.mol_reader_skip(reader, stride - 1, None))
```

NetCDF 直接跳过，XTC 不解码，其他格式会读完再丢弃。

## 引擎之间转换

```cpp
molecular_sdk::ConvertOptions options;
options.input.coordinates = "system.inpcrd";
options.output_coordinates = "system.gro";
options.output_mdp = "system.mdp";
options.method = MOL_METHOD_PME;
options.cutoff_nm = 0.9;
options.allowed_losses = {"bond-orders"};
const auto result = molecular_sdk::convert_system("system.prmtop", "system.top", options);
// result.warnings、result.report_json；原子换过次序时 result.atom_order 非空
```

C 里是 `mol_convert_system`。已有的文件不会被覆盖，失败时不留文件。

## 拓扑与力场参数

```cpp
molecular_sdk::SystemOptions options;
options.coordinates = "system.inpcrd";   // 可不给
molecular_sdk::System system("system.prmtop", options);
const auto types = system.lj_types();
const auto count = system.lj_type_count();
const double sigma = system.lj_sigma()[types[i] * count + types[j]];  // 已含 NBFIX
```

```python
import numpy as np

class PairException(C.Structure):
    _fields_ = [("atoms", C.c_uint32 * 2), ("charge_product_e2", C.c_double),
                ("sigma_nm", C.c_double), ("epsilon_kj_per_mol", C.c_double)]

P, SIZE = C.c_void_p, C.POINTER(C.c_size_t)
lib.mol_system_open.argtypes = [C.c_char_p, P, C.POINTER(P)]
lib.mol_system_free.argtypes, lib.mol_system_free.restype = [P], None
for name, result, extra in [
    ("particle_count", C.c_size_t, []), ("lj_type_count", C.c_size_t, []),
    ("charges", C.POINTER(C.c_double), []), ("lj_types", C.POINTER(C.c_uint32), []),
    ("lj_sigma", C.POINTER(C.c_double), []), ("lj_epsilon", C.POINTER(C.c_double), []),
    ("bonds", C.POINTER(C.c_uint32), [SIZE]), ("constraints", C.POINTER(C.c_uint32), [SIZE]),
    ("exclusions", C.POINTER(C.c_uint32), [SIZE]),
    ("exceptions", C.POINTER(PairException), [SIZE]),
]:
    function = getattr(lib, "mol_system_" + name)
    function.argtypes, function.restype = [P] + extra, result

system, count = P(), C.c_size_t()
check(lib.mol_system_open(b"system.prmtop", None, C.byref(system)))
n, t = lib.mol_system_particle_count(system), lib.mol_system_lj_type_count(system)
charges = np.ctypeslib.as_array(lib.mol_system_charges(system), (n,)).copy()
types = np.ctypeslib.as_array(lib.mol_system_lj_types(system), (n,)).copy()
sigma = np.ctypeslib.as_array(lib.mol_system_lj_sigma(system), (t, t)).copy()
bonds = lib.mol_system_bonds(system, C.byref(count))       # 空表是空指针
bonds = np.ctypeslib.as_array(bonds, (count.value, 2)).copy() if bonds else np.empty((0, 2), "u4")
lib.mol_system_free(system)
```

数组属于系统句柄，释放后失效，所以上面都 `.copy()`。批量最小镜像用 `mol_minimum_image`，位移是连续的 `float64 [M, 3]`，可以原地写回。

## DLPack

`mol_frame_dlpack` 返回只读的零拷贝张量，形状 `[N, 3]`，`float64`。把指针包成名为 `dltensor_versioned` 的 `PyCapsule`，由对象的 `__dlpack__` 返回，`numpy.from_dlpack` 和 `torch.from_dlpack` 就能使用；消费方会调用释放回调。torch 不检查只读标志，不要写入。
