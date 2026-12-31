# ADR 013：AMBER NetCDF 读取

日期：2026-12-28  
状态：已实现；证据见 [`../reports/v0.1/netcdf.md`](../reports/v0.1/netcdf.md)

## 决定

- 自己解析 NetCDF-3 文件头，不引入依赖。AMBER 轨迹是 NetCDF-3 定长布局，头里给出每个变量的起点和类型，剩下只是按偏移读大端浮点数。
- 支持三种 NetCDF-3 变体：classic、64-bit offset（sander、cpptraj、MDTraj 的默认）、64-bit data（CDF-5）。
- NetCDF-4 的底层是 HDF5，不支持。报错里给出转换命令 `nccopy -k cdf5 in.nc out.nc`。
- 只读，不写。
- 单位按 AMBER 约定核对 `units`，并应用 `scale_factor`（AMBER 的速度为 20.455）。坐标、盒的单位不符时报错；速度、力、时间的单位不符时忽略该字段并给警告，坐标仍可用。
- 约定里没有步数，所以 `step` 缺失，不用帧号代替。
- 重启文件（`.ncrst`）是单帧。AMBER 坐标入口按文件头识别 NetCDF，因为 AMBER 常把它写成 `.rst7`。

## 跳帧

`TrajectoryReader::skip_frames` 返回实际跳过的帧数。NetCDF 直接改帧号；XTC 读过压缩数据但不解码；其余格式用默认实现，解码后丢弃。跳过的帧不做完整校验。
