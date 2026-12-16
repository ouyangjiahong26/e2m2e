# 坐标转换

`TimeFrameSystem` 是独立构造的时空系统类，统一承载时间系统与参考坐标系统，提供会合系、EPPR（星历脉动旋转系）、J2000、GCRS 与 EBCRS 之间的六种耦合转换。GCRS 与 EBCRS 的转换由 `r2s2` 与 `calcephpy` 完成，二者是包的硬依赖，许可证声明见 `NOTICE`。转移设计的目标星历与设计结果的复核都靠它统一坐标与单位的约定。

## 最小调用

```python
from e2m2e.api import J2000ToSynodicRequest, TimeFrameSystem

system = TimeFrameSystem()
result = system.j2000_to_synodic(
    J2000ToSynodicRequest(
        states=[[384400.0, 0.0, 0.0, 0.0, 1.02, 0.0]],
        times=[0.0],
        et0_jd=2461620.5,
    )
)
print(result.status.name, result.times_jd_tdb)
print(result.states)
```

`TimeFrameSystem()` 构造时不加载内核。会合系与 EPPR 方法在首次使用时按 `Config.kernel_dir` 惰性加载设计内核，并在同一实例内复用转换器。每个方法接收对应的类型化请求模型，响应保留统一状态三元组。

## 六种方法

| 方法 | 输入 | 输出 |
| --- | --- | --- |
| `synodic_to_j2000` | 质心原点会合系无量纲六维状态，相对 `et0_jd` 的无量纲时间 | 地心 J2000 状态，km 与 km/s，绝对 `times_jd_tdb` |
| `j2000_to_synodic` | 地心 J2000 状态，km 与 km/s，相对 `et0_jd` 的无量纲时间 | 质心原点会合系无量纲六维状态，绝对 `times_jd_tdb` |
| `j2000_to_eppr` | 地心 J2000 状态，km 与 km/s，相对 `et0_jd` 的无量纲时间 | 质心原点 EPPR 无量纲六维状态，绝对 `times_jd_tdb` |
| `eppr_to_j2000` | 质心原点 EPPR 无量纲六维状态，相对 `et0_jd` 的无量纲时间 | 地心 J2000 状态，km 与 km/s，绝对 `times_jd_tdb` |
| `gcrs_to_ebcrs` | 地心 GCRS 三维位置，km，JD_TT | EBCRS 三维位置，km，JD_TDB |
| `ebcrs_to_gcrs` | EBCRS 三维位置，km，JD_TDB | 地心 GCRS 三维位置，km，JD_TT |

会合系与 EPPR 的四个请求使用 `states`、`times` 与 `et0_jd`。`states` 每项为 `[x, y, z, vx, vy, vz]`，`times` 是相对 `et0_jd`（JD_TDB）的无量纲时间。输出状态对应绝对 `times_jd_tdb`。

GCRS 与 EBCRS 的两个请求使用 `positions`、对应方向的绝对儒略日时间与必需的单文件 `ephemeris_path`。`positions` 每项为 `[x, y, z]`，单位 km。

## 单位与原点的区别

设计响应中的 `states` 按固定单位 384400 km 与 1.0245 km/s 无量纲化。`TimeFrameSystem` 输出到会合系或 EPPR 的无量纲状态，长度单位取当刻地月距离，速度单位随历元变化。两套无量纲约定不能混用。

- 要给转移设计提供 `target_ephemeris`：用设计响应的 `states`，不要用坐标转换的输出。
- 要复核设计结果：先把设计结果按固定单位约定换算后再比较。
- `synodic_to_j2000` 与 `eppr_to_j2000` 输出地心 J2000 状态。`gcrs_to_ebcrs` 输出地月质心 EBCRS 位置。

## 批量输入

所有方法都接受批量数组：

- `states` 或 `positions` 至少包含一项。
- 六维状态恰有 6 个元素，三维位置恰有 3 个元素。
- 状态或位置数组必须与对应的时间数组等长。
- 空批量、长度不一致或维数错误在请求模型处拒绝。经 CLI、MCP 或 sidecar 调用时报 `INVALID_PARAMS`。

## 内核要求

会合系与 EPPR 方法按参考历元读取星历，需要 `Config.kernel_dir` 指向的 SPICE 内核。构造 `TimeFrameSystem` 时不预加载，首次调用时按需加载。

`gcrs_to_ebcrs` 与 `ebcrs_to_gcrs` 的 `ephemeris_path` 是必填项，指向自带时间星历的历表，首选 JPL 的 `de440t.bsp`（`https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440t.bsp`）。这份历表不在资产包里，要自行从 JPL 下载。公开接口只接受单个历表路径。INPOP21a 的 spice 历表对是主文件加时间星历两份，只能在算法层按列表传给 `GCRSEBCRSSystem([主文件, 时间文件])`。

## 与设计响应配合

设计响应的 `states` 与会合系坐标转换输出的单位不同。需要把惯性星历送入转移设计时，按转移设计字段说明处理目标星历。需要比较转换结果与设计结果时，先统一到相同的单位与原点约定，再计算差值。

## 失败处理

- 请求字段缺失、空批量、长度不一致或状态与位置维数错误：请求模型抛出 `ValidationError`，传输层映射为 `INVALID_PARAMS`。
- 状态或位置来自算法层且形状非法：算法层报错，`TimeFrameSystem` 改写为 `TRANSFORM_FAILED`，`details` 带异常类型名。
- 缺内核、历表文件不存在或历表不含时间星历：报 `TRANSFORM_FAILED`，`message` 给出缺失项，`details` 带异常类型名。
- 缺 Rust 扩展或扩展符号：报 `TRANSFORM_FAILED`，`details.exception` 为 `RustExtensionUnavailableError`，按提示执行 `make dev`。
- 不支持的能力返回明确的失败，不做静默降级。

下一步：[调用方式](/guide/interfaces.html)。
