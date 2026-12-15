# 坐标转换

`spacetime_transform` 在 J2000、会合系、EPPR（星历脉动旋转系）与 GCRS、EBCRS 之间批量转状态。GCRS 与 EBCRS 的转换由 `r2s2` 与 `calcephpy` 完成，二者是包的硬依赖，许可证声明见 `NOTICE`。转移设计的目标星历与设计结果的复核都靠它统一坐标与单位的约定。

## 最常用：惯性到会合系

```python
from e2m2e.api import Facade

result = Facade().spacetime_transform(
    states=[[384400.0, 0.0, 0.0, 0.0, 1.02, 0.0]],
    times=[0.0],
    transform_type="j2000_to_synodic",
    et0_jd=2461620.5,
)
print(result.status.name, result.transform_type)
print(result.states)
print(result.times)
```

`states` 与 `times` 逐行对应，长度必须一致。

## 六种转换

| `transform_type` | 输入坐标系与单位 | 输出坐标系与单位 |
| --- | --- | --- |
| `j2000_to_synodic` | 地心 J2000，km 与 km/s | 质心原点会合系，无量纲 |
| `synodic_to_j2000` | 会合系无量纲 | 地心 J2000，km 与 km/s |
| `j2000_to_eppr` | 地心 J2000，km 与 km/s | EPPR 无量纲 |
| `eppr_to_j2000` | EPPR 无量纲 | 地心 J2000，km 与 km/s |
| `gcrs_to_ebcrs` | GCRS | EBCRS |
| `ebcrs_to_gcrs` | EBCRS | GCRS |

## 时间的语义

`times` 的解释按 `transform_type` 分：

| 类型 | 输入 `times` | 输出 `times` |
| --- | --- | --- |
| 会合系与 EPPR 转换 | 相对 `et0_jd` 的无量纲时间 | 绝对 JD_TDB |
| `gcrs_to_ebcrs` | JD_TT | 绝对 JD_TDB |
| `ebcrs_to_gcrs` | JD_TDB | JD_TT |

`et0_jd` 是参考历元 JD_TDB。本例输入 0 时刻，输出就是 `et0_jd` 本身。

## 与设计响应配合

设计响应的 `states` 是固定单位的会合系无量纲状态，长度单位 384400 km，速度单位 1.0245 km/s。`j2000_to_synodic` 的输出长度单位是当刻地月距离，速度单位随之变化。

- 要给转移设计提供 `target_ephemeris`：用设计响应的 `states` 换算，不要用坐标转换的输出。
- 要复核设计结果：先把 `j2000_to_synodic` 的输出换算到与会合系设计结果相同的单位约定下，再比较。

## 内核要求

会合系与 EPPR 转换按参考历元读星历，需要 SPICE 内核。`gcrs_to_ebcrs` 与 `ebcrs_to_gcrs` 的 `ephemeris_path` 是必填项，指向自带时间星历的历表，首选 JPL 的 `de440t.bsp`（`https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440t.bsp`），这份不在资产包里，要自行从 JPL 下载。门面、CLI 与 MCP 的 `ephemeris_path` 只接受单个路径，经它们调用时要用这类单文件历表。INPOP21a 的 spice 历表对是主文件加时间星历两份，只能在算法层按列表传给 `GCRSEBCRSSystem([主文件, 时间文件])`。这对内核由 `make kernels` 从资产项目 `kernels/v2` 包取到，也随仓库经 git-lfs 入库。内核缺失或历表不含时间星历时报错列出缺失文件与查找目录。

## 失败处理

- `states` 与 `times` 长度不一致：直接报 `INVALID_PARAMS`。
- `transform_type` 非法：请求校验拒绝。
- 状态不是一维数组：算法层报错，`Facade` 边界改写为 `TRANSFORM_FAILED`。
- 缺内核或星历文件：报错列出缺失项。

下一步：[调用方式](/guide/interfaces.html)。
