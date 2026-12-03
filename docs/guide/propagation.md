# 星历传播

`orbit_propagation` 用独立力模型外推一条状态，返回等间隔星历。设计响应的 `ephemeris` 是设计链路内的标称星历，本页的工具用于独立复核、延长弧段与自定义力模型。

## 最小调用

```python
from e2m2e.api import Facade

result = Facade().orbit_propagation(
    initial_state=[7000.0, 0.0, 0.0, 0.0, 7.5, 0.0],
    epoch="2027-08-02T00:00:00",
    duration=6.0 * 3600.0,
    output_step=60.0,
)
print(result.status.name, result.cause.name, result.n_points)
print(result.final_state)
```

- `initial_state`：GCRS 惯性系状态，km 与 km/s，长度 6。
- `epoch`：UTC，ISO 字符串或 `[年,月,日,时,分,秒]`。
- `duration`：预报时长，秒，恒为正。方向由 `direction` 给。
- `output_step`：输出间隔，秒。缺省 3600。

缺省力模型是地球点质量引力加月球与太阳第三体引力，形状为：

```python
{
    "version": 1,
    "forces": [
        {"name": "gravity_earth", "type": "PointMassGravity",
         "enabled": True, "params": {"body": "EARTH", "mu": 398600.435507}},
        {"name": "gravity_moon", "type": "ThirdBodyGravity",
         "enabled": True, "params": {"body": "MOON"}},
        {"name": "gravity_sun", "type": "ThirdBodyGravity",
         "enabled": True, "params": {"body": "SUN"}},
    ],
}
```

## 从设计结果接着传播

设计响应的 `force_config` 与 `initial_state` 可以直接复用，几何与力模型都和设计时一致：

```python
nominal = Facade().design_orbit(
    orbit_type="halo",
    collinear_point=2,
    amplitude=30000.0,
    epoch=(2024, 1, 1, 0, 0, 0.0),
    duration=7.0 * 86400.0,
)

extended = Facade().orbit_propagation(
    initial_state=nominal.initial_state,
    epoch="2024-01-01T00:00:00",
    duration=14.0 * 86400.0,
    force_config=nominal.force_config,   # 同一套力模型
    output_step=600.0,
)
```

要加球谐、光压或大气，在 `forces` 里追加或修改条目。配置 schema 是 `{"version": 1, "forces": [...]}`，每条为 `{name, type, enabled, params}`。可用类型见[参考层的力模型](/reference/api/e2m2e/algorithm/forces/index.html)。

光压实验可以在进程内直接查询单点加速度。`SolarRadiationPressure` 与 `EcomSolarRadiationPressure` 的 `compute_acceleration(et, state, observer)` 接受 SPICE et 与状态，返回 km/s^2。ECOM 的 `compute_acceleration` 需要含位置与速度的六维状态，轨道法向由二者导出。实验规格可以带 `reference_irradiance_w_m2` 与 `ConicalShadowModel` 的自定义半径，单点查询与传播使用同一份力规格。

## 圆锥阴影合成

`ConicalShadowModel` 从航天器看太阳与遮挡体，按圆锥几何算每个遮挡体的单体光照份额，再合成多体阴影。

两体部分阴影且日面上不重叠时，合成份额取精确并集 `f1 + f2 - 1`。两体重叠或遮挡体多于两个时取 `min`。`min` 是可见份额的上界，会高估通量、低估遮挡深度，判据切换处合成份额会有跳变。

误差界按日面面积归一。两个完全落在日面内的小遮挡圆重叠时，`min` 与精确并集之差等于（较小遮挡面积减两圆交叠面积）除以日面面积。三个互不相交且完全落在日面内的小圆，差等于两个非最大遮挡面积之和除以日面面积。固定各遮挡面积时，互不相交使并集最大，这是 `min` 上界的最坏偏差。默认测试取 0.005 rad 日面角半径，遮挡体角半径 0.0012 rad 与 0.0009 rad，两体偏差约 0.019。三体取 0.0008 rad、0.0007 rad 与 0.0006 rad，偏差约 0.034。

地球与月球同时部分遮挡日面时，偏差可以很大。取日面角半径 0.00465 rad、地球 0.0166 rad、月球 0.0248 rad，两遮挡圆中心角距 0.0406 rad，交叠宽度 0.0008 rad。400x400 日面网格给出精确可见份额约 0.003，`min` 给出约 0.410，高估约 0.408。极端几何下 `min` 不能作为光压实验的定量依据。

半径与退化行为：SUN 是光源，不能作为遮挡体。未知天体必须用 `radii` 给出覆盖半径，覆盖半径必须为正的有限值。空遮挡体列表表示无遮挡，光照份额为 1。

阴影模型不含光行时、地球扁率与临边昏暗。SPICE 查询用 `J2000` 与 `abcorr=NONE`，太阳半径固定为 696000 km，地球按球体处理，临边昏暗与光谱差异未进入模型。

## 反向传播

`direction="backward"` 时从 `epoch` 向过去传播，`duration` 仍是正的时长幅值，轨迹终止于 `epoch - duration`。星历表按积分次序排列，时刻递减。

```python
past = Facade().orbit_propagation(
    initial_state=nominal.initial_state,
    epoch="2024-01-01T00:00:00",
    duration=3.0 * 86400.0,
    direction="backward",
)
```

## 输出判读

| 字段 | 含义 |
| --- | --- |
| `n_points` | 输出点个数 |
| `time_sec` | 相对起始时刻的秒数 |
| `times_jd_tdb` | 每点的 JD_TDB |
| `position_km` | (n, 3) 位置，km |
| `velocity_km_s` | (n, 3) 速度，km/s |
| `final_state` | 末态 `[x, y, z, vx, vy, vz]` |
| `direction` | 实际传播方向回显 |
| `output_step` | 输出间隔回显 |

画图、插值与下游交接都用 `time_sec` 配 `position_km`。要会合系轨迹就先用[坐标转换](/guide/coordinates.html)把星历转过去。

## 精度与采样

- 缺省积分容差是研究级的，适合动力学基准与短弧高精度复核。
- 长弧预报的误差来源是力模型与初始状态，不是采样间隔。先确认 `force_config` 与任务一致。
- `output_step` 只影响输出点数。要做频率分析，采样间隔要满足目标频段，不是越小越好。

## 失败处理

- `initial_state` 形状不对、`duration` 非正、`direction` 非法：请求校验或算法层直接报错。
- 传播过程中步长塌缩等确定性失败：`Facade` 边界抛 `OrbitError`，错误码 `PROPAGATION_FAILED`，`details` 带传播诊断字段与异常类型名。
- 内核缺失：报错列出缺失文件与查找目录。纯 CR3BP 的族生成不读内核。
- 扩展缺失：`RustExtensionUnavailableError`，执行 `make dev`。

下一步：[轨道保持](/guide/station-keeping.html)。
