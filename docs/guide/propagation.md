# 星历传播

`orbit_propagation` 用独立力模型外推一条状态，返回等间隔星历。设计响应的 `ephemeris` 是设计计算流程内的标称星历，`orbit_propagation` 用于独立复核、延长弧段与自定义力模型。

## 最小调用

```python
from e2m2e.api import PropagationRequest, orbit_propagation

result = orbit_propagation(
    PropagationRequest(
        initial_state=[7000.0, 0.0, 0.0, 0.0, 7.5, 0.0],
        epoch="2027-08-02T00:00:00",
        duration=6.0 * 3600.0,
        output_step=60.0,
    )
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
from e2m2e.api import (
    DesignOrbitRequest,
    PropagationRequest,
    design_orbit,
    orbit_propagation,
)

nominal = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "orbit_design",
            "shape": {
                "orbit_type": "halo",
                "collinear_point": 2,
                "amplitude": 30000.0,
            },
            "window": {
                "epoch": [2024, 1, 1, 0, 0, 0.0],
                "duration": 7.0 * 86400.0,
            },
        }
    )
).members[0].orbit

extended = orbit_propagation(
    PropagationRequest(
        initial_state=nominal.initial_state,
        epoch="2024-01-01T00:00:00",
        duration=14.0 * 86400.0,
        force_config=nominal.force_config,   # 同一套力模型
        output_step=600.0,
    )
)
```

要加球谐、光压或大气，在 `forces` 里追加或修改条目。配置 schema 是 `{"version": 1, "forces": [...]}`，每条为 `{name, type, enabled, params}`。可用类型见[参考层的力模型](/reference/api/e2m2e/algorithm/forces/index.html)。

光压实验可以在进程内直接查询单点加速度。`SolarRadiationPressure` 与 `EcomSolarRadiationPressure` 的 `compute_acceleration(et, state, observer)` 接受 SPICE et 与状态，返回 km/s^2。ECOM 的 `compute_acceleration` 需要含位置与速度的六维状态，轨道法向由二者导出。实验用的力模型配置可以带 `reference_irradiance_w_m2` 与 `ConicalShadowModel` 的自定义半径，单点查询与传播使用同一份力模型配置。

## 圆锥阴影合成

`ConicalShadowModel` 从航天器看太阳与遮挡体，按圆锥几何算每个遮挡体的单体光照份额，即该遮挡体下可见太阳光的比例，再合成多体阴影。

两体部分阴影且日面上不重叠时，合成份额取精确并集 `f1 + f2 - 1`。两体重叠或遮挡体多于两个时取 `min`。`min` 是光照份额的上界，会高估通量、低估遮挡深度，判据切换处合成份额会有跳变。

误差界按日面面积归一。两个完全落在日面内的小遮挡圆重叠时，`min` 与精确并集之差等于（较小遮挡面积减两圆交叠面积）除以日面面积。三个互不相交且完全落在日面内的小圆，差等于两个非最大遮挡面积之和除以日面面积。固定各遮挡面积时，互不相交使并集最大，这是 `min` 上界的最坏偏差。默认测试取 0.005 rad 日面角半径，遮挡体角半径 0.0012 rad 与 0.0009 rad，两体偏差约 0.019。三体取 0.0008 rad、0.0007 rad 与 0.0006 rad，偏差约 0.034。

地球与月球同时部分遮挡日面时，偏差可以很大。取日面角半径 0.00465 rad、地球 0.0166 rad、月球 0.0248 rad，两遮挡圆中心角距 0.0406 rad，交叠宽度 0.0008 rad。400x400 日面网格给出精确光照份额约 0.003，`min` 给出约 0.410，高估约 0.408。极端几何下 `min` 不能作为光压实验的定量依据。

半径与退化行为：SUN 是光源，不能作为遮挡体。未知天体必须用 `radii` 给出覆盖半径，覆盖半径必须为正的有限值。空遮挡体列表表示无遮挡，光照份额为 1。

阴影模型不含光行时、地球扁率与临边昏暗。SPICE 查询用 `J2000` 与 `abcorr=NONE`，太阳半径固定为 696000 km，地球按球体处理，临边昏暗与光谱差异未进入模型。

## 阴影边界与 STM 分段

圆锥阴影的通量在本影与半影边界连续。把遮挡圆与日圆的公切线作为边界，外切时光照份额为 1，内切时光照份额为 0。通量随到边界距离按 3/2 次幂变化，一阶导数按平方根规律变化并在边界处趋于零，二阶导数在边界处奇异，即导数呈平方根型非光滑。解析边界时刻测试用外公切线与内公切线求本影半宽与半影半宽，在固定轴向距离与横向匀速直线上验证进入与离开时刻的通量取值为 0 或 1。

包内实现不引入事件检测。`ForceModel.propagate` 的 `events` 参数会抛 `NotImplementedError`，间断点处理只覆盖 `LowThrust`。跨阴影边界的传播按积分器自身的步长上限推进，不重启积分。

STM 的使用约定是只在全部处于全光照或全阴影的弧段上积分。需要跨边界时，先用 `ConicalShadowModel.flux_factor` 扫描通量类别，再用解析几何或二分细化事件时刻，在事件处切段，逐段调用 `with_stm=True`，并按时间顺序左乘各段 STM。固定步长整段传播、测试侧事件检测与按事件分段积分三种策略的对比可以在测试 `test_stm_segmentation_across_shadow_boundaries` 中重新运行。该测试取半径 6778 km 的圆轨道与面质比 1000 m^2/kg 的算例，弧段约 2300 s，四个边界处的通量依次为 1、0、0、1。固定步长整段传播的输出网格只含两端时刻，由积分器按自身步长跨越边界。整段 STM 有限，与分段结果的相对差约 6e-6，低于测试声明的 1e-4 阈值。分段仍然是推荐用法，因为它不依赖跨边界的差分雅可比。

步长上限按传播入口区分。6D 与 7D 编译传播 `propagate_compiled` 与 `propagate_compiled_lowthrust` 没有 `max_step` 参数，自适应步长上限是 `h_init`，即 `initial_step` 或按轨道周期估计的首步。`ForceModel.max_step` 对这两条路径不起作用，只对 STM 与 IAS15 路径生效。需要显式控制 6D 步长时给 `initial_step`，或改用 STM 与 IAS15 路径。

双遮挡的时域算例取 #983 的角几何，日面角半径 0.00465 rad，地球 0.0166 rad，月球 0.0248 rad，中心偏移 +0.0166 rad 与 -0.0240 rad。航天器沿横向以 1 km/s 直线穿越，地球与月球同时部分遮挡日面的区间约为 -269.8 s 到 381.9 s，时长约 651.7 s。该算例是合成几何，不对应具体任务轨道。

## 地球反照、红外与热再辐射

地月任务是否需要把地球反照、地球红外与航天器热再辐射加入传播力模型，本节按量级判断。模型说明与可复算脚本是 `scripts/research_earth_radiation.py`，运行 `--table` 得到本节全部数值。当前包内实现的 `ForceModel` 没有姿态、面元、光学系数与热参数，以下结论是保真度边界，不是拒绝提供该能力。

### 模型

地球视为半径 `R_E` 的 Lambert 球，Bond albedo `A_B` 与出射长波辐射 `OLR` 全球均匀。太阳辐照度 `S`，地心距 `d`，日地航天器相位角 `alpha`。反照辐照度为

```text
E_alb(alpha) = (2/3) A_B S (R_E / d)^2 f(alpha)
f(alpha) = [sin(alpha) + (pi - alpha) cos(alpha)] / pi
```

红外辐照度为

```text
E_IR(d) = OLR (R_E / d)^2
```

两式都按炮弹光压模型（把航天器当作球面）用标量 `C_r` 换成加速度 `a = (E / c) C_r (A / m)`。同一 `C_r` 且太阳距离约 1 AU 时，地球辐射与直接光压之比等于 `(E_alb + E_IR) / S`，与面质比和 `C_r` 无关。圆轨道平均相位因子在太阳位于轨道面内时为 `4 / pi^2 = 0.4053`，太阳沿轨道法向时为 `1 / pi = 0.3183`。全相位 `alpha = 0` 是上界。

常数取 `S = 1367 W/m^2`，`R_E = 6378.137 km`，`A_B = 0.294`，`OLR = 239.6 W/m^2`，`C_r = 1.5`。Bond albedo 与 OLR 是研究常数，不写入包内实现的常数表。

### 量级

全相位 `alpha = 0` 的通量与等效加速度如下，加速度列取面质比 `0.01` 与 `0.1 m^2/kg`。

| 场景 | 地心距 km | E_alb(0) W/m^2 | E_IR W/m^2 | 合计 W/m^2 | 合计/S | a_ER (0.01) m/s^2 | a_ER (0.1) m/s^2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| LEO 400 km | 6778.137 | 237.2420 | 212.1553 | 449.3973 | 0.3287 | 2.2485e-08 | 2.2485e-07 |
| LEO 800 km | 7178.137 | 211.5382 | 189.1695 | 400.7076 | 0.2931 | 2.0049e-08 | 2.0049e-07 |
| GEO | 42164.137 | 6.1309 | 5.4826 | 11.6135 | 0.008496 | 5.8108e-10 | 5.8108e-09 |
| DRO 地心 300000 km | 300000.000 | 0.1211 | 0.1083 | 0.2294 | 0.0001678 | 1.1478e-11 | 1.1478e-10 |
| DRO 地心 400000 km | 400000.000 | 0.0681 | 0.0609 | 0.1290 | 9.44e-05 | 6.4566e-12 | 6.4566e-11 |

轨道平均取太阳在轨道面内，相位因子 `0.4053`。LEO 400 km 合计约 `308.3 W/m^2`，为太阳常数的 `22.55%`，加速度 `1.5426e-8` 至 `1.5426e-7 m/s^2`。LEO 800 km 为 `20.11%`。GEO 为 `0.583%`。DRO 地心 300000 km 与 400000 km 分别为 `1.15e-4` 与 `6.47e-5`。全相位值是上界，轨道平均更接近实际。

下表把地球辐射与同场景的其他加速度放在一起，单位 `m/s^2`，括号内是面质比 `0.01` 至 `0.1 m^2/kg`。

| 场景与项目 | 加速度 |
| --- | --- |
| LEO 400 km 地球 J2 | 1.2475e-02 |
| LEO 400 km 太阳潮汐 | 2.6869e-07 至 5.3737e-07 |
| LEO 400 km 直接光压 | 6.8397e-08 至 6.8397e-07 |
| LEO 400 km 地球辐射，轨道平均 | 1.5426e-08 至 1.5426e-07 |
| DRO 月心 70000 km 月球 J2 | 1.8789e-10 |
| DRO 月心 70000 km 太阳潮汐 | 2.7748e-06 至 5.5496e-06 |
| DRO 月心 70000 km 直接光压 | 6.8397e-08 至 6.8397e-07 |
| DRO 地心 300000 km 地球辐射 | 1.1478e-11 至 1.1478e-10 |
| DRO 地心 400000 km 地球辐射 | 6.4566e-12 至 6.4566e-11 |

地月距离处地球反照与红外合计为太阳常数的 `1e-4` 量级，比直接光压低约 4 个量级。5 个量级需要约 `1e6 km` 的地心距，超出地月距离。DRO 月心 70000 km 处地球辐射低于太阳潮汐，与月球 J2 同量级或更低。近地场景是例外，LEO 400 km 轨道平均地球辐射为直接光压的 `22.55%`，是厘米级精密定轨的一阶项。

### 热再辐射

热再辐射与地心距和面质比无关，量级式为

```text
a_th / a_srp = (8/3) (alpha_s / C_r) (DeltaT / T0) eta
```

`alpha_s` 是太阳吸收率，`eta` 是含表面投影与姿态不对称的抵消因子。纯 `cos(theta)` 温度分布的球面在半球积分后只有 `1/3` 的表面投影保留，取 `eta = 1/3`。双面薄板前后表面各为 `T0 + DeltaT` 与 `T0 - DeltaT` 时取 `eta = 1`。真实航天器由多个面元、帆板与散热面组成，`eta` 与 `DeltaT` 都随任务而定，量级评估取 `0.3` 至 `1`。

| alpha_s | C_r | DeltaT/T0 | eta | a_th/a_srp | a_th (0.01) m/s^2 | a_th (0.1) m/s^2 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.30 | 1.50 | 0.10 | 0.50 | 2.67% | 1.8239e-09 | 1.8239e-08 |
| 0.30 | 1.50 | 0.20 | 0.50 | 5.33% | 3.6479e-09 | 3.6479e-08 |
| 0.50 | 1.50 | 0.20 | 0.50 | 8.89% | 6.0798e-09 | 6.0798e-08 |
| 0.45 | 1.50 | 0.25 | 0.50 | 10% | 6.8397e-09 | 6.8397e-08 |

典型标度是直接光压的 `2%` 至 `10%`。地月距离处热再辐射为 `1.82e-9` 至 `6.84e-8 m/s^2`，高于月球 J2，低于直接光压。集总热模型的相位滞后为 `phi = arctan(omega tau)`，温度时间常数为 `tau = C_A / (4 eps sigma T0^3)`，面热容 `C_A = rho c_p d`。真实航天器有多个时间常数，简单集总模型只给量级。

### 未建模项

- 地球有限圆盘与反照方向。Lambert 球只给通量量级，不给严格方向。
- CERES 局部反照率与 OLR 地图。局部反照率约 `0.1` 至 `0.8`，局部 OLR 约 `150` 至 `350 W/m^2`。
- 临边昏暗、云的各向异性、海洋镜面反射、地球扁率与大气。
- 可见光与红外分开的 `C_r`。当前仓库只有一个标量 `C_r`。
- 航天器姿态时间线、面元法向、太阳吸收率、红外发射率、热惯性、层厚、散热面面积与温度分布。
- 月球自身的红外与反照。近月低轨时它比地球辐射更重要。

### 纳入判定

本轮不把反照、红外或热再辐射加入包内实现的 `ForceModel`。

第一，地月目标场景不满足量级判据。DRO 月心 70000 km、地球距离 300000 至 400000 km 处，地球辐射为直接光压的 `6.5e-5` 至 `1.68e-4`，低于月球 J2 与太阳潮汐。公里级设计与站保精度、30 天弧长下可以忽略。

第二，热再辐射虽然大于地球辐射，仍低于直接光压系数的不确定度。当前 `C_r` 与 ECOM 的 `dyb` 系数不确定度通常有数十个百分点，加一个 `2%` 至 `10%` 的热项不能改善误差预算。

第三，完整实现不满足姿态接口判据。当前 `ForceModel` 与 `CompiledForce` 没有姿态、面元法向、光学系数或热参数，`ForceModel.propagate` 只接收六维状态。反照的定向反射、面元吸收与热再辐射都需要姿态时间线与材料参数。能放进现有标量接口的只有球对称炮弹光压模型形式的地球辐射等效模型，它无法表达本节的姿态与材料依赖。平面 HJB 的 `EphemerisPlanar` 在独立研究仓库 e2m2e-hjb 中，本节不扩展到该路径。

近地轨道可以单独评估。LEO 400 km 地球辐射为直接光压的 `22.55%`（轨道平均）至 `32.87%`（全相位），是厘米级精密定轨的一阶项。需要时可另开任务，先实现不需要姿态的炮弹光压模型形式的地球辐射模型，参数为面积、质量、可见光与红外反射系数、Bond albedo、OLR、地球半径与可选阴影。

复议触发条件如下。

- 近地厘米级精密定轨或多日弧长预报成为明确任务，纳入炮弹光压模型形式的地球辐射。
- 直接光压的 `C_r` 或 ECOM 系数标定到 `1%` 以下，且太阳常数的取值统一到 1361 或 1367。
- 姿态与面板接口、表面光学系数与热参数模型实现（#958、#979），使热再辐射的增量成本可接受。
- 出现面质比大于 `0.1 m^2/kg`、姿态受控、热设计已知、要求 30 天米级或 `1e-9 m/s^2` 精度的地月任务。
- 有 LAGEOS、GPS、DORIS 或 Galileo 级别的结果性对照数据，且已建立定义级 oracle。
- 近月低轨成为目标。月球自身红外与反照在 100 km 高度约为直接光压的 `27%`，应另开月球辐射项评估，不能只补地球项。

## 反向传播

`direction="backward"` 时从 `epoch` 向过去传播，`duration` 仍是正的时长幅值，轨迹终止于 `epoch - duration`。星历表按积分次序排列，时刻递减。

```python
past = orbit_propagation(
    PropagationRequest(
        initial_state=nominal.initial_state,
        epoch="2024-01-01T00:00:00",
        duration=3.0 * 86400.0,
        direction="backward",
    )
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

画图、插值与下游交接都用 `time_sec` 配 `position_km`。要会合系轨迹就先用[坐标转换](/guide/coordinates.html)转换星历。

## 精度与采样

- 缺省积分容差是研究级的，适合动力学基准与短弧高精度复核。
- 长弧预报的误差来源是力模型与初始状态，不是采样间隔。先确认 `force_config` 与任务一致。
- `output_step` 只影响输出点数。要做频率分析，采样间隔要满足目标频段，不是越小越好。

## 失败处理

- `initial_state` 形状不对、`duration` 非正、`direction` 非法：请求校验或算法层直接报错。
- 传播过程中步长塌缩等确定性失败：`orbit_propagation` 边界抛 `OrbitError`，错误码 `PROPAGATION_FAILED`，`details` 带传播诊断字段与异常类型名。
- 内核缺失：报错列出缺失文件与查找目录。
- 扩展缺失：`RustExtensionUnavailableError`，执行 `make dev`。

下一步：[轨道保持](/guide/station-keeping.html)。
