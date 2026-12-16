"""任务轨道设计（design_orbit）请求/响应模型与条件值域表。"""

from __future__ import annotations

import math
import warnings
from collections.abc import Mapping
from types import MappingProxyType
from typing import Annotated, Any, Literal

from pydantic import Field, model_validator

from e2m2e.data.constants import Datum
from e2m2e.data.templates import (
    EARTH_ORBIT_CLASS_BY_TYPE,
    EARTH_ORBIT_MIN_PERIGEE_ALTITUDE_KM,
    HEO_ECCENTRICITY_GATE,
    LEO_APOGEE_ALTITUDE_MAX_KM,
    ORBIT_CLASS_ALTITUDE_TOL_KM,
    RO_RESONANCE_DIRECTIONS,
    RO_SUPPORTED_RESONANCES,
    SEGMENTED_CORRECTION_ORBIT_TYPES,
    earth_orbit_class,
    ro_supported_text,
)

from .ranges import NumericRange, _range_map, _with_global_amplitude_out
from .shared import ResultResponse, _ApiModel

__all__ = [
    "DesignWindow",
    "OrbitDesignAdvanced",
    "OrbitDesignTaskRequest",
    "OrbitShape",
    "AxialOrbitShape",
    "DirectProgradeOrbitShape",
    "DroOrbitShape",
    "EarthOrbitShape",
    "EllipticalLunarFrozenOrbitShape",
    "HaloOrbitShape",
    "LissajousOrbitShape",
    "LowLunarOrbitShape",
    "LyapunovOrbitShape",
    "NrhoOrbitShape",
    "ResonantOrbitShape",
    "TriangularLissajousOrbitShape",
    "TriangularPeriodicOrbitShape",
    "VerticalOrbitShape",
]

_GLOBAL_AMPLITUDE_OUT_RANGES = _with_global_amplitude_out(_range_map())
#: dro 与 direct_prograde_orbit 的轨道设计振幅包络分别标定：dro 的 200000 km
#: 上界来自 150000 到 200000 km、5000 km 步长的标定。175000 km 到
#: 200000 km 的一年星历有界，150000 km 到 170000 km 属于逃逸带，其中
#: 160000 km 的长期传播失败直接抛 DesignNotConvergedError，其余点返回
#: DIVERGED 并发长期有界性告警。150000 km 以下未逐点复核。direct_prograde_orbit 的
#: 27000 km 上界是 segmented 星历修正全流程实测到的最高振幅（#841）：
#: 默认两圈 14.32 天 169 秒收敛，27500 km 成员在同样两圈下分段打靶
#: 不收敛（残差 2.87e1 km）。CR3BP 族行走可走到 27752 km 的折叠极值，
#: 设计侧不声明到那里。族生成侧另有独立包络。
_DRO_RANGES = _with_global_amplitude_out(_range_map(amplitude=NumericRange(1737.0, 200000.0)))
_DIRECT_PROGRADE_ORBIT_RANGES = _with_global_amplitude_out(
    _range_map(amplitude=NumericRange(1737.0, 27000.0))
)
#: 低月轨振幅包络（经 #874 修订注补充标定），振幅取一个
#: 周期内距月心距离最小与最大的均值。上界 11400 km 取顺行与逆行可达窗口
#: 的交集：顺行 CR3BP 行走在 11886 km 处最大月心距 0.03099 DU 仍判低月轨，
#: 但逆行 DRO 基线在 11449.7 km 判 low_retrograde、12420.3 km 判
#: distant_retrograde，设计流程不按月心距过滤，上界须落在逆行仍判低月轨的
#: 11449.7 km 以下，取保守圆整值 11400 km。下界 5500 km 由逆行 DRO 的星历
#: 修正可达域决定：10 天弧上 5400 km 的位置残差 0.48 km 不收敛，5450 km
#: 起收敛。顺行 direct_prograde_orbit 能走到更低与更高振幅，包络取两方向的交集。
_LOW_LUNAR_ORBIT_RANGES = _with_global_amplitude_out(
    _range_map(amplitude=NumericRange(5500.0, 11400.0))
)
_SHORT_PERIOD_ORBIT_RANGES = _with_global_amplitude_out(
    _range_map(amplitude=NumericRange(1737.0, 200000.0))
)
_LONG_PERIOD_ORBIT_RANGES = _with_global_amplitude_out(
    _range_map(amplitude=NumericRange(1000.0, 110000.0))
)
#: resonant_orbit（共振轨道）：支持的比值分布在不同偏心族与方向上，不能再用全比例
#: 交集表达共同可达域。振幅包络取内共振五个锚点、顺行外共振 1:2 与
#: 逆行 2:1 实测振幅的并集并留余量，设计时若指定振幅而族行走无法命中
#: 则诚实报错。resonance_p/q 为包围盒粗筛，合法三元组
#: （RO_SUPPORTED_RESONANCES）由校验器裁决。
_RO_RANGES = _with_global_amplitude_out(
    _range_map(
        amplitude=NumericRange(145000.0, 700000.0),
        resonance_p=NumericRange(1, 4),
        resonance_q=NumericRange(1, 3),
    )
)
_HORSESHOE_RANGES = _with_global_amplitude_out(
    _range_map(amplitude=NumericRange(50000.0, 110000.0))
)

#: L4/L5 三频李萨如的面内振幅包络，l4 与 l5 分开声明。边界
#: 来自 scripts/calibrate_triangular_design_envelope.py 的星历修正收敛域
#: 扫描：请求缺省参数（l4/l5 的 duration 缺省一年）、amplitude_out 固定
#: 6000 km、缺省相位与历元，1000 到 100000 km 逐级粗扫。l4 在 100000 km
#: 仍收敛，上界取字段级上限本身。l5 在 100000 km 修正收敛后长期传播
#: 步长塌缩（INTEGRATION_FAILED），98000 km 仍收敛，上界取 95000 km 的
#: 保守圆整值。下界开区间与字段级 gt=0 一致。非缺省时长或更大面外
#: 振幅不在该扫描范围内。
_TRIANGULAR_L4_RANGES = _with_global_amplitude_out(
    _range_map(amplitude_in=NumericRange(0.0, 100000.0, minimum_inclusive=False))
)
_TRIANGULAR_L5_RANGES = _with_global_amplitude_out(
    _range_map(amplitude_in=NumericRange(0.0, 95000.0, minimum_inclusive=False))
)

#: 近地三类的设计包络。三个字段独立给出，远地点
#: 高度、近地点高度与高椭圆判据由校验器按根数组合强制。半长轴单位为
#: km，偏心率无量纲，倾角单位为度。低地与中地的偏心率上界取高椭圆
#: 判据 0.25，不含 0.25。高椭圆的下界含 0.25。MEO 的半长轴下限由近地点
#: 200 km 与远地点 2000 km 两个约束同时取等号确定，HEO 的下限由近地点 200 km
#: 与高椭圆判据 0.25 共同确定。两者都只有偏心率落在很窄的联合可行带内才能
#: 取到，三个独立窗口不能任意组合。
_EARTH_RADIUS_KM = float(Datum.WGS84.earth_radius_km)


def _strict_grid_ceiling(value: float) -> float:
    """取严格大于 value 的最小 0.001 km 网格值。

    MEO 的半长轴下确界由近地点与远地点约束同时取等号确定，HEO 由近地点
    与高椭圆判据共同确定，按该值构造的请求会被组合校验拒绝。这里向上取
    一个网格步，保证公开下限本身可达。
    """
    return (math.floor(value * 1000.0 + 1e-6) + 1) / 1000.0


_MEO_SMA_MIN_KM = _strict_grid_ceiling(
    _EARTH_RADIUS_KM + 0.5 * (EARTH_ORBIT_MIN_PERIGEE_ALTITUDE_KM + LEO_APOGEE_ALTITUDE_MAX_KM)
)
_HEO_SMA_MIN_KM = _strict_grid_ceiling(
    (_EARTH_RADIUS_KM + EARTH_ORBIT_MIN_PERIGEE_ALTITUDE_KM) / (1.0 - HEO_ECCENTRICITY_GATE)
)

# 与 _strict_grid_ceiling 的 0.001 km 网格对齐，避免浮点加法尾差改变公开边界。
_LEO_SMA_MIN_KM = round(_EARTH_RADIUS_KM + EARTH_ORBIT_MIN_PERIGEE_ALTITUDE_KM, 3)
_LEO_SMA_MAX_KM = round(_EARTH_RADIUS_KM + LEO_APOGEE_ALTITUDE_MAX_KM, 3)

_LEO_RANGES = _range_map(
    semi_major_axis=NumericRange(_LEO_SMA_MIN_KM, _LEO_SMA_MAX_KM),
    eccentricity=NumericRange(0.0, HEO_ECCENTRICITY_GATE, maximum_inclusive=False),
    inclination=NumericRange(0.0, 180.0),
)
_MEO_RANGES = _range_map(
    semi_major_axis=NumericRange(_MEO_SMA_MIN_KM, 50000.0),
    eccentricity=NumericRange(0.0, HEO_ECCENTRICITY_GATE, maximum_inclusive=False),
    inclination=NumericRange(0.0, 180.0),
)
_HEO_RANGES = _range_map(
    semi_major_axis=NumericRange(_HEO_SMA_MIN_KM, 50000.0),
    eccentricity=NumericRange(HEO_ECCENTRICITY_GATE, 0.85),
    inclination=NumericRange(0.0, 180.0),
)

_EARTH_ORBIT_DEFAULTS: Mapping[str, Mapping[str, float]] = MappingProxyType(
    {
        "low_earth_orbit": MappingProxyType(
            {"semi_major_axis": 6878.137, "eccentricity": 0.0, "inclination": 97.4017}
        ),
        "medium_earth_orbit": MappingProxyType(
            {"semi_major_axis": 26560.0, "eccentricity": 0.0, "inclination": 55.0}
        ),
        "highly_elliptical_orbit": MappingProxyType(
            {
                "semi_major_axis": 26610.0,
                "eccentricity": 0.74,
                "inclination": 63.4349,
                "argument_of_perigee": 270.0,
            }
        ),
    }
)
_EARTH_ORBIT_TYPES = frozenset(_EARTH_ORBIT_DEFAULTS)

#: Vertical（垂直 Lyapunov 族）振幅包络：族参数 vz0 增长时面外振幅单调
#: 增到折叠点后折返（L2 折叠点约 98 000 km，L1 在 80 000 km 处族行走
#: 不可达），包络取 60 000 km 的保守截断。该段内 z=0 面穿越仍由法向
#: 速度主导，分类器稳定给出 vertical_l*。0 不在域内。下界声明为可设计
#: 终点而非可达终点，实际可达下限是起链种子振幅（地月 L1 约 340 km、
#: L2 约 430 km），低于它的目标由算法层显式报错。
_VERTICAL_RANGES = _with_global_amplitude_out(
    _range_map(amplitude=NumericRange(-60000.0, 60000.0, excluded_values=(0.0,)))
)

_ORBIT_TYPE_RANGES: Mapping[str, Mapping[str, NumericRange]] = MappingProxyType(
    {
        "dro": _DRO_RANGES,
        "direct_prograde_orbit": _DIRECT_PROGRADE_ORBIT_RANGES,
        "low_lunar_orbit": _LOW_LUNAR_ORBIT_RANGES,
        "nrho": _with_global_amplitude_out(
            _range_map(perilune_height=NumericRange(100.0, 40000.0))
        ),
        "resonant_orbit": _RO_RANGES,
        "l4": _TRIANGULAR_L4_RANGES,
        "l5": _TRIANGULAR_L5_RANGES,
        "axial": _with_global_amplitude_out(_range_map(amplitude=NumericRange(-60000.0, 60000.0))),
        "vertical": _VERTICAL_RANGES,
        "lyapunov": _with_global_amplitude_out(_range_map(amplitude=NumericRange(5000.0, 60000.0))),
        "l4_short_period_orbit": _SHORT_PERIOD_ORBIT_RANGES,
        "l5_short_period_orbit": _SHORT_PERIOD_ORBIT_RANGES,
        "l4_long_period_orbit": _LONG_PERIOD_ORBIT_RANGES,
        "l5_long_period_orbit": _LONG_PERIOD_ORBIT_RANGES,
        "l4_horseshoe": _HORSESHOE_RANGES,
        "l5_horseshoe": _HORSESHOE_RANGES,
        "elliptical_lunar_frozen_orbit": _GLOBAL_AMPLITUDE_OUT_RANGES,
        "low_earth_orbit": _LEO_RANGES,
        "medium_earth_orbit": _MEO_RANGES,
        "highly_elliptical_orbit": _HEO_RANGES,
    }
)

_ORBIT_TYPE_VALUES: tuple[str, ...] = (
    "dro",
    "direct_prograde_orbit",
    "low_lunar_orbit",
    "nrho",
    "halo",
    "lyapunov",
    "lissajous",
    "l4",
    "l5",
    "axial",
    "vertical",
    "resonant_orbit",
    "l4_short_period_orbit",
    "l5_short_period_orbit",
    "l4_long_period_orbit",
    "l5_long_period_orbit",
    "l4_horseshoe",
    "l5_horseshoe",
    "elliptical_lunar_frozen_orbit",
    "low_earth_orbit",
    "medium_earth_orbit",
    "highly_elliptical_orbit",
)

_ORBIT_TYPE_VALUES_TEXT = "/".join(_ORBIT_TYPE_VALUES)

#: L3 Lyapunov 设计域。固定 x_0 延拓在 L3 上扫到 500000 km
#: 仍未失效，公开上界取 95000 km 的保守圆整值。下界沿用设计侧最小振幅
#: 5000 km，默认振幅 10000 km 落在区间内。L1/L2 的区间为 5000 到 60000 km。
_LYAPUNOV_L3_RANGES = _with_global_amplitude_out(
    _range_map(amplitude=NumericRange(5000.0, 95000.0))
)

_LISSAJOUS_L1_L2_RANGES = _range_map(
    amplitude_in=NumericRange(0.0, 7600.0, minimum_inclusive=False),
    amplitude_out=NumericRange(0.0, 7600.0, minimum_inclusive=False),
)
_LISSAJOUS_L3_RANGES = _range_map(
    amplitude_in=NumericRange(0.0, 100000.0, minimum_inclusive=False),
    amplitude_out=NumericRange(0.0, 100000.0, minimum_inclusive=False),
)

#: design_orbit 条件字段的单位（与范围表放在同一个模块，未列出的字段为无量纲或计数值）。
_DESIGN_ORBIT_FIELD_UNITS: Mapping[str, str] = MappingProxyType(
    {
        "amplitude": "km",
        "amplitude_in": "km",
        "amplitude_out": "km",
        "perilune_height": "km",
        "semi_major_axis": "km",
        "inclination": "deg",
        "right_ascension_of_ascending_node": "deg",
        "argument_of_perigee": "deg",
        "true_anomaly": "deg",
    }
)


class DesignWindow(_ApiModel):
    """设计任务的公共时间窗口与采样设置。"""

    epoch: Any = Field(
        default=(2024, 1, 1, 0, 0, 0.0),
        description="起始历元：[年,月,日,时,分,秒] 或 ISO 字符串",
    )
    duration: float | None = Field(
        default=None,
        gt=0.0,
        description=(
            "传播时长（秒）。单轨设计中 None 按轨道族填默认，近地三类默认 86400 秒，"
            "elliptical_lunar_frozen_orbit 默认 60 天，lyapunov 的 L3 默认约一个周期，"
            "其余族默认一年，direct_prograde_orbit 与顺行低月轨按修正后的单圈周期取两圈。"
            "族延拓中 None 表示每个成员按其一个参考周期修正，给定值时全部成员共用该时长"
        ),
    )
    output_step: float = Field(
        default=3600.0,
        gt=0.0,
        description="星历输出间隔（秒），缺省 3600",
    )


class OrbitDesignAdvanced(_ApiModel):
    """设计任务共用的摄动、力模型阶次与星历修正设置。"""

    perturbation: dict[str, int] | None = Field(
        default=None,
        description=(
            "摄动开关字典：sun_body、planets、earth_nonspherical、moon_nonspherical、"
            "solar_radiation、atmosphere、relativity、tide、coupling，取值为整数。"
            "None 取设计流程默认值，其中 solar_radiation=1（炮弹光压）、coupling=0"
        ),
    )
    dyb: list[float] | None = Field(
        default=None,
        min_length=9,
        max_length=9,
        description=(
            "DYB 面质比系数，长度恰为 9。dyb[0] 为等效面质比（m^2/kg），"
            "炮弹光压与大气阻力共用。缺省等效面质比 0.01"
        ),
    )
    earth_degree: int = Field(
        default=10,
        ge=2,
        le=120,
        description="地球非球形引力位的阶次数（degree=order），缺省 10",
    )
    moon_degree: int = Field(
        default=10,
        ge=2,
        le=120,
        description="月球非球形引力位的阶次数（degree=order），缺省 10",
    )
    correction_method: str = Field(
        default="two_level",
        description=(
            "星历修正方法：standard/two_level/segmented。未显式指定时按族分派默认"
            "（halo/nrho/direct_prograde_orbit/lyapunov 与顺行低月轨对应 segmented，"
            "其余 CR3BP 族对应 two_level）。显式传入与族冲突的值时告警并改写"
        ),
    )
    correction_revolutions: int = Field(
        default=1,
        ge=1,
        description="星历修正覆盖的周期圈数，缺省 1",
    )


_AMPLITUDE_DESCRIPTION = (
    "振幅（km），带符号规则随族不同：dro、direct_prograde_orbit 与低月轨"
    "为一个周期内距月心距离最小与最大值的均值。halo 为参考状态 z 坐标，"
    "正为北族、负为南族。axial 与 vertical 为一个周期内 |z| 的最大值。"
    "lyapunov 为 max|y|。resonant_orbit 为距地心距离最小与最大值的均值。"
    "三角点周期族为距 L4/L5 径向距离最小与最大值的均值"
)


class _OrbitShapeBase(_ApiModel):
    """单轨形状请求基类。各族子模型只声明本族适用的字段。"""

    orbit_type: str = Field(description="轨道族或设计类型")


class _AmplitudeOrbitShape(_OrbitShapeBase):
    amplitude: float | None = Field(
        default=None,
        ge=-110000.0,
        le=700000.0,
        description=_AMPLITUDE_DESCRIPTION,
    )
    phase: float | None = Field(
        default=None,
        ge=0.0,
        le=1.0,
        description="初始相位（周期份额 0~1）",
    )


class _CollinearAmplitudeOrbitShape(_AmplitudeOrbitShape):
    collinear_point: int | None = Field(
        default=None,
        ge=1,
        le=3,
        description="共线平动点编号：1=L1，2=L2，3=L3，缺省按族填默认",
    )


class DroOrbitShape(_AmplitudeOrbitShape):
    """DRO 单轨形状参数。"""

    orbit_type: Literal["dro"] = Field(default="dro", description="轨道类型：远距逆行轨道")


class DirectProgradeOrbitShape(_AmplitudeOrbitShape):
    """direct_prograde_orbit 单轨形状参数。"""

    orbit_type: Literal["direct_prograde_orbit"] = Field(
        default="direct_prograde_orbit", description="轨道类型：月心顺行周期轨道"
    )


class LowLunarOrbitShape(_AmplitudeOrbitShape):
    """低月轨单轨形状参数。"""

    orbit_type: Literal["low_lunar_orbit"] = Field(
        default="low_lunar_orbit", description="轨道类型：低月轨"
    )
    direction: str | None = Field(
        default=None,
        description="方向：prograde/retrograde，缺省 prograde",
    )


class HaloOrbitShape(_CollinearAmplitudeOrbitShape):
    """Halo 单轨形状参数。"""

    orbit_type: Literal["halo"] = Field(default="halo", description="轨道类型：Halo")


class NrhoOrbitShape(_OrbitShapeBase):
    """NRHO 单轨形状参数。"""

    orbit_type: Literal["nrho"] = Field(default="nrho", description="轨道类型：近直线 Halo")
    collinear_point: int | None = Field(
        default=None, ge=1, le=3, description="共线平动点编号：1=L1，2=L2，缺省 2"
    )
    north_south: int | None = Field(
        default=None, ge=1, le=2, description="面外取向：1 为北族，2 为南族，缺省 2"
    )
    perilune_height: float | None = Field(
        default=None,
        gt=0.0,
        le=40000.0,
        description="近月点高度（km），以月球平均半径起算",
    )
    phase: float | None = Field(
        default=None, ge=0.0, le=1.0, description="初始相位（周期份额 0~1）"
    )


class LyapunovOrbitShape(_CollinearAmplitudeOrbitShape):
    """Lyapunov 单轨形状参数。"""

    orbit_type: Literal["lyapunov"] = Field(default="lyapunov", description="轨道类型：Lyapunov")


class LissajousOrbitShape(_OrbitShapeBase):
    """共线点 Lissajous 单轨形状参数。"""

    orbit_type: Literal["lissajous"] = Field(
        default="lissajous", description="轨道类型：共线点 Lissajous"
    )
    collinear_point: int | None = Field(
        default=None, ge=1, le=3, description="共线平动点编号：1=L1，2=L2，3=L3，缺省 2"
    )
    amplitude_in: float | None = Field(
        default=None, gt=0.0, le=100000.0, description="面内振幅（km）"
    )
    amplitude_out: float | None = Field(
        default=None, gt=0.0, le=100000.0, description="面外振幅（km）"
    )
    phase_in: float | None = Field(
        default=None, ge=0.0, le=1.0, description="面内初始相位（0~1 映射到 0~2 pi）"
    )
    phase_out: float | None = Field(
        default=None, ge=0.0, le=1.0, description="面外初始相位（0~1 映射到 0~2 pi）"
    )


class TriangularLissajousOrbitShape(_OrbitShapeBase):
    """L4/L5 三频李萨如单轨形状参数。"""

    orbit_type: Literal["l4", "l5"] = Field(description="轨道类型：L4 或 L5 三频李萨如")
    amplitude_in: float | None = Field(
        default=None,
        gt=0.0,
        le=100000.0,
        description="面内振幅（km），均分给短周期与长周期两个模态",
    )
    amplitude_out: float | None = Field(
        default=None, gt=0.0, le=100000.0, description="垂直模态振幅（km）"
    )
    phase_in: float | None = Field(default=None, ge=0.0, le=1.0, description="面内初始相位（0~1）")
    phase_out: float | None = Field(default=None, ge=0.0, le=1.0, description="面外初始相位（0~1）")


class AxialOrbitShape(_CollinearAmplitudeOrbitShape):
    """Axial 单轨形状参数。"""

    orbit_type: Literal["axial"] = Field(default="axial", description="轨道类型：Axial")


class VerticalOrbitShape(_CollinearAmplitudeOrbitShape):
    """Vertical 单轨形状参数。"""

    orbit_type: Literal["vertical"] = Field(default="vertical", description="轨道类型：Vertical")


class TriangularPeriodicOrbitShape(_AmplitudeOrbitShape):
    """三角点短周期、长周期与马蹄周期轨道单轨形状参数。"""

    orbit_type: Literal[
        "l4_short_period_orbit",
        "l5_short_period_orbit",
        "l4_long_period_orbit",
        "l5_long_period_orbit",
        "l4_horseshoe",
        "l5_horseshoe",
    ] = Field(description="轨道类型：L4/L5 短周期、长周期或马蹄轨道")


class ResonantOrbitShape(_AmplitudeOrbitShape):
    """恒星共振轨道单轨形状参数。"""

    orbit_type: Literal["resonant_orbit"] = Field(
        default="resonant_orbit", description="轨道类型：恒星共振轨道"
    )
    resonance_p: int | None = Field(
        default=None, ge=1, description="共振比卫星侧整数，p:q = 卫星:月球惯性圈数绝对值比"
    )
    resonance_q: int | None = Field(default=None, ge=1, description="共振比月球侧整数")
    resonance_direction: str | None = Field(
        default=None, description="共振方向：prograde/retrograde，缺省 prograde"
    )


class EllipticalLunarFrozenOrbitShape(_OrbitShapeBase):
    """椭圆冻结轨道单轨形状参数。"""

    orbit_type: Literal["elliptical_lunar_frozen_orbit"] = Field(
        default="elliptical_lunar_frozen_orbit", description="轨道类型：椭圆冻结轨道"
    )
    semi_major_axis: float | None = Field(default=None, gt=0.0, description="半长轴（km）")
    inclination: float | None = Field(default=None, ge=0.0, le=180.0, description="倾角（度）")
    arg_of_pericenter: float | None = Field(
        default=None, ge=0.0, lt=360.0, description="近月点幅角（度），缺省 270"
    )
    perilune_height: float | None = Field(
        default=None, gt=0.0, le=40000.0, description="近月点高度（km）"
    )


class EarthOrbitShape(_OrbitShapeBase):
    """近地三类单轨形状参数。"""

    orbit_type: Literal["low_earth_orbit", "medium_earth_orbit", "highly_elliptical_orbit"] = Field(
        description="轨道类型：低地、中地或高椭圆轨道"
    )
    semi_major_axis: float | None = Field(default=None, gt=0.0, description="半长轴（km）")
    eccentricity: float | None = Field(default=None, ge=0.0, lt=1.0, description="偏心率")
    inclination: float | None = Field(default=None, ge=0.0, le=180.0, description="倾角（度）")
    right_ascension_of_ascending_node: float | None = Field(
        default=None, ge=0.0, lt=360.0, description="升交点赤经（度），缺省 0"
    )
    argument_of_perigee: float | None = Field(
        default=None, ge=0.0, lt=360.0, description="近地点幅角（度），缺省 0"
    )
    true_anomaly: float | None = Field(
        default=None, ge=0.0, lt=360.0, description="真近点角（度），缺省 0"
    )


OrbitShape = Annotated[
    DroOrbitShape
    | DirectProgradeOrbitShape
    | LowLunarOrbitShape
    | HaloOrbitShape
    | NrhoOrbitShape
    | LyapunovOrbitShape
    | LissajousOrbitShape
    | TriangularLissajousOrbitShape
    | AxialOrbitShape
    | VerticalOrbitShape
    | TriangularPeriodicOrbitShape
    | ResonantOrbitShape
    | EllipticalLunarFrozenOrbitShape
    | EarthOrbitShape,
    Field(discriminator="orbit_type"),
]

_SHAPE_MODEL_BY_TYPE: dict[str, type[_OrbitShapeBase]] = {
    "dro": DroOrbitShape,
    "direct_prograde_orbit": DirectProgradeOrbitShape,
    "low_lunar_orbit": LowLunarOrbitShape,
    "halo": HaloOrbitShape,
    "nrho": NrhoOrbitShape,
    "lyapunov": LyapunovOrbitShape,
    "lissajous": LissajousOrbitShape,
    "l4": TriangularLissajousOrbitShape,
    "l5": TriangularLissajousOrbitShape,
    "axial": AxialOrbitShape,
    "vertical": VerticalOrbitShape,
    "l4_short_period_orbit": TriangularPeriodicOrbitShape,
    "l5_short_period_orbit": TriangularPeriodicOrbitShape,
    "l4_long_period_orbit": TriangularPeriodicOrbitShape,
    "l5_long_period_orbit": TriangularPeriodicOrbitShape,
    "l4_horseshoe": TriangularPeriodicOrbitShape,
    "l5_horseshoe": TriangularPeriodicOrbitShape,
    "resonant_orbit": ResonantOrbitShape,
    "elliptical_lunar_frozen_orbit": EllipticalLunarFrozenOrbitShape,
    "low_earth_orbit": EarthOrbitShape,
    "medium_earth_orbit": EarthOrbitShape,
    "highly_elliptical_orbit": EarthOrbitShape,
}

_WINDOW_FIELDS = frozenset({"epoch", "duration", "output_step"})
_ADVANCED_FIELDS = frozenset(
    {
        "perturbation",
        "dyb",
        "earth_degree",
        "moon_degree",
        "correction_method",
        "correction_revolutions",
    }
)
_FLAT_TASK_FIELDS = frozenset({"kind", "shape", "window", "advanced"})


class ResolvedOrbitDesignRequest(_ApiModel):
    """任务轨道设计输入。

    统一覆盖 CR3BP 周期轨道（dro/nrho/halo/lissajous/…）、椭圆冻结轨道
    （elliptical_lunar_frozen_orbit）
    和近地三类（低地、中地、高椭圆）。按 orbit_type 分派校验与默认值
    填充（``model_validator``）。duration 统一用秒。
    """

    kind: Literal["orbit_design"] = Field(
        default="orbit_design",
        description="设计任务种类：单轨驻留轨道设计",
    )
    orbit_type: str = Field(description=f"设计类型：{_ORBIT_TYPE_VALUES_TEXT}")
    # CR3BP 形状参数（字段约束为跨类型全局上下限，model_validator 内按类型收紧）
    amplitude: float | None = Field(
        default=None,
        ge=-110000.0,
        le=700000.0,
        description=(
            "振幅（km），带符号规则随族不同：dro、direct_prograde_orbit 与低月轨"
            "（顺行与逆行）为一个周期内距月心距离最小/最大值的均值。halo 为参考状态 z 坐标，"
            "正为北族、负为南族。axial 与 vertical 为一个周期内 |z| 的最大值，正为上族、"
            "负为下族。lyapunov 为 max|y|。resonant_orbit 为距地心距离最小/最大值的均值。"
            "l4_short_period_orbit 与 l5_short_period_orbit 等短周期、长周期与马蹄轨道的设计类型"
            "为距 L4/L5 径向距离最小/最大值的均值"
        ),
    )
    resonance_p: int | None = Field(
        default=None,
        ge=1,
        description="共振比卫星侧整数（p:q = 卫星:月球惯性圈数绝对值比），仅 resonant_orbit 用",
    )
    resonance_q: int | None = Field(
        default=None, ge=1, description="共振比月球侧整数，仅 resonant_orbit 用"
    )
    resonance_direction: str | None = Field(
        default=None,
        description="共振方向：prograde/retrograde，仅 resonant_orbit 用。缺省 prograde。"
        "逆行净卷绕 w=-(p+q)，顺行 w=p-q",
    )
    phase: float | None = Field(
        default=None,
        ge=0.0,
        le=1.0,
        description=(
            "初始相位（周期份额 0~1），历元状态为参考状态沿轨道推进 phase×T。"
            "dro、direct_prograde_orbit 与低月轨（顺行与逆行）内部加半周期偏移，零点在远侧 "
            "x 轴穿越点，halo、nrho 等族零点在 y=0 穿越点。lissajous 与 l4/l5 改用 "
            "phase_in、phase_out"
        ),
    )
    direction: str | None = Field(
        default=None,
        description="方向：prograde/retrograde，仅 low_lunar_orbit 用。缺省 prograde。",
    )
    collinear_point: int | None = Field(
        default=None,
        ge=1,
        le=3,
        description=(
            "共线平动点编号：1=L1，2=L2，3=L3。"
            "halo、nrho 与 vertical 仅 1、2，lyapunov 与 lissajous 支持 3，"
            "axial 的 L3 尚未实现"
        ),
    )
    north_south: int | None = Field(
        default=None,
        ge=1,
        le=2,
        description="面外取向：1 为北族、2 为南族，仅 nrho 用。缺省 2，决定面外参考状态的 z 符号",
    )
    amplitude_in: float | None = Field(
        default=None,
        gt=0.0,
        le=100000.0,
        description=(
            "面内振幅（km）：lissajous 为共线点面内振幅，l4/l5 为距三角点的"
            "面内振幅，按约定均分给短周期与长周期两个模态"
        ),
    )
    amplitude_out: float | None = Field(
        default=None,
        gt=0.0,
        le=100000.0,
        description=("面外振幅（km）：lissajous 为共线点面外振幅，l4/l5 为垂直模态振幅"),
    )
    phase_in: float | None = Field(
        default=None,
        ge=0.0,
        le=1.0,
        description=("面内初始相位（0~1 映射到 0~2 pi）：l4/l5 同时作用于短周期与长周期两个模态"),
    )
    phase_out: float | None = Field(
        default=None,
        ge=0.0,
        le=1.0,
        description="面外初始相位（0~1 映射到 0~2 pi），作用于垂直模态",
    )
    # 共享参数
    perilune_height: float | None = Field(
        default=None,
        gt=0.0,
        le=40000.0,
        description=(
            "近月点高度（km）。nrho 以月球平均半径 1737.4 km 起算，"
            "elliptical_lunar_frozen_orbit 以参考半径 1738.0 km 起算"
        ),
    )
    # elliptical_lunar_frozen_orbit 形状参数
    inclination: float | None = Field(
        default=None,
        ge=0.0,
        le=180.0,
        description="倾角（度），elliptical_lunar_frozen_orbit 与近地类别用",
    )
    arg_of_pericenter: float | None = Field(
        default=None,
        ge=0.0,
        lt=360.0,
        description="近月点幅角（度），elliptical_lunar_frozen_orbit 用，默认 270",
    )
    semi_major_axis: float | None = Field(
        default=None,
        gt=0.0,
        description="半长轴（km），elliptical_lunar_frozen_orbit 必填，近地类别有默认值",
    )
    # 近地类别形状参数
    eccentricity: float | None = Field(
        default=None, ge=0.0, lt=1.0, description="偏心率，仅近地类别用"
    )
    right_ascension_of_ascending_node: float | None = Field(
        default=None, ge=0.0, lt=360.0, description="升交点赤经（度），近地类别用，默认 0"
    )
    argument_of_perigee: float | None = Field(
        default=None, ge=0.0, lt=360.0, description="近地点幅角（度），近地类别用，默认 0"
    )
    true_anomaly: float | None = Field(
        default=None, ge=0.0, lt=360.0, description="真近点角（度），近地类别用，默认 0"
    )
    # 传播参数
    epoch: Any = Field(default=(2024, 1, 1, 0, 0, 0.0), description="[年,月,日,时,分,秒] 或 ISO")
    duration: float | None = Field(
        default=None,
        gt=0.0,
        description=(
            "传播时长（秒）。None 时按 orbit_type 填默认。近地三类默认"
            "86400 s，elliptical_lunar_frozen_orbit 默认 60 天，lyapunov 的 L3 默认约一个周期"
            "（2400000 s），L1/L2 默认一年。direct_prograde_orbit 与顺行低月轨按修正后的"
            "单圈周期取两圈，"
            "最多两圈，超过的请求被拒绝"
        ),
    )
    output_step: float = Field(
        default=3600.0,
        gt=0.0,
        description="星历输出间隔（秒），缺省 3600",
    )
    perturbation: dict[str, int] | None = Field(
        default=None,
        description=(
            "摄动开关字典：sun_body、planets、earth_nonspherical、moon_nonspherical、"
            "solar_radiation、atmosphere、relativity、tide、coupling，取值为整数。为 None 时"
            "取设计流程默认值，其中 solar_radiation=1（炮弹光压）、coupling=0。给出部分字典时"
            "按设计流程默认值补齐缺省键，缺 solar_radiation 仍为炮弹光压，缺 coupling 仍关闭，"
            "显式给出的键覆盖默认"
        ),
    )
    dyb: list[float] | None = Field(
        default=None,
        min_length=9,
        max_length=9,
        description=(
            "DYB 面质比系数，长度恰为 9：dyb[0] 为等效面质比（m^2/kg），炮弹光压与大气"
            "阻力共用，其余分量在炮弹光压模型下忽略。光压为 ECOM 模型（solar_radiation=2）时 9 个"
            "分量直接作为 ECOM 系数。缺省等效面质比 0.01"
        ),
    )
    earth_degree: int = Field(
        default=10,
        ge=2,
        le=120,
        description="地球非球形引力位的阶次数（degree=order），缺省 10",
    )
    moon_degree: int = Field(
        default=10,
        ge=2,
        le=120,
        description="月球非球形引力位的阶次数（degree=order），缺省 10",
    )
    # 修正参数
    correction_method: str = Field(
        default="two_level",
        description="星历修正方法：standard/two_level（稳定轨道，如 dro）/segmented（"
        "不稳定轨道，全程分段打靶）。未显式指定时按族分派默认"
        "（halo/nrho/direct_prograde_orbit/lyapunov 对应 segmented，顺行低月轨对应 segmented，"
        "逆行低月轨与其余 CR3BP 族对应 two_level）。显式传入与族冲突的值时告警并改写",
    )
    correction_revolutions: int = Field(
        default=1,
        ge=1,
        description=(
            "星历修正覆盖的周期圈数，缺省 1。决定打靶节点采样跨度，lissajous 同时用作构造圈数"
        ),
    )

    @classmethod
    def valid_ranges(
        cls, orbit_type: str, *, collinear_point: int | None = None
    ) -> dict[str, NumericRange]:
        """返回指定设计类型和上下文下适用的条件数值范围。"""
        if not isinstance(orbit_type, str):
            raise ValueError(f"orbit_type 必须为字符串，当前 {orbit_type!r}")
        selection = orbit_type
        if selection in ("lissajous", "halo"):
            point = 2 if collinear_point is None else collinear_point
            if point not in (1, 2, 3) or (selection == "halo" and point == 3):
                allowed = "1、2 或 3" if selection == "lissajous" else "1 或 2"
                raise ValueError(
                    f"{selection} collinear_point 必须为 {allowed}，当前 {collinear_point!r}"
                )
            if selection == "lissajous":
                ranges = _LISSAJOUS_L3_RANGES if point == 3 else _LISSAJOUS_L1_L2_RANGES
            else:
                # L1 设计域止于固定 z0 延拓安全上界 26 908 km（0.07×特征长度，
                # 与族生成侧上限同源，#643 探测确认。族折叠点约 32674 km 在其后，
                # 折叠点后经 nrho 路径可达）。L2 放宽到 z0 折叠顶 approx 77 787 km 内
                # 的 77 000 km
                limit = 26_908.0 if point == 1 else 77_000.0
                ranges = _with_global_amplitude_out(
                    _range_map(amplitude=NumericRange(-limit, limit))
                )
        elif selection == "lyapunov":
            if collinear_point not in (None, 1, 2, 3):
                raise ValueError(
                    f"lyapunov collinear_point 必须为 1、2 或 3，当前 {collinear_point!r}"
                )
            ranges = _LYAPUNOV_L3_RANGES if collinear_point == 3 else _ORBIT_TYPE_RANGES[selection]
        else:
            try:
                ranges = _ORBIT_TYPE_RANGES[selection]
            except KeyError as exc:
                raise ValueError(f"不支持的 orbit_type: {orbit_type!r}") from exc
        return dict(ranges)

    @classmethod
    def valid_range_contexts(cls) -> tuple[tuple[str, int | None], ...]:
        """全量导出条件值域用的 (orbit_type, collinear_point) 键集。

        无平动点条件的族 point 为 None。halo、lissajous 与 lyapunov 按
        平动点展开（halo 为 L1 与 L2 两个独立域，lissajous 1/2 同表、3 独立，
        lyapunov 1/2 同表、3 独立）。
        """
        contexts = [(orbit_type, None) for orbit_type in _ORBIT_TYPE_RANGES]
        return (
            *contexts,
            ("halo", 1),
            ("halo", 2),
            ("lissajous", 1),
            ("lissajous", 2),
            ("lissajous", 3),
            ("lyapunov", 3),
        )

    @classmethod
    def field_units(cls) -> Mapping[str, str]:
        """design_orbit 条件字段的单位表。未列出者为无量纲或计数值。"""
        return _DESIGN_ORBIT_FIELD_UNITS

    def _validate_conditional_ranges(self, selection: str) -> None:
        """用公开范围接口校验已填充默认值的条件参数。"""
        units = self.field_units()
        for field, numeric_range in self.valid_ranges(
            selection, collinear_point=self.collinear_point
        ).items():
            value = getattr(self, field)
            if value is not None and not numeric_range.contains(value):
                unit = units.get(field)
                suffix = f" {unit}" if unit is not None else ""
                raise ValueError(
                    f"{selection} {field} 应在 {numeric_range.format_interval()}{suffix}，"
                    f"实际 {value}"
                )

    @model_validator(mode="after")
    def _validate_orbit_type(self) -> ResolvedOrbitDesignRequest:
        sel = self.orbit_type
        if self.direction is not None and self.direction not in ("prograde", "retrograde"):
            raise ValueError(f"direction 必须为 prograde 或 retrograde，当前 {self.direction!r}")
        if sel == "low_lunar_orbit" and self.direction is None:
            self.direction = "prograde"
        # duration 默认：CR3BP 1 年，椭圆冻结轨道 60 天。direct_prograde_orbit
        # 与顺行低月轨由算法层按修正后的单圈周期折算默认圈数（见
        # _resolve_dpo_duration），因为折算依赖振幅决定的周期，模型层拿不到。
        # 逆行低月轨沿用 dro 的一年。
        if self.duration is None and not (
            sel == "direct_prograde_orbit"
            or (sel == "low_lunar_orbit" and self.direction == "prograde")
        ):
            if sel == "elliptical_lunar_frozen_orbit":
                self.duration = 5184000.0
            elif sel in _EARTH_ORBIT_TYPES:
                self.duration = 86400.0
            elif sel == "lyapunov" and self.collinear_point == 3:
                # L3 默认取约一个周期，与设计包络的星历标定一致。
                self.duration = 2400000.0
            else:
                self.duration = 31557600.0

        if sel in _EARTH_ORBIT_TYPES:
            self._apply_earth_orbit_defaults(sel)
            self._validate_conditional_ranges(sel)
            self._validate_earth_orbit(sel)
            return self

        if sel == "elliptical_lunar_frozen_orbit":
            if self.semi_major_axis is None:
                raise ValueError("elliptical_lunar_frozen_orbit 必须提供 semi_major_axis")
            if self.inclination is None:
                self.inclination = 75.0
            if self.arg_of_pericenter is None:
                self.arg_of_pericenter = 270.0
            if self.perilune_height is None:
                self.perilune_height = 200.0
            self._validate_conditional_ranges(sel)
            return self

        # CR3BP 类型：按类型填默认值
        if sel == "dro":
            if self.amplitude is None:
                self.amplitude = 10000.0
            if self.phase is None:
                self.phase = 0.5001
        elif sel == "direct_prograde_orbit":
            if self.amplitude is None:
                self.amplitude = 20000.0
            if self.phase is None:
                self.phase = 0.5001
        elif sel == "low_lunar_orbit":
            if self.amplitude is None:
                self.amplitude = 8000.0
            if self.phase is None:
                self.phase = 0.5001
        elif sel == "halo":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.amplitude is None:
                self.amplitude = 30000.0
            if self.phase is None:
                self.phase = 0.0
            if self.collinear_point not in (1, 2):
                raise ValueError(f"halo collinear_point 必须为 1 或 2，当前 {self.collinear_point}")
        elif sel == "nrho":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.north_south is None:
                self.north_south = 2
            if self.perilune_height is None:
                self.perilune_height = 5000.0
            if self.phase is None:
                self.phase = 0.5
            if self.collinear_point not in (1, 2):
                raise ValueError(f"nrho collinear_point 必须为 1 或 2，当前 {self.collinear_point}")
        elif sel == "lissajous":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.amplitude_in is None:
                self.amplitude_in = 2500.0
            if self.amplitude_out is None:
                self.amplitude_out = 7500.0
            if self.phase_in is None:
                self.phase_in = 0.01
            if self.phase_out is None:
                self.phase_out = 0.55
        elif sel in ("l4", "l5"):
            if self.amplitude_in is None:
                self.amplitude_in = 8000.0
            if self.amplitude_out is None:
                self.amplitude_out = 6000.0
            if self.phase_in is None:
                self.phase_in = 0.0
            if self.phase_out is None:
                self.phase_out = 0.0
        elif sel == "lyapunov":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.amplitude is None:
                self.amplitude = 10000.0 if self.collinear_point == 3 else 12000.0
            if self.phase is None:
                self.phase = 0.0
            if self.collinear_point not in (1, 2, 3):
                raise ValueError(
                    f"lyapunov collinear_point 必须为 1、2 或 3，当前 {self.collinear_point}"
                )
        elif sel == "axial":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.amplitude is None:
                self.amplitude = 5000.0
            if self.phase is None:
                self.phase = 0.0
        elif sel == "vertical":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.amplitude is None:
                self.amplitude = 5000.0
            if self.phase is None:
                self.phase = 0.0
            if self.amplitude == 0.0:
                raise ValueError("amplitude 不能为 0")
            if self.collinear_point not in (1, 2):
                raise ValueError(
                    f"vertical collinear_point 必须为 1 或 2，当前 {self.collinear_point}"
                )
        elif sel in ("l4_short_period_orbit", "l5_short_period_orbit"):
            if self.amplitude is None:
                self.amplitude = 10000.0
            if self.phase is None:
                self.phase = 0.0
        elif sel in ("l4_long_period_orbit", "l5_long_period_orbit"):
            if self.amplitude is None:
                self.amplitude = 50000.0
            if self.phase is None:
                self.phase = 0.0
        elif sel in ("l4_horseshoe", "l5_horseshoe"):
            if self.amplitude is None:
                self.amplitude = 100000.0
            if self.phase is None:
                self.phase = 0.0
        elif sel == "resonant_orbit":
            if self.resonance_p is None:
                self.resonance_p = 3
            if self.resonance_q is None:
                self.resonance_q = 1
            if self.resonance_direction is None:
                self.resonance_direction = "prograde"
            if self.resonance_direction not in RO_RESONANCE_DIRECTIONS:
                raise ValueError(
                    f"resonant_orbit resonance_direction 必须为 "
                    f"{'/'.join(RO_RESONANCE_DIRECTIONS)}，"
                    f"当前 {self.resonance_direction!r}"
                )
            if (
                self.resonance_p,
                self.resonance_q,
                self.resonance_direction,
            ) not in RO_SUPPORTED_RESONANCES:
                raise ValueError(
                    f"resonant_orbit 共振比 {self.resonance_p}:{self.resonance_q}"
                    f"（{self.resonance_direction}）不支持。"
                    f"支持 {ro_supported_text()}（p:q = 卫星:月球惯性圈数比）"
                )
            # amplitude 缺省保持 None：返回精确成员（会合系周期恰为
            # 2 pi q，即 q 个恒星月内惯性绕地 p 圈）。
            if self.phase is None:
                self.phase = 0.0
        else:
            raise ValueError(f"orbit_type 必须为 {_ORBIT_TYPE_VALUES_TEXT}，当前 {sel!r}")
        self._dispatch_correction_method(sel)
        self._validate_conditional_ranges(sel)
        return self

    def _apply_earth_orbit_defaults(self, selection: str) -> None:
        """填充近地三类的默认根数。角度未给出时统一默认 0。"""
        defaults = _EARTH_ORBIT_DEFAULTS[selection]
        for field, value in defaults.items():
            if getattr(self, field) is None:
                setattr(self, field, value)
        for field in (
            "right_ascension_of_ascending_node",
            "argument_of_perigee",
            "true_anomaly",
        ):
            if getattr(self, field) is None:
                setattr(self, field, 0.0)

    def _validate_earth_orbit(self, selection: str) -> None:
        """按根数组合核对近地类别条件与近地点高度下限。

        单个字段的包络由 ``valid_ranges`` 校验，这里再核对组合语义。
        远地点高度分类与分类器共用 ``earth_orbit_class``，避免请求侧与
        实测判据漂移。
        """
        assert self.semi_major_axis is not None
        assert self.eccentricity is not None
        semi_major_axis = float(self.semi_major_axis)
        eccentricity = float(self.eccentricity)
        earth_radius_km = float(Datum.WGS84.earth_radius_km)
        perigee_altitude = semi_major_axis * (1.0 - eccentricity) - earth_radius_km
        if perigee_altitude < EARTH_ORBIT_MIN_PERIGEE_ALTITUDE_KM - ORBIT_CLASS_ALTITUDE_TOL_KM:
            raise ValueError(
                f"{selection} 近地点高度 {perigee_altitude:.3f} km 低于 "
                f"{EARTH_ORBIT_MIN_PERIGEE_ALTITUDE_KM} km 下限"
            )
        apogee_altitude = semi_major_axis * (1.0 + eccentricity) - earth_radius_km
        measured = earth_orbit_class(eccentricity, apogee_altitude)
        expected = EARTH_ORBIT_CLASS_BY_TYPE[selection]
        if measured != expected:
            raise ValueError(
                f"{selection} 根数组合对应 {measured}，与请求类型不符。"
                f"远地点高度 {apogee_altitude:.3f} km，偏心率 {eccentricity}"
            )

    def _dispatch_correction_method(self, selection: str) -> None:
        """按族规范化星历修正方法：不稳定族强制 segmented。

        未显式指定时静默分派默认值。显式传入与族冲突的值时告警后改写
        （不拒绝，兼容既有调用方）。请求对象经此即为事实，算法层只做
        防御检查。
        """
        if selection == "low_lunar_orbit":
            if self.direction == "prograde":
                self._coerce_correction_method(
                    "segmented",
                    "顺行低月轨复用 direct_prograde_orbit 的不稳定分支，星历修正只支持 segmented",
                )
            elif self.correction_method == "segmented":
                self._coerce_correction_method(
                    "two_level",
                    "逆行低月轨复用 DRO 的稳定分支，星历修正不采用 segmented",
                )
            return
        if selection not in SEGMENTED_CORRECTION_ORBIT_TYPES:
            return
        if self.correction_method == "segmented":
            return
        if "correction_method" in self.model_fields_set:
            warnings.warn(
                f"{selection} 属不稳定轨道族，星历修正只支持 segmented"
                f"（two_level/standard 自由外推必发散）："
                f"correction_method={self.correction_method!r} 已改写为 'segmented'",
                UserWarning,
                stacklevel=2,
            )
        self.correction_method = "segmented"

    def _coerce_correction_method(self, target: str, reason: str) -> None:
        """把修正方法改写到目标值，显式冲突时先告警。"""
        if self.correction_method == target:
            return
        if "correction_method" in self.model_fields_set:
            warnings.warn(
                f"{reason}：correction_method={self.correction_method!r} 已改写为 {target!r}",
                UserWarning,
                stacklevel=3,
            )
        self.correction_method = target


class OrbitDesignTaskRequest(_ApiModel):
    """单轨驻留轨道设计任务。

    轨道形状由 ``shape`` 中按族判别的一组独立模型表达，公共时间窗口与高级
    摄动、修正设置分别位于 ``window`` 与 ``advanced``。为便于已有进程内调用，
    构造时也接受把 ``orbit_type`` 与同族字段平铺在顶层的形式，但跨族字段与
    未知字段同样被拒绝。
    """

    kind: Literal["orbit_design"] = Field(
        default="orbit_design",
        description="设计任务种类：单轨驻留轨道设计",
    )
    shape: OrbitShape = Field(description="按 orbit_type 判别的轨道形状参数")
    window: DesignWindow = Field(
        default_factory=DesignWindow,
        description="公共设计时间窗口与星历输出设置",
    )
    advanced: OrbitDesignAdvanced = Field(
        default_factory=OrbitDesignAdvanced,
        description="公共摄动、力模型与星历修正设置",
    )

    @model_validator(mode="before")
    @classmethod
    def _pack_flat_input(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        values = dict(data)
        if "shape" in values:
            flat_shape_fields = set(_WINDOW_FIELDS) | set(_ADVANCED_FIELDS) | {"orbit_type"}
            extra_shape = set(values) - flat_shape_fields - _FLAT_TASK_FIELDS
            if extra_shape:
                names = ", ".join(sorted(extra_shape))
                raise ValueError(f"不能同时给出 shape 与顶层形状字段：{names}")
            return values
        if "orbit_type" not in values:
            raise ValueError("缺少 orbit_type 或 shape")
        selection = values.get("orbit_type")
        if not isinstance(selection, str) or selection not in _SHAPE_MODEL_BY_TYPE:
            raise ValueError(f"orbit_type 不受支持：{selection!r}")
        shape_fields = set(_SHAPE_MODEL_BY_TYPE[selection].model_fields) - {"orbit_type"}
        shape_data: dict[str, Any] = {"orbit_type": selection}
        for field in shape_fields:
            if field in values:
                shape_data[field] = values.pop(field)
        window_data: dict[str, Any] = {}
        for field in _WINDOW_FIELDS:
            if field in values:
                window_data[field] = values.pop(field)
        advanced_data: dict[str, Any] = {}
        for field in _ADVANCED_FIELDS:
            if field in values:
                advanced_data[field] = values.pop(field)
        values.pop("orbit_type", None)
        unknown = set(values) - _FLAT_TASK_FIELDS
        if unknown:
            names = ", ".join(sorted(unknown))
            raise ValueError(f"{selection} 不适用字段：{names}")
        values["shape"] = shape_data
        if window_data:
            existing_window = values.get("window")
            values["window"] = (
                {**existing_window, **window_data}
                if isinstance(existing_window, dict)
                else window_data
            )
        if advanced_data:
            existing_advanced = values.get("advanced")
            values["advanced"] = (
                {**existing_advanced, **advanced_data}
                if isinstance(existing_advanced, dict)
                else advanced_data
            )
        return values

    @model_validator(mode="after")
    def _resolve_and_sync(self) -> OrbitDesignTaskRequest:
        resolved = self.resolved
        shape_values = resolved.model_dump(include=set(type(self.shape).model_fields))
        self.shape = type(self.shape).model_validate(shape_values)
        self.window = DesignWindow(
            epoch=resolved.epoch,
            duration=resolved.duration,
            output_step=resolved.output_step,
        )
        self.advanced.perturbation = resolved.perturbation
        self.advanced.dyb = resolved.dyb
        self.advanced.earth_degree = resolved.earth_degree
        self.advanced.moon_degree = resolved.moon_degree
        self.advanced.correction_method = resolved.correction_method
        self.advanced.correction_revolutions = resolved.correction_revolutions
        return self

    @property
    def resolved(self) -> ResolvedOrbitDesignRequest:
        """展开成算法层使用的扁平已校验请求。"""
        shape_data = self.shape.model_dump()
        advanced_data = self.advanced.model_dump()
        if "correction_method" not in self.advanced.model_fields_set:
            advanced_data.pop("correction_method", None)
        return ResolvedOrbitDesignRequest(
            kind=self.kind,
            orbit_type=self.shape.orbit_type,
            **{key: value for key, value in shape_data.items() if key != "orbit_type"},
            **self.window.model_dump(),
            **advanced_data,
        )

    @property
    def orbit_type(self) -> str:
        return self.shape.orbit_type

    def __getattr__(self, name: str) -> Any:
        if name in _WINDOW_FIELDS:
            return getattr(self.window, name)
        if name in _ADVANCED_FIELDS:
            return getattr(self.advanced, name)
        if name in type(self.shape).model_fields:
            return getattr(self.shape, name)
        raise AttributeError(name)

    @classmethod
    def valid_ranges(
        cls, orbit_type: str, *, collinear_point: int | None = None
    ) -> dict[str, NumericRange]:
        return ResolvedOrbitDesignRequest.valid_ranges(orbit_type, collinear_point=collinear_point)

    @classmethod
    def valid_range_contexts(cls) -> tuple[tuple[str, int | None], ...]:
        return ResolvedOrbitDesignRequest.valid_range_contexts()

    @classmethod
    def field_units(cls) -> Mapping[str, str]:
        return ResolvedOrbitDesignRequest.field_units()


class OrbitDesignDetails(ResultResponse):
    """任务轨道设计输出。

    几何字段（``mu`` / ``states`` / ``times`` / ``ephemeris``）让下游
    （画图 / 写入文件 / design 与 control 链式调用）可仅依赖 `design_orbit` 与
    `control_orbit`，不必穿透 algorithm 层。``states`` / ``times`` 为 CR3BP
    参考周期轨道（无量纲会合系），``ephemeris`` 为标称星历（GCRS km /
    速度 m/s + 会合系，``EphemerisTable`` 全字段）。
    elliptical_lunar_frozen_orbit 场景下 CR3BP/修正字段为 None/默认值，漂移字段填充。
    """

    orbit_type: str
    epoch_utc: str
    duration_day: float
    initial_state: list[float]
    cr3bp_jacobi: float
    correction_iterations: int
    correction_method: str | None = Field(
        default=None,
        description="实际执行的星历修正方法。椭圆冻结轨道场景（无星历修正）为 None",
    )
    force_config: dict[str, Any]
    mu: float | None = Field(
        default=None,
        description="CR3BP 质量比 mu = m_2/(m_1+m_2)。椭圆冻结轨道场景为 None",
    )
    period: float | None = Field(
        default=None,
        description="CR3BP 参考轨道的名义周期，无量纲时间单位",
    )
    closure_error: float | None = Field(
        default=None,
        description="CR3BP 参考轨道的整周期闭合误差",
    )
    states: list[list[float]] = Field(
        default_factory=list,
        description="CR3BP 参考周期轨道状态序列 (n,6)，无量纲会合系",
    )
    taxonomy_labels: list[str] = Field(
        default_factory=list,
        description="分类学标签：对 CR3BP 参考轨道的实测多标签"
        "（规范字符串，如 halo_l2_northern）。椭圆冻结轨道等无 CR3BP 场景为空表",
    )
    orbit_class: str | None = Field(
        default=None,
        description="实测轨道类别。近地与椭圆冻结轨道由传播星历判定，CR3BP 参考轨道保持 None",
    )
    times: list[float] = Field(
        default_factory=list,
        description="CR3BP 参考周期轨道时间序列 (n,)，无量纲",
    )
    parameters: dict[str, Any] = Field(
        default_factory=dict,
        description="参考轨道的族参数摘要，例如 Lissajous 振幅与相位、平动点",
    )
    ephemeris: dict[str, Any] | None = Field(
        default=None,
        description="标称星历（EphemerisTable 全字段：UTC + GCRS km/m/s + 会合系）",
    )
    drift_e: float | None = Field(default=None, description="传播弧段 Delta e（仅椭圆冻结轨道）")
    drift_aop_deg: float | None = Field(
        default=None, description="传播弧段 Delta omega 度（仅椭圆冻结轨道）"
    )
    drift_rp_km: float | None = Field(
        default=None, description="传播弧段 Delta rp km（仅椭圆冻结轨道）"
    )
    secular_aop_rate_deg_per_year: float | None = Field(
        default=None, description="omega 线性拟合年漂移率（仅椭圆冻结轨道）"
    )
    record_id: str | None = Field(
        default=None,
        description="结果数据自动入库的记录 id。库关闭或无结果数据时为 None",
    )
