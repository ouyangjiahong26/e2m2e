"""驻留轨道族任务参数、详细结果与族条件值域表。"""

from __future__ import annotations

from collections.abc import Mapping
from types import MappingProxyType
from typing import Annotated, Any, Literal

from pydantic import ConfigDict, Field, model_validator

from e2m2e.data.templates import (
    RO_RESONANCE_DIRECTIONS,
    RO_SUPPORTED_RESONANCES,
    ro_supported_text,
)
from e2m2e.data.templates.seed import _HALO_FIXED_Z0_LIMIT, CHAR_LENGTH_KM
from e2m2e.data.types.orbit import Orbit, OrbitFamily
from e2m2e.status import ConvergenceState, FailureCause, ResultStatus

from .ranges import NumericRange
from .shared import _ApiModel

__all__ = [
    "OrbitFamilyShape",
    "OrbitFamilySpec",
    "AxialFamilyShape",
    "DirectProgradeOrbitFamilyShape",
    "DroFamilyShape",
    "FigureEightFamilyShape",
    "HaloFamilyShape",
    "HorseshoeFamilyShape",
    "LissajousFamilyShape",
    "LongPeriodOrbitFamilyShape",
    "LowLunarOrbitFamilyShape",
    "LyapunovFamilyShape",
    "NrhoFamilyShape",
    "ResonantOrbitFamilyShape",
    "RingFamilyShape",
    "ShortPeriodOrbitFamilyShape",
    "VerticalFamilyShape",
]

# ---------------------------------------------------------------------------
# 轨道族生成：公开平动点统一术语 libration_point（1=L1 … 5=L5）。
# 各族允许的平动点取值域与默认值。Halo 族振幅上限为固定 z0 延拓的
# 安全上界（同 seed._HALO_FIXED_Z0_LIMIT，按平动点区分，折叠点前的
# 保守截断）。
# ---------------------------------------------------------------------------

#: orbit_type 对应的允许平动点取值域。dro、direct_prograde_orbit、low_lunar_orbit
#: （月心族）与 resonant_orbit（地心族）不绑定平动点（空元组）。
_FAMILY_LIBRATION_POINT_RANGES: Mapping[str, tuple[int, ...]] = MappingProxyType(
    {
        "halo": (1, 2),
        "nrho": (1, 2),
        "axial": (1, 2),
        "lyapunov": (1, 2, 3),
        "vertical": (1, 2),
        "lissajous": (1, 2, 3, 4, 5),
        "short_period_orbit": (4, 5),
        "long_period_orbit": (4, 5),
        "horseshoe": (4, 5),
        "dro": (),
        "direct_prograde_orbit": (),
        "low_lunar_orbit": (),
        "resonant_orbit": (),
        "figure_eight": (2,),
        "ring": (2,),
    }
)

#: 周期倍化两族（#821）的族参数包络（km）。族参数是成员最大 x 垂直
#: y=0 穿越点的 x 坐标：下界贴各自分岔（8 字形 1.011829 DU、0 形
#: 1.109352 DU × 384405 km），上界为已验证段末端（8 字形 T=3.42 TU 于
#: x0 approx 1.0704 DU、0 形 T=6.37 TU 于 x0 approx 1.1791 DU，再往外族参数折返或
#: 标签漂出已验证范围）。
_PERIOD_DOUBLING_X0_ENVELOPE_KM: Mapping[str, tuple[float, float]] = MappingProxyType(
    {"figure_eight": (388900.0, 411600.0), "ring": (426400.0, 453500.0)}
)

#: 族生成条件字段的单位（与范围表放在同一个模块，未列出的字段为无量纲或计数值）。
_FAMILY_FIELD_UNITS: Mapping[str, str] = MappingProxyType(
    {
        "min_amplitude_km": "km",
        "max_amplitude_km": "km",
        "perilune_height_max_km": "km",
        "match_tolerance_km": "km",
        "amplitude_in_km": "km",
        "amplitude_out_km": "km",
        "min_x0_km": "km",
        "max_x0_km": "km",
    }
)

#: orbit_type 对应的 libration_point 默认值（共线族取 L2，三角族取 L4）。
_FAMILY_DEFAULT_LIBRATION_POINT: Mapping[str, int] = MappingProxyType(
    {
        "halo": 2,
        "nrho": 2,
        "axial": 2,
        "lyapunov": 2,
        "vertical": 2,
        "lissajous": 2,
        "short_period_orbit": 4,
        "long_period_orbit": 4,
        "horseshoe": 4,
        "figure_eight": 2,
        "ring": 2,
    }
)

_FAMILY_TYPE_VALUES_TEXT = "/".join(_FAMILY_LIBRATION_POINT_RANGES)

#: Lyapunov 族生成振幅包络（km），按平动点分别标定。
#: 上界取族行走最后稳定成员以下的保守圆整值，与设计侧星历包络分开：
#: 细步标定轨迹 L1 到 271803 km、L2 到 295481 km，公开上界分别取 200000
#: 与 210000 km。L3 的固定 x0 扫描到 500000 km 仍未失效，公开上界取
#: 200000 km。
_LYAPUNOV_FAMILY_AMPLITUDE_ENVELOPE_KM: Mapping[int, tuple[float, float]] = MappingProxyType(
    {1: (5000.0, 200000.0), 2: (5000.0, 210000.0), 3: (5000.0, 200000.0)}
)

#: Lyapunov 族振幅窗口默认值（km），按平动点取包络内的标定值。
_LYAPUNOV_DEFAULT_AMPLITUDE_KM: Mapping[int, tuple[float, float]] = MappingProxyType(
    {1: (5000.0, 40000.0), 2: (5000.0, 50000.0), 3: (5000.0, 40000.0)}
)

#: 低月轨族振幅包络（km），取顺行与逆行可达窗口
#: 的交集。顺行 direct_prograde_orbit 主族单圈分支能到约 1838 km，逆行 DRO 能到约
#: 1812 km，下界取 2100 km。DRO 族行走在 11449 km 到顶，direct_prograde_orbit 在
#: 11545 km 以上成员的最大月心距逼近 0.031 DU，上界取 11400 km。
#: 成员另按最大月心距不超过 0.031 DU 过滤，与分类器判据同源。
_LOW_LUNAR_FAMILY_AMPLITUDE_ENVELOPE_KM = (2100.0, 11400.0)

#: Halo 固定 z0 延拓的安全上界（km），按平动点：L1 approx 26908、L2 approx 57660
#: （折叠点前的保守截断，不是折叠点本身）。
_HALO_FIXED_Z0_LIMIT_KM: Mapping[int, float] = MappingProxyType(
    {lp: _HALO_FIXED_Z0_LIMIT[lp] * CHAR_LENGTH_KM for lp in (1, 2)}
)

#: Halo 族振幅上限默认值（km），按平动点取安全上界内的标定值。
_HALO_DEFAULT_MAX_AMPLITUDE_KM: Mapping[int, float] = MappingProxyType({1: 25000.0, 2: 30000.0})

#: L4/L5 李萨如族生成振幅包络（km），l4 与 l5 共用。边界来自
#: Rust 三角分支的有界性扫描：默认 n_periods=3、最大偏离判据 1.5 倍线性
#: 振幅和，面内/面外振幅取 40000 km 时相位网格最坏偏离比约 1.20，留有余量。
#: 面外振幅在 L4/L5 是固定值而非扫描上界，两者共用同一包络。
_TRIANGULAR_LISSAJOUS_FAMILY_AMPLITUDE_ENVELOPE_KM = (0.0, 40000.0)

#: Vertical 族振幅包络（km），按平动点。族参数 |vz0| 增长时面外振幅单调
#: 增到折叠点后折返（L2 折叠点约 98 000 km，L1 在 80 000 km 处族行走
#: 不可达），包络取 60 000 km 的保守截断。该段内 z=0 面穿越仍由法向
#: 速度主导，分类器稳定给出 vertical_l*。
_VERTICAL_AMPLITUDE_ENVELOPE_KM: Mapping[int, float] = MappingProxyType({1: 60000.0, 2: 60000.0})

_FAMILY_COMMON_FIELDS = frozenset({"orbit_type", "libration_point", "n_orbits"})
_FAMILY_SPECIFIC_FIELDS: Mapping[str, frozenset[str]] = MappingProxyType(
    {
        "halo": frozenset({"max_amplitude_km", "sampling_mode"}),
        "nrho": frozenset(
            {
                "north_south",
                "perilune_height_max_km",
                "continuation_direction",
                "sampling_mode",
            }
        ),
        "axial": frozenset({"max_amplitude_km", "continuation_direction", "sampling_mode"}),
        "lyapunov": frozenset(
            {
                "min_amplitude_km",
                "max_amplitude_km",
                "continuation_direction",
                "sampling_mode",
            }
        ),
        "vertical": frozenset({"max_amplitude_km", "continuation_direction", "sampling_mode"}),
        "lissajous": frozenset(
            {
                "amplitude_in_km",
                "amplitude_out_km",
                "phase_in",
                "phase_out",
                "sampling_mode",
            }
        ),
        "short_period_orbit": frozenset(
            {
                "min_amplitude_km",
                "max_amplitude_km",
                "continuation_direction",
                "sampling_mode",
                "match_tolerance_km",
            }
        ),
        "long_period_orbit": frozenset(
            {
                "min_amplitude_km",
                "max_amplitude_km",
                "continuation_direction",
                "sampling_mode",
                "match_tolerance_km",
            }
        ),
        "horseshoe": frozenset(
            {
                "min_amplitude_km",
                "max_amplitude_km",
                "continuation_direction",
                "sampling_mode",
                "match_tolerance_km",
            }
        ),
        "dro": frozenset({"min_amplitude_km", "max_amplitude_km", "sampling_mode"}),
        "direct_prograde_orbit": frozenset(
            {
                "min_amplitude_km",
                "max_amplitude_km",
                "continuation_direction",
                "sampling_mode",
            }
        ),
        "low_lunar_orbit": frozenset(
            {"min_amplitude_km", "max_amplitude_km", "direction", "sampling_mode"}
        ),
        "resonant_orbit": frozenset(
            {
                "resonance_p",
                "resonance_q",
                "resonance_direction",
                "min_amplitude_km",
                "max_amplitude_km",
                "sampling_mode",
            }
        ),
        "figure_eight": frozenset(
            {
                "north_south",
                "min_x0_km",
                "max_x0_km",
                "continuation_direction",
                "sampling_mode",
            }
        ),
        "ring": frozenset(
            {
                "north_south",
                "min_x0_km",
                "max_x0_km",
                "continuation_direction",
                "sampling_mode",
            }
        ),
    }
)
_FAMILY_OPTION_VALUES: Mapping[str, Mapping[str, tuple[str, ...]]] = MappingProxyType(
    {
        "halo": MappingProxyType({"sampling_mode": ("natural-z0",)}),
        "nrho": MappingProxyType(
            {
                "continuation_direction": ("toward-moon",),
                "sampling_mode": ("halo-segment",),
            }
        ),
        "axial": MappingProxyType(
            {
                "continuation_direction": ("increase-amplitude",),
                "sampling_mode": ("fixed-vz0",),
            }
        ),
        "lyapunov": MappingProxyType(
            {
                "continuation_direction": ("increase-amplitude", "decrease-amplitude"),
                "sampling_mode": ("natural-amplitude",),
            }
        ),
        "vertical": MappingProxyType(
            {
                "continuation_direction": ("increase-amplitude",),
                "sampling_mode": ("fixed-vz0",),
            }
        ),
        "lissajous": MappingProxyType({"sampling_mode": ("linear-amplitudes",)}),
        "short_period_orbit": MappingProxyType(
            {
                "continuation_direction": ("decrease-x0", "increase-x0"),
                "sampling_mode": ("full-period-pal",),
            }
        ),
        "long_period_orbit": MappingProxyType(
            {
                "continuation_direction": ("decrease-x0", "increase-x0"),
                "sampling_mode": ("full-period-pal",),
            }
        ),
        "horseshoe": MappingProxyType(
            {
                "continuation_direction": ("decrease-x0", "increase-x0"),
                "sampling_mode": ("full-period-pal",),
            }
        ),
        "dro": MappingProxyType({"sampling_mode": ("natural-x0",)}),
        "direct_prograde_orbit": MappingProxyType(
            {
                "continuation_direction": ("decrease-x0", "increase-x0"),
                "sampling_mode": ("natural-x0",),
            }
        ),
        "low_lunar_orbit": MappingProxyType(
            {
                "direction": ("prograde", "retrograde"),
                "sampling_mode": ("natural-x0",),
            }
        ),
        "resonant_orbit": MappingProxyType(
            {
                "resonance_direction": RO_RESONANCE_DIRECTIONS,
                "sampling_mode": ("natural-x0",),
            }
        ),
        "figure_eight": MappingProxyType(
            {
                "continuation_direction": ("increase-x0", "decrease-x0"),
                "sampling_mode": ("bifurcation-pal",),
            }
        ),
        "ring": MappingProxyType(
            {
                "continuation_direction": ("increase-x0", "decrease-x0"),
                "sampling_mode": ("bifurcation-pal",),
            }
        ),
    }
)


class _FamilyShapeBase(_ApiModel):
    """族形状请求基类。字段与取值的公共校验由 OrbitFamilySpec 承担。"""

    orbit_type: str = Field(description="轨道族类型")


class _LibrationFamilyShape(_FamilyShapeBase):
    libration_point: int | None = Field(
        default=None,
        ge=1,
        le=5,
        description="平动点编号：1=L1 到 5=L5，缺省按族填默认",
    )


class _AmplitudeRangeFamilyShape(_FamilyShapeBase):
    min_amplitude_km: float | None = Field(
        default=None,
        description="族振幅下限（km）。lyapunov 为一个周期内 max|y|",
    )
    max_amplitude_km: float | None = Field(
        default=None,
        description="族振幅上限（km）。带符号族的正负号区分北南或上下支",
    )


class HaloFamilyShape(_LibrationFamilyShape):
    """Halo 族延拓形状参数。"""

    orbit_type: Literal["halo"] = Field(default="halo", description="轨道族：Halo")
    max_amplitude_km: float | None = Field(
        default=None, description="族振幅上限（km），带符号区分北族与南族"
    )
    sampling_mode: str | None = Field(default=None, description="采样规则，Halo 固定为 natural-z0")


class NrhoFamilyShape(_LibrationFamilyShape):
    """NRHO 族延拓形状参数。"""

    orbit_type: Literal["nrho"] = Field(default="nrho", description="轨道族：NRHO")
    north_south: int | None = Field(
        default=None, ge=1, le=2, description="北/南族：1=北，2=南，缺省 2"
    )
    perilune_height_max_km: float | None = Field(
        default=None, description="族成员近月点高度上限（km）"
    )
    continuation_direction: str | None = Field(
        default=None, description="延拓方向，NRHO 固定为 toward-moon"
    )
    sampling_mode: str | None = Field(
        default=None, description="采样规则，NRHO 固定为 halo-segment"
    )


class AxialFamilyShape(_LibrationFamilyShape):
    """Axial 族延拓形状参数。"""

    orbit_type: Literal["axial"] = Field(default="axial", description="轨道族：Axial")
    max_amplitude_km: float | None = Field(
        default=None, description="族振幅上限（km），带符号区分上下族"
    )
    continuation_direction: str | None = Field(
        default=None, description="延拓方向，Axial 固定为 increase-amplitude"
    )
    sampling_mode: str | None = Field(default=None, description="采样规则，Axial 固定为 fixed-vz0")


class LyapunovFamilyShape(_LibrationFamilyShape):
    """Lyapunov 族延拓形状参数。"""

    orbit_type: Literal["lyapunov"] = Field(default="lyapunov", description="轨道族：Lyapunov")
    min_amplitude_km: float | None = Field(
        default=None, description="族振幅下限（km），一个周期内 max|y|"
    )
    max_amplitude_km: float | None = Field(
        default=None, description="族振幅上限（km），一个周期内 max|y|"
    )
    continuation_direction: str | None = Field(
        default=None, description="延拓方向：increase-amplitude 或 decrease-amplitude"
    )
    sampling_mode: str | None = Field(
        default=None, description="采样规则，Lyapunov 固定为 natural-amplitude"
    )


class VerticalFamilyShape(_LibrationFamilyShape):
    """Vertical 族延拓形状参数。"""

    orbit_type: Literal["vertical"] = Field(default="vertical", description="轨道族：Vertical")
    max_amplitude_km: float | None = Field(
        default=None, description="族振幅上限（km），带符号区分上下族"
    )
    continuation_direction: str | None = Field(
        default=None, description="延拓方向，Vertical 固定为 increase-amplitude"
    )
    sampling_mode: str | None = Field(
        default=None, description="采样规则，Vertical 固定为 fixed-vz0"
    )


class LissajousFamilyShape(_LibrationFamilyShape):
    """共线点与三角点 Lissajous 族形状参数。"""

    orbit_type: Literal["lissajous"] = Field(
        default="lissajous", description="轨道族：Lissajous（L1 到 L5）"
    )
    amplitude_in_km: float | None = Field(default=None, gt=0.0, description="面内振幅（km）")
    amplitude_out_km: float | None = Field(default=None, gt=0.0, description="面外振幅（km）")
    phase_in: float | None = Field(default=None, ge=0.0, le=1.0, description="面内初始相位（0~1）")
    phase_out: float | None = Field(default=None, ge=0.0, le=1.0, description="面外初始相位（0~1）")
    sampling_mode: str | None = Field(
        default=None, description="采样规则，Lissajous 固定为 linear-amplitudes"
    )


class _TriangularPeriodicFamilyShape(_LibrationFamilyShape):
    min_amplitude_km: float | None = Field(default=None, description="族振幅下限（km）")
    max_amplitude_km: float | None = Field(default=None, description="族振幅上限（km）")
    continuation_direction: str | None = Field(
        default=None, description="延拓方向：decrease-x0 或 increase-x0"
    )
    sampling_mode: str | None = Field(
        default=None, description="采样规则，三角周期族固定为 full-period-pal"
    )
    match_tolerance_km: float | None = Field(
        default=None, gt=0.0, description="振幅上限匹配容差（km）"
    )


class ShortPeriodOrbitFamilyShape(_TriangularPeriodicFamilyShape):
    """短周期轨道族形状参数。"""

    orbit_type: Literal["short_period_orbit"] = Field(
        default="short_period_orbit", description="轨道族：三角点短周期轨道"
    )


class LongPeriodOrbitFamilyShape(_TriangularPeriodicFamilyShape):
    """长周期轨道族形状参数。"""

    orbit_type: Literal["long_period_orbit"] = Field(
        default="long_period_orbit", description="轨道族：三角点长周期轨道"
    )


class HorseshoeFamilyShape(_TriangularPeriodicFamilyShape):
    """马蹄轨道族形状参数。"""

    orbit_type: Literal["horseshoe"] = Field(
        default="horseshoe", description="轨道族：三角点马蹄轨道"
    )


class DroFamilyShape(_AmplitudeRangeFamilyShape):
    """DRO 族延拓形状参数。"""

    orbit_type: Literal["dro"] = Field(default="dro", description="轨道族：DRO")
    sampling_mode: str | None = Field(default=None, description="采样规则，DRO 固定为 natural-x0")


class DirectProgradeOrbitFamilyShape(_AmplitudeRangeFamilyShape):
    """direct_prograde_orbit 族延拓形状参数。"""

    orbit_type: Literal["direct_prograde_orbit"] = Field(
        default="direct_prograde_orbit", description="轨道族：月心顺行周期轨道"
    )
    continuation_direction: str | None = Field(
        default=None, description="延拓方向：decrease-x0 或 increase-x0"
    )
    sampling_mode: str | None = Field(
        default=None, description="采样规则，direct_prograde_orbit 固定为 natural-x0"
    )


class LowLunarOrbitFamilyShape(_AmplitudeRangeFamilyShape):
    """低月轨族延拓形状参数。"""

    orbit_type: Literal["low_lunar_orbit"] = Field(
        default="low_lunar_orbit", description="轨道族：低月轨"
    )
    direction: str | None = Field(
        default=None, description="方向：prograde 或 retrograde，缺省 prograde"
    )
    sampling_mode: str | None = Field(default=None, description="采样规则，低月轨固定为 natural-x0")


class ResonantOrbitFamilyShape(_AmplitudeRangeFamilyShape):
    """恒星共振轨道族延拓形状参数。"""

    orbit_type: Literal["resonant_orbit"] = Field(
        default="resonant_orbit", description="轨道族：恒星共振轨道"
    )
    resonance_p: int | None = Field(default=None, ge=1, description="卫星侧共振整数 p")
    resonance_q: int | None = Field(default=None, ge=1, description="月球侧共振整数 q")
    resonance_direction: str | None = Field(
        default=None, description="共振方向：prograde/retrograde，缺省 prograde"
    )
    sampling_mode: str | None = Field(
        default=None, description="采样规则，共振轨道固定为 natural-x0"
    )


class _PeriodDoublingFamilyShape(_LibrationFamilyShape):
    north_south: int | None = Field(
        default=None, ge=1, le=2, description="北/南族：1=北，2=南，缺省 1"
    )
    min_x0_km: float | None = Field(default=None, description="族参数窗口下界（km）")
    max_x0_km: float | None = Field(default=None, description="族参数窗口上界（km）")
    continuation_direction: str | None = Field(
        default=None, description="延拓方向：increase-x0 或 decrease-x0"
    )
    sampling_mode: str | None = Field(
        default=None, description="采样规则，周期倍化族固定为 bifurcation-pal"
    )


class FigureEightFamilyShape(_PeriodDoublingFamilyShape):
    """8 字形周期倍化族形状参数。"""

    orbit_type: Literal["figure_eight"] = Field(
        default="figure_eight", description="轨道族：L2 8 字形周期倍化族"
    )


class RingFamilyShape(_PeriodDoublingFamilyShape):
    """0 形周期倍化族形状参数。"""

    orbit_type: Literal["ring"] = Field(default="ring", description="轨道族：L2 0 形周期倍化族")


OrbitFamilyShape = Annotated[
    HaloFamilyShape
    | NrhoFamilyShape
    | AxialFamilyShape
    | LyapunovFamilyShape
    | VerticalFamilyShape
    | LissajousFamilyShape
    | ShortPeriodOrbitFamilyShape
    | LongPeriodOrbitFamilyShape
    | HorseshoeFamilyShape
    | DroFamilyShape
    | DirectProgradeOrbitFamilyShape
    | LowLunarOrbitFamilyShape
    | ResonantOrbitFamilyShape
    | FigureEightFamilyShape
    | RingFamilyShape,
    Field(discriminator="orbit_type"),
]

_FAMILY_SHAPE_MODEL_BY_TYPE: Mapping[str, type[_FamilyShapeBase]] = MappingProxyType(
    {
        "halo": HaloFamilyShape,
        "nrho": NrhoFamilyShape,
        "axial": AxialFamilyShape,
        "lyapunov": LyapunovFamilyShape,
        "vertical": VerticalFamilyShape,
        "lissajous": LissajousFamilyShape,
        "short_period_orbit": ShortPeriodOrbitFamilyShape,
        "long_period_orbit": LongPeriodOrbitFamilyShape,
        "horseshoe": HorseshoeFamilyShape,
        "dro": DroFamilyShape,
        "direct_prograde_orbit": DirectProgradeOrbitFamilyShape,
        "low_lunar_orbit": LowLunarOrbitFamilyShape,
        "resonant_orbit": ResonantOrbitFamilyShape,
        "figure_eight": FigureEightFamilyShape,
        "ring": RingFamilyShape,
    }
)


class ResolvedOrbitFamilySpec(_ApiModel):
    """`design_orbit` 的 `orbit_family` 任务参数。

    公开参数用平动点统一术语（``libration_point``，1=L1 … 5=L5），由
    ``design_orbit`` 映射到各族算法参数。按 ``orbit_type`` 分派校验取值域
    （与 ``OrbitDesignTaskRequest`` 同构）：共线族中 halo、nrho、axial 与
    vertical 仅 L1/L2，lyapunov 支持 L1/L2/L3，lissajous 支持 L1 到 L5，
    三角族（short_period_orbit、long_period_orbit、horseshoe）仅 L4/L5，
    dro、direct_prograde_orbit 与 low_lunar_orbit 是月心族、resonant_orbit 是
    地心族，均不绑定平动点（请求不得携带 ``libration_point``）。周期倍化两族
    （figure_eight/ring）仅 L2，族参数
    是成员最大 x 垂直 y=0 穿越点的 x 坐标。十五族均已实现：周期族返回
    严格周期成员，Lissajous 返回拟周期有界轨迹的参数采样（族上显式标注
    quasi-periodic）。

    按族适用的字段：

    - halo/axial/vertical：``max_amplitude_km`` （带符号，区分北/南或上/下族）
    - lyapunov：振幅上下限（一个周期内 ``max|y|``，km）与
      ``continuation_direction``（increase-amplitude 或 decrease-amplitude）
    - nrho：``north_south``、``perilune_height_max_km``、``continuation_direction``
    - lissajous：``amplitude_in_km``、``amplitude_out_km``、``phase_in``、``phase_out``。
      L4/L5 的面内振幅按成员线性扫描，面外振幅固定
    - short_period_orbit/long_period_orbit/horseshoe：振幅上下限、延拓方向与 ``match_tolerance_km``
    - dro/direct_prograde_orbit：振幅上下限（距月心距离 min/max 均值，km）
    - direct_prograde_orbit 另用 ``continuation_direction``（decrease-x0 或 increase-x0）
    - low_lunar_orbit：振幅上下限与 ``direction``（prograde 或 retrograde）。
      顺行复用 direct_prograde_orbit、逆行复用 dro 的低端延拓，采样规则固定 natural-x0
    - resonant_orbit：``resonance_p``/``resonance_q``/``resonance_direction`` + 振幅
      上下限（距地心距离 min/max 均值，km）
    - figure_eight/ring：``north_south``、``min_x0_km``/``max_x0_km``
      （族参数即最大 x 垂直穿越的 x 坐标窗口，km）与 ``continuation_direction``

    ``sampling_mode`` 显式登记各族固定的首版采样规则。传入其他规则会
    结构化拒绝，而不是静默改用默认算法。
    """

    orbit_type: str = Field(description=f"族类型：{_FAMILY_TYPE_VALUES_TEXT}")
    libration_point: int | None = Field(
        default=None,
        ge=1,
        le=5,
        description="平动点编号：1=L1 … 5=L5，缺省按族填默认。"
        "dro、direct_prograde_orbit、low_lunar_orbit 与 resonant_orbit 不用",
    )
    max_amplitude_km: float | None = Field(
        default=None,
        description="族振幅上限（km）。halo/axial/vertical 带符号区分北/南（上/下）族，"
        "short_period_orbit/long_period_orbit/horseshoe 为正值（距 L4/L5 径向距离 min/max 均值），"
        "dro/direct_prograde_orbit/low_lunar_orbit 为距月心距离 min/max 均值，"
        "lyapunov 为一个周期内 max|y|",
    )
    min_amplitude_km: float | None = Field(
        default=None,
        description="族振幅下限（km），仅 short_period_orbit、long_period_orbit、"
        "horseshoe、dro、direct_prograde_orbit、low_lunar_orbit、resonant_orbit 与"
        "lyapunov 用。lyapunov 为一个周期内 max|y|",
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
    north_south: int | None = Field(
        default=None, ge=1, le=2, description="北/南族：1=北，2=南。仅 nrho/figure_eight/ring 用"
    )
    min_x0_km: float | None = Field(
        default=None,
        description="族参数窗口下界（km），仅 figure_eight/ring 用。族参数为成员"
        "最大 x 垂直 y=0 穿越点的 x 坐标，延拓自分岔种子连续行走，链上"
        "早于窗口的成员不收集、种子成员保留",
    )
    max_x0_km: float | None = Field(
        default=None,
        description="族参数窗口上界（km），仅 figure_eight/ring 用。链走出窗口远端即停",
    )
    perilune_height_max_km: float | None = Field(
        default=None,
        description="族成员近月点高度上限（km），仅 nrho 用",
    )
    amplitude_in_km: float | None = Field(
        default=None,
        gt=0.0,
        description="面内振幅上限（km），仅 lissajous 用。L4/L5 成员按面内振幅线性扫描"
        "（均分给短周期与长周期模态），记录的播种振幅可能小于非线性传播后的实际面内"
        "偏离。L1/L2/L3 成员同时线性缩放面内与面外振幅",
    )
    amplitude_out_km: float | None = Field(
        default=None,
        gt=0.0,
        description="面外振幅（km），仅 lissajous 用。L4/L5 为全体成员固定的面外振幅，"
        "L1/L2/L3 为面外振幅上限",
    )
    phase_in: float | None = Field(
        default=None, ge=0.0, le=1.0, description="面内初始相位（0~1），仅 lissajous 用"
    )
    phase_out: float | None = Field(
        default=None, ge=0.0, le=1.0, description="面外初始相位（0~1），仅 lissajous 用"
    )
    direction: str | None = Field(
        default=None,
        description="方向：prograde/retrograde，仅 low_lunar_orbit 用。缺省 prograde。"
        "顺行复用 direct_prograde_orbit 低端延拓，逆行复用 dro 低端延拓",
    )
    continuation_direction: str | None = Field(
        default=None,
        description="延拓方向：nrho=toward-moon、axial/vertical=increase-amplitude、"
        "lyapunov=increase-amplitude 或 decrease-amplitude（两值只决定先收集哪一侧，"
        "成员集合与族序相同）、"
        "short_period_orbit、long_period_orbit、horseshoe、direct_prograde_orbit、"
        "figure_eight 与 ring=decrease-x0 或 increase-x0",
    )
    sampling_mode: str | None = Field(
        default=None,
        description="采样规则：natural-z0/halo-segment/fixed-vz0/natural-amplitude/"
        "natural-x0/linear-amplitudes/full-period-pal/bifurcation-pal。按族固定",
    )
    match_tolerance_km: float | None = Field(
        default=None,
        gt=0.0,
        description="振幅上限匹配容差（km），仅 short_period_orbit/long_period_orbit/horseshoe 用",
    )
    n_orbits: int = Field(
        default=50,
        ge=1,
        description="族成员数量上限。延拓族包含种子或首个命中范围的成员",
    )

    @classmethod
    def valid_ranges(
        cls, orbit_type: str, *, libration_point: int | None = None
    ) -> dict[str, NumericRange]:
        """返回指定族和上下文下适用的条件数值范围。"""
        if not isinstance(orbit_type, str):
            raise ValueError(f"orbit_type 必须为字符串，当前 {orbit_type!r}")
        selection = orbit_type
        if selection not in _FAMILY_LIBRATION_POINT_RANGES:
            raise ValueError(f"不支持的 orbit_type: {orbit_type!r}")
        allowed = _FAMILY_LIBRATION_POINT_RANGES[selection]
        ranges: dict[str, NumericRange] = {}
        point: int | None = None
        if allowed:
            ranges["libration_point"] = NumericRange(min(allowed), max(allowed))
            point = (
                _FAMILY_DEFAULT_LIBRATION_POINT[selection]
                if libration_point is None
                else libration_point
            )
            if point not in allowed:
                raise ValueError(
                    f"{selection} libration_point 必须为 {sorted(allowed)}，当前 {point!r}"
                )
        elif libration_point is not None:
            # 月心族（dro/direct_prograde_orbit/low_lunar_orbit）不绑定平动点，
            # 显式携带即为跨族字段
            raise ValueError(f"{selection} 不绑定平动点，请求不得携带 libration_point")
        if selection == "halo":
            assert point is not None  # halo 必有平动点
            limit_km = _HALO_FIXED_Z0_LIMIT_KM[point]
            ranges["max_amplitude_km"] = NumericRange(-limit_km, limit_km, excluded_values=(0.0,))
        elif selection == "nrho":
            ranges["north_south"] = NumericRange(1, 2)
            ranges["perilune_height_max_km"] = NumericRange(1000.0, 40000.0)
        elif selection == "axial":
            ranges["max_amplitude_km"] = NumericRange(-60000.0, 60000.0, excluded_values=(0.0,))
        elif selection == "lyapunov":
            assert point is not None
            amplitude_range = NumericRange(*_LYAPUNOV_FAMILY_AMPLITUDE_ENVELOPE_KM[point])
            ranges["min_amplitude_km"] = amplitude_range
            ranges["max_amplitude_km"] = amplitude_range
        elif selection == "vertical":
            assert point is not None  # vertical 必绑定平动点
            limit = _VERTICAL_AMPLITUDE_ENVELOPE_KM[point]
            ranges["max_amplitude_km"] = NumericRange(-limit, limit, excluded_values=(0.0,))
        elif selection == "lissajous":
            if point in (4, 5):
                # 三角点族生成按 CR3BP 有界性扫描标定，与设计侧
                # 星历修正包络分开。
                amp_range = NumericRange(
                    *_TRIANGULAR_LISSAJOUS_FAMILY_AMPLITUDE_ENVELOPE_KM,
                    minimum_inclusive=False,
                )
            elif point == 3:
                # 共线点与 OrbitDesignTaskRequest 的 Lissajous 振幅包络一致
                amp_range = NumericRange(0.0, 100000.0, minimum_inclusive=False)
            else:
                amp_range = NumericRange(0.0, 7600.0, minimum_inclusive=False)
            ranges["amplitude_in_km"] = amp_range
            ranges["amplitude_out_km"] = amp_range
            ranges["phase_in"] = NumericRange(0.0, 1.0)
            ranges["phase_out"] = NumericRange(0.0, 1.0)
        elif selection == "dro":
            # 族生成按 CR3BP 族覆盖标定。轨道设计的振幅包络
            # 另按星历修正可达域标定，两者不共用同一个上限。
            amp_range = NumericRange(1737.0, 480000.0)
            ranges["min_amplitude_km"] = amp_range
            ranges["max_amplitude_km"] = amp_range
        elif selection == "direct_prograde_orbit":
            # 族生成按主族单圈分支的 CR3BP 覆盖标定，与设计侧 27000 km
            # 上限分开（#861）。
            amp_range = NumericRange(1737.0, 27500.0)
            ranges["min_amplitude_km"] = amp_range
            ranges["max_amplitude_km"] = amp_range
        elif selection == "low_lunar_orbit":
            amp_range = NumericRange(*_LOW_LUNAR_FAMILY_AMPLITUDE_ENVELOPE_KM)
            ranges["min_amplitude_km"] = amp_range
            ranges["max_amplitude_km"] = amp_range
        elif selection == "resonant_orbit":
            # 与 OrbitDesignTaskRequest 的 resonant_orbit 包络同源。不同共振比值的锚点
            # 分布不再取交集，设计者对不可达窗口收到结构化失败。
            amp_range = NumericRange(145000.0, 700000.0)
            ranges["min_amplitude_km"] = amp_range
            ranges["max_amplitude_km"] = amp_range
            ranges["resonance_p"] = NumericRange(1, 4)
            ranges["resonance_q"] = NumericRange(1, 3)
        elif selection in ("figure_eight", "ring"):
            # 族参数包络贴各自分岔与已验证段末端（#821，见包络常量注释）
            envelope = _PERIOD_DOUBLING_X0_ENVELOPE_KM[selection]
            ranges["north_south"] = NumericRange(1, 2)
            ranges["min_x0_km"] = NumericRange(*envelope)
            ranges["max_x0_km"] = NumericRange(*envelope)
        else:  # short_period_orbit/long_period_orbit/horseshoe：声明范围不得超出可达包络
            if selection == "short_period_orbit":
                amp_range = NumericRange(1737.0, 75000.0)
            elif selection == "long_period_orbit":
                amp_range = NumericRange(1000.0, 110000.0)
            else:
                amp_range = NumericRange(50000.0, 110000.0)
            ranges["min_amplitude_km"] = amp_range
            ranges["max_amplitude_km"] = amp_range
            ranges["match_tolerance_km"] = NumericRange(0.0, 5000.0, minimum_inclusive=False)
        return ranges

    @classmethod
    def valid_options(cls, orbit_type: str) -> dict[str, tuple[str, ...]]:
        """返回指定族的公开离散选项（延拓方向与采样规则）。"""
        if not isinstance(orbit_type, str):
            raise ValueError(f"orbit_type 必须为字符串，当前 {orbit_type!r}")
        selection = orbit_type
        try:
            return dict(_FAMILY_OPTION_VALUES[selection])
        except KeyError as exc:
            raise ValueError(f"不支持的 orbit_type: {orbit_type!r}") from exc

    @classmethod
    def valid_range_contexts(cls) -> tuple[tuple[str, int | None], ...]:
        """全量导出条件值域用的 (orbit_type, libration_point) 键集。

        绑定平动点的族逐点展开。不绑平动点的族（dro、direct_prograde_orbit、
        low_lunar_orbit、resonant_orbit）point 为 None。
        """
        contexts: list[tuple[str, int | None]] = []
        for family, points in _FAMILY_LIBRATION_POINT_RANGES.items():
            if points:
                contexts.extend((family, point) for point in points)
            else:
                contexts.append((family, None))
        return tuple(contexts)

    @classmethod
    def field_units(cls) -> Mapping[str, str]:
        """族生成条件字段的单位表，未列出者为无量纲或计数值。"""
        return _FAMILY_FIELD_UNITS

    @model_validator(mode="after")
    def _validate_orbit_type(self) -> ResolvedOrbitFamilySpec:
        sel = self.orbit_type
        if sel not in _FAMILY_LIBRATION_POINT_RANGES:
            raise ValueError(
                f"orbit_type 必须为 {'/'.join(_FAMILY_LIBRATION_POINT_RANGES)}，当前 {sel!r}"
            )
        invalid_fields = (
            self.model_fields_set - _FAMILY_COMMON_FIELDS - _FAMILY_SPECIFIC_FIELDS[sel]
        ) - {"kind"}
        if invalid_fields:
            names = ", ".join(sorted(invalid_fields))
            raise ValueError(f"{sel} 不适用字段：{names}")
        if _FAMILY_LIBRATION_POINT_RANGES[sel] and self.libration_point is None:
            # 月心族（dro/direct_prograde_orbit/low_lunar_orbit）不填平动点默认值。
            # 显式携带由 valid_ranges 拒绝
            self.libration_point = _FAMILY_DEFAULT_LIBRATION_POINT[sel]
        # 先经公开范围接口校验平动点取值域（越界在此被拒）
        ranges = self.valid_ranges(sel, libration_point=self.libration_point)
        options = self.valid_options(sel)
        direction_options = options.get("continuation_direction")
        if direction_options is not None:
            if self.continuation_direction is None:
                self.continuation_direction = direction_options[0]
            elif self.continuation_direction not in direction_options:
                raise ValueError(
                    f"{sel} continuation_direction 必须为 {direction_options}，"
                    f"当前 {self.continuation_direction!r}"
                )
        resonance_direction_options = options.get("resonance_direction")
        if resonance_direction_options is not None:
            if self.resonance_direction is None:
                self.resonance_direction = resonance_direction_options[0]
            elif self.resonance_direction not in resonance_direction_options:
                raise ValueError(
                    f"{sel} resonance_direction 必须为 {resonance_direction_options}，"
                    f"当前 {self.resonance_direction!r}"
                )
        direction_options = options.get("direction")
        if direction_options is not None:
            if self.direction is None:
                self.direction = direction_options[0]
            elif self.direction not in direction_options:
                raise ValueError(
                    f"{sel} direction 必须为 {direction_options}，当前 {self.direction!r}"
                )
        sampling_options = options["sampling_mode"]
        if self.sampling_mode is None:
            self.sampling_mode = sampling_options[0]
        elif self.sampling_mode not in sampling_options:
            raise ValueError(
                f"{sel} sampling_mode 必须为 {sampling_options}，当前 {self.sampling_mode!r}"
            )
        # 按族填默认值
        if sel == "halo":
            assert self.libration_point is not None  # halo 必有平动点
            if self.max_amplitude_km is None:
                self.max_amplitude_km = _HALO_DEFAULT_MAX_AMPLITUDE_KM[self.libration_point]
            if self.max_amplitude_km == 0:
                raise ValueError("max_amplitude_km 不能为 0")
        elif sel == "nrho":
            if self.north_south is None:
                self.north_south = 2
            if self.perilune_height_max_km is None:
                self.perilune_height_max_km = 20000.0
        elif sel == "axial":
            if self.max_amplitude_km is None:
                self.max_amplitude_km = 10000.0
            if self.max_amplitude_km == 0:
                raise ValueError("max_amplitude_km 不能为 0")
        elif sel == "lyapunov":
            assert self.libration_point is not None
            default_min, default_max = _LYAPUNOV_DEFAULT_AMPLITUDE_KM[self.libration_point]
            if self.min_amplitude_km is None:
                self.min_amplitude_km = default_min
            if self.max_amplitude_km is None:
                self.max_amplitude_km = default_max
        elif sel == "vertical":
            if self.max_amplitude_km is None:
                self.max_amplitude_km = 20000.0
            if self.max_amplitude_km == 0:
                raise ValueError("max_amplitude_km 不能为 0")
        elif sel == "lissajous":
            if self.amplitude_in_km is None:
                self.amplitude_in_km = 2500.0
            if self.amplitude_out_km is None:
                self.amplitude_out_km = 7500.0
            if self.phase_in is None:
                self.phase_in = 0.01
            if self.phase_out is None:
                self.phase_out = 0.55
        elif sel == "dro":
            if self.min_amplitude_km is None:
                self.min_amplitude_km = 2000.0
            if self.max_amplitude_km is None:
                self.max_amplitude_km = 60000.0
        elif sel == "direct_prograde_orbit":
            if self.min_amplitude_km is None:
                self.min_amplitude_km = 2000.0
            if self.max_amplitude_km is None:
                self.max_amplitude_km = 27000.0
        elif sel == "low_lunar_orbit":
            if self.min_amplitude_km is None:
                self.min_amplitude_km = 4000.0
            if self.max_amplitude_km is None:
                self.max_amplitude_km = 11000.0
        elif sel == "resonant_orbit":
            if self.resonance_p is None:
                self.resonance_p = 3
            if self.resonance_q is None:
                self.resonance_q = 1
            assert self.resonance_direction is not None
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
            if self.min_amplitude_km is None:
                self.min_amplitude_km = 145000.0
            if self.max_amplitude_km is None:
                self.max_amplitude_km = 700000.0
        elif sel in ("figure_eight", "ring"):
            if self.north_south is None:
                self.north_south = 1
            envelope = _PERIOD_DOUBLING_X0_ENVELOPE_KM[sel]
            if self.min_x0_km is None:
                self.min_x0_km = envelope[0]
            if self.max_x0_km is None:
                self.max_x0_km = envelope[1]
        else:  # short_period_orbit/long_period_orbit/horseshoe
            if self.min_amplitude_km is None:
                self.min_amplitude_km = 50000.0 if sel == "horseshoe" else 2000.0
            if self.max_amplitude_km is None:
                self.max_amplitude_km = (
                    110000.0 if sel in ("long_period_orbit", "horseshoe") else 60000.0
                )
            if self.match_tolerance_km is None:
                self.match_tolerance_km = 50.0 if sel == "horseshoe" else 20.0
        # 用公开范围接口校验取值（校验器与接口共用一份规则）
        for field, numeric_range in ranges.items():
            value = getattr(self, field)
            if value is not None and not numeric_range.contains(value):
                raise ValueError(
                    f"{sel} {field} 应在 {numeric_range.format_interval()}，实际 {value}"
                )
        if sel in (
            "short_period_orbit",
            "long_period_orbit",
            "horseshoe",
            "dro",
            "direct_prograde_orbit",
            "low_lunar_orbit",
            "resonant_orbit",
            "lyapunov",
        ):
            assert self.min_amplitude_km is not None
            assert self.max_amplitude_km is not None
            if self.min_amplitude_km >= self.max_amplitude_km:
                raise ValueError(
                    f"{sel} min_amplitude_km 必须小于 max_amplitude_km，"
                    f"当前 {self.min_amplitude_km} >= {self.max_amplitude_km}"
                )
        if sel in ("figure_eight", "ring"):
            assert self.min_x0_km is not None
            assert self.max_x0_km is not None
            if self.min_x0_km >= self.max_x0_km:
                raise ValueError(
                    f"{sel} min_x0_km 必须小于 max_x0_km，当前 {self.min_x0_km} >= {self.max_x0_km}"
                )
        return self


class OrbitFamilySpec(_ApiModel):
    """驻留轨道族延拓的扁平参数容器。

    公开构造使用 ``family`` 中的族形状模型与 ``n_orbits``。为兼容已有扫描
    与基线脚本，也接受把 ``orbit_type`` 与同族字段平铺在顶层的构造方式，
    但跨族字段会被拒绝并被拆成对应形状模型。
    """

    family: OrbitFamilyShape = Field(description="按 orbit_type 判别的族形状参数")
    n_orbits: int = Field(
        default=50,
        ge=1,
        description="族成员数量上限",
    )

    @model_validator(mode="before")
    @classmethod
    def _pack_flat_input(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        values = dict(data)
        if "family" in values:
            extra = set(values) - {"family", "n_orbits", "kind"}
            if extra:
                names = ", ".join(sorted(extra))
                raise ValueError(f"不能同时给出 family 与顶层族字段：{names}")
            values.pop("kind", None)
            return values
        if "orbit_type" not in values:
            raise ValueError("缺少 orbit_type 或 family")
        selection = values.pop("orbit_type")
        if not isinstance(selection, str) or selection not in _FAMILY_SHAPE_MODEL_BY_TYPE:
            raise ValueError(f"orbit_type 不受支持：{selection!r}")
        if not _FAMILY_LIBRATION_POINT_RANGES[selection] and "libration_point" in values:
            raise ValueError(f"{selection} 不绑定平动点，请求不得携带 libration_point")
        shape_fields = set(_FAMILY_SHAPE_MODEL_BY_TYPE[selection].model_fields) - {"orbit_type"}
        shape_data: dict[str, Any] = {"orbit_type": selection}
        for field in shape_fields:
            if field in values:
                shape_data[field] = values.pop(field)
        values.pop("kind", None)
        unknown = set(values) - {"n_orbits"}
        if unknown:
            names = ", ".join(sorted(unknown))
            raise ValueError(f"{selection} 不适用字段：{names}")
        values["family"] = shape_data
        return values

    @model_validator(mode="after")
    def _resolve_and_sync(self) -> OrbitFamilySpec:
        resolved = self.resolved
        shape_values = resolved.model_dump(include=set(type(self.family).model_fields))
        self.family = type(self.family).model_validate(shape_values)
        return self

    @property
    def resolved(self) -> ResolvedOrbitFamilySpec:
        """展开成算法层与旧调用点使用的扁平族参数。"""
        family_data = self.family.model_dump()
        return ResolvedOrbitFamilySpec(
            orbit_type=self.family.orbit_type,
            n_orbits=self.n_orbits,
            **{key: value for key, value in family_data.items() if key != "orbit_type"},
        )

    def __getattr__(self, name: str) -> Any:
        if name in ResolvedOrbitFamilySpec.model_fields:
            return getattr(self.resolved, name)
        raise AttributeError(name)

    @classmethod
    def valid_ranges(
        cls, orbit_type: str, *, libration_point: int | None = None
    ) -> dict[str, NumericRange]:
        return ResolvedOrbitFamilySpec.valid_ranges(orbit_type, libration_point=libration_point)

    @classmethod
    def valid_options(cls, orbit_type: str) -> dict[str, tuple[str, ...]]:
        return ResolvedOrbitFamilySpec.valid_options(orbit_type)

    @classmethod
    def valid_range_contexts(cls) -> tuple[tuple[str, int | None], ...]:
        return ResolvedOrbitFamilySpec.valid_range_contexts()

    @classmethod
    def field_units(cls) -> Mapping[str, str]:
        return ResolvedOrbitFamilySpec.field_units()


class OrbitFamilyDetails(_ApiModel, OrbitFamily):
    """轨道族生成响应。

    继承 ``OrbitFamily`` 保持既有成功返回的读取接口，同时由 Pydantic 在
    ``design_orbit`` 接口上直接承载状态三元组。算法层软失败的部分成员使用同一响应。
    """

    model_config = ConfigDict(extra="forbid", arbitrary_types_allowed=True)

    status: ConvergenceState
    cause: FailureCause
    message: str
    orbits: list[Orbit]
    family_type: str | None = None
    system: Any = None
    metadata: dict[str, Any] = Field(
        default_factory=dict,
        description="族级附加元数据，键随族变化（如 ``sampling``、``amplitude_range_km``、"
        "``mode_frequencies_rad_per_tu``、``boundedness``）",
    )
    taxonomy_labels: list[str] = Field(
        default_factory=list,
        description="分类学标签：全体成员实测 primary 标签的去重集合"
        "（规范字符串）。lissajous 等不在分类学内的族为空表",
    )
    member_taxonomy_labels: list[str | None] = Field(
        default_factory=list,
        description="逐成员分类标签，与 orbits 一一对应。",
    )
    requested_members: int
    generated_members: int
    family_id: str | None = Field(
        default=None,
        description="生成批次标识：成员已逐条入库，整族经"
        " catalog_query(family_id=…) 查询。库关闭或无成员产出时为 None",
    )
    record_ids: list[str] = Field(
        default_factory=list,
        description="逐成员写入轨道库后得到的记录标识。",
    )

    def __iter__(self):
        """按 OrbitFamily 兼容语义迭代轨道成员。"""
        return iter(self.orbits)

    @model_validator(mode="after")
    def validate_result_contract(self) -> OrbitFamilyDetails:
        """校验状态组合和成员计数。"""
        ResultStatus(self.status, self.cause, self.message)
        if self.generated_members != len(self.orbits):
            raise ValueError("generated_members 必须等于 orbits 成员数")
        if self.generated_members > self.requested_members:
            raise ValueError("generated_members 不得超过 requested_members")
        return self
