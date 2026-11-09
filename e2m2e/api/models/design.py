"""任务轨道设计（design_orbit）请求/响应模型与条件值域表。"""

from __future__ import annotations

import math
import warnings
from collections.abc import Mapping
from types import MappingProxyType
from typing import Any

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
    "DesignOrbitRequest",
    "DesignOrbitResponse",
]

_GLOBAL_AMPLITUDE_OUT_RANGES = _with_global_amplitude_out(_range_map())
#: DRO 与 DPO 的轨道设计振幅包络分别标定（ADR 0061）：DRO 的 200000 km
#: 上界来自 150000 到 200000 km、5000 km 步长的标定。175000 km 到
#: 200000 km 的一年星历有界，150000 km 到 170000 km 属于逃逸带，其中
#: 160000 km 的长期传播失败直接抛 DesignNotConvergedError，其余点返回
#: DIVERGED 并发长期有界性告警。150000 km 以下未逐点复核。DPO 的
#: 27000 km 上界是 segmented 星历修正端到端实测到的最高振幅（#841）：
#: 默认两圈 14.32 天 169 秒收敛，27500 km 成员在同样两圈下分段打靶
#: 不收敛（残差 2.87e1 km）。CR3BP 族行走可走到 27752 km 的折叠极值，
#: 设计侧不声明到那里。族生成侧另有独立包络。
_DRO_RANGES = _with_global_amplitude_out(_range_map(amplitude=NumericRange(1737.0, 200000.0)))
_DPO_RANGES = _with_global_amplitude_out(_range_map(amplitude=NumericRange(1737.0, 27000.0)))
#: 低月轨振幅包络（ADR 0068 决策 5，经 #874 修订注补充标定），振幅取一个
#: 周期内距月心距离最小与最大的均值。上界 11400 km 取顺行与逆行可达窗口
#: 的交集：顺行 CR3BP 行走在 11886 km 处最大月心距 0.03099 DU 仍判低月轨，
#: 但逆行 DRO 基线在 11449.7 km 判 low_retrograde、12420.3 km 判
#: distant_retrograde，设计链路不按月心距过滤，上界须落在逆行仍判低月轨的
#: 11449.7 km 以下，取保守圆整值 11400 km。下界 5500 km 由逆行 DRO 的星历
#: 修正可达域决定：10 天弧上 5400 km 的位置残差 0.48 km 不收敛，5450 km
#: 起收敛。顺行 DPO 能走到更低与更高振幅，包络取两方向的交集。
_LOW_LUNAR_ORBIT_RANGES = _with_global_amplitude_out(
    _range_map(amplitude=NumericRange(5500.0, 11400.0))
)
_SPO_RANGES = _with_global_amplitude_out(_range_map(amplitude=NumericRange(1737.0, 200000.0)))
_LPO_RANGES = _with_global_amplitude_out(_range_map(amplitude=NumericRange(1000.0, 110000.0)))
#: RO（共振轨道）：支持的比值分布在不同偏心族与方向上，不能再用全比例
#: 交集表达共同可达域。振幅包络取内共振五个锚点、顺行外共振 1:2 与
#: 逆行 2:1 实测振幅的并集并留余量，设计时若指定振幅而族行走无法命中
#: 则诚实报错；resonance_p/q 为包围盒粗筛，合法三元组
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

#: 近地三类的设计包络（ADR 0068 决策 4）。三个字段独立给出，远地点
#: 高度、近地点高度与高椭圆判据由校验器按根数组合强制。半长轴单位为
#: km，偏心率无量纲，倾角单位为度。低地与中地的偏心率上界取高椭圆
#: 判据 0.25，不含 0.25；高椭圆的下界含 0.25。MEO 的半长轴下限由近地点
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
        "LOW_EARTH_ORBIT": MappingProxyType(
            {"semi_major_axis": 6878.137, "eccentricity": 0.0, "inclination": 97.4017}
        ),
        "MEDIUM_EARTH_ORBIT": MappingProxyType(
            {"semi_major_axis": 26560.0, "eccentricity": 0.0, "inclination": 55.0}
        ),
        "HIGHLY_ELLIPTICAL_ORBIT": MappingProxyType(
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
#: 不可达），包络取 60 000 km 的保守截断；该段内 z=0 面穿越仍由法向
#: 速度主导，分类器稳定给出 vertical_l*。0 不在域内；下界声明为可设计
#: 终点而非可达终点，实际可达下限是起链种子振幅（地月 L1 约 340 km、
#: L2 约 430 km），低于它的目标由算法层显式报错。
_VERTICAL_RANGES = _with_global_amplitude_out(
    _range_map(amplitude=NumericRange(-60000.0, 60000.0, excluded_values=(0.0,)))
)

_ORBIT_TYPE_RANGES: Mapping[str, Mapping[str, NumericRange]] = MappingProxyType(
    {
        "DRO": _DRO_RANGES,
        "DPO": _DPO_RANGES,
        "LOW_LUNAR_ORBIT": _LOW_LUNAR_ORBIT_RANGES,
        "NRHO": _with_global_amplitude_out(
            _range_map(perilune_height=NumericRange(100.0, 40000.0))
        ),
        "RO": _RO_RANGES,
        "L4": _GLOBAL_AMPLITUDE_OUT_RANGES,
        "L5": _GLOBAL_AMPLITUDE_OUT_RANGES,
        "AXIAL": _with_global_amplitude_out(_range_map(amplitude=NumericRange(-60000.0, 60000.0))),
        "VERTICAL": _VERTICAL_RANGES,
        "LYAPUNOV": _with_global_amplitude_out(_range_map(amplitude=NumericRange(5000.0, 60000.0))),
        "L4_SPO": _SPO_RANGES,
        "L5_SPO": _SPO_RANGES,
        "L4_LPO": _LPO_RANGES,
        "L5_LPO": _LPO_RANGES,
        "L4_HORSESHOE": _HORSESHOE_RANGES,
        "L5_HORSESHOE": _HORSESHOE_RANGES,
        "ELFO": _GLOBAL_AMPLITUDE_OUT_RANGES,
        "LOW_EARTH_ORBIT": _LEO_RANGES,
        "MEDIUM_EARTH_ORBIT": _MEO_RANGES,
        "HIGHLY_ELLIPTICAL_ORBIT": _HEO_RANGES,
    }
)

#: L3 Lyapunov 设计域（ADR 0067）。固定 x₀ 延拓在 L3 上扫到 500000 km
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

#: design_orbit 条件字段的单位（与范围表同住；未列出的字段为无量纲或计数值）。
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


class DesignOrbitRequest(_ApiModel):
    """任务轨道设计输入。

    统一覆盖 CR3BP 周期轨道（DRO/NRHO/Halo/Lissajous/…）、ELFO 冻结轨道
    和近地三类（低地、中地、高椭圆）。按 orbit_type 分派校验与默认值
    填充（``model_validator``）。duration 统一用秒。
    """

    orbit_type: str = Field(
        description=(
            "DRO/DPO/LOW_LUNAR_ORBIT/NRHO/HALO/LYAPUNOV/LISSAJOUS/L4/L5/AXIAL/VERTICAL/RO"
            "/L4_SPO/L5_SPO/L4_LPO/L5_LPO/L4_HORSESHOE/L5_HORSESHOE/ELFO"
            "/LOW_EARTH_ORBIT/MEDIUM_EARTH_ORBIT/HIGHLY_ELLIPTICAL_ORBIT"
        )
    )
    # CR3BP 形状参数（字段约束为跨类型全局上下限；model_validator 内按类型收紧）
    amplitude: float | None = Field(default=None, ge=-110000.0, le=700000.0)
    resonance_p: int | None = Field(
        default=None,
        ge=1,
        description="共振比卫星侧整数（p:q = 卫星:月球惯性圈数绝对值比），仅 RO 用",
    )
    resonance_q: int | None = Field(default=None, ge=1, description="共振比月球侧整数，仅 RO 用")
    resonance_direction: str | None = Field(
        default=None,
        description="共振方向：prograde/retrograde，仅 RO 用；缺省 prograde。"
        "逆行净卷绕 w=−(p+q)，顺行 w=p−q",
    )
    phase: float | None = Field(default=None, ge=0.0, le=1.0)
    direction: str | None = Field(
        default=None,
        description="方向：prograde/retrograde，仅 LOW_LUNAR_ORBIT 用；缺省 prograde。",
    )
    collinear_point: int | None = Field(
        default=None,
        ge=1,
        le=3,
        description=(
            "共线平动点编号：1=L1，2=L2，3=L3。"
            "HALO、NRHO 与 VERTICAL 仅 1、2，LYAPUNOV 与 LISSAJOUS 支持 3，"
            "AXIAL 的 L3 尚未实现"
        ),
    )
    north_south: int | None = Field(default=None, ge=1, le=2)
    amplitude_in: float | None = Field(default=None, gt=0.0, le=100000.0)
    amplitude_out: float | None = Field(default=None, gt=0.0, le=100000.0)
    phase_in: float | None = Field(default=None, ge=0.0, le=1.0)
    phase_out: float | None = Field(default=None, ge=0.0, le=1.0)
    # 共享参数
    perilune_height: float | None = Field(default=None, gt=0.0, le=40000.0)
    # ELFO 形状参数
    inclination: float | None = Field(
        default=None, ge=0.0, le=180.0, description="倾角（度），ELFO 与近地类别用"
    )
    arg_of_pericenter: float | None = Field(
        default=None, ge=0.0, lt=360.0, description="近月点幅角（度），ELFO 用，默认 270"
    )
    semi_major_axis: float | None = Field(
        default=None, gt=0.0, description="半长轴（km），ELFO 必填，近地类别有默认值"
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
            "传播时长（秒）；None 时按 orbit_type 填默认。近地三类默认"
            "86400 s，ELFO 默认 60 天，LYAPUNOV 的 L3 默认约一个周期"
            "（2400000 s），L1/L2 默认一年。DPO 与顺行低月轨按修正后的单圈周期取两圈，"
            "最多两圈，超过的请求被拒绝"
        ),
    )
    output_step: float = Field(default=3600.0, gt=0.0)
    perturbation: dict[str, int] | None = Field(default=None)
    dyb: list[float] | None = Field(default=None)
    earth_degree: int = Field(default=10, ge=2, le=120)
    moon_degree: int = Field(default=10, ge=2, le=120)
    # 修正参数
    correction_method: str = Field(
        default="two_level",
        description="星历修正方法：standard/two_level（稳定轨道，如 DRO）/segmented（"
        "不稳定轨道，全程分段打靶）。未显式指定时按族分派默认"
        "（HALO/NRHO/DPO/LYAPUNOV → segmented，顺行低月轨 → segmented，"
        "逆行低月轨与其余 CR3BP 族 → two_level）；显式传入与族冲突的值时"
        "告警并改写",
    )
    correction_revolutions: int = Field(default=1, ge=1)

    @classmethod
    def valid_ranges(
        cls, orbit_type: str, *, collinear_point: int | None = None
    ) -> dict[str, NumericRange]:
        """返回指定轨道类型和上下文下适用的条件数值范围。"""
        if not isinstance(orbit_type, str):
            raise ValueError(f"orbit_type 必须为字符串，当前 {orbit_type!r}")
        selection = orbit_type.upper()
        if selection in ("LISSAJOUS", "HALO"):
            point = 2 if collinear_point is None else collinear_point
            if point not in (1, 2, 3) or (selection == "HALO" and point == 3):
                allowed = "1、2 或 3" if selection == "LISSAJOUS" else "1 或 2"
                raise ValueError(
                    f"{selection} collinear_point 必须为 {allowed}，当前 {collinear_point!r}"
                )
            if selection == "LISSAJOUS":
                ranges = _LISSAJOUS_L3_RANGES if point == 3 else _LISSAJOUS_L1_L2_RANGES
            else:
                # L1 设计域止于固定 z0 延拓安全上界 26 908 km（0.07×特征长度，
                # 与族生成侧上限同源，#643 探测确认；族折叠点约 32674 km 在其后，
                # 折叠点后经 NRHO 路径可达）；L2 放宽到 z0 折叠顶 ≈77 787 km 内
                # 的 77 000 km
                limit = 26_908.0 if point == 1 else 77_000.0
                ranges = _with_global_amplitude_out(
                    _range_map(amplitude=NumericRange(-limit, limit))
                )
        elif selection == "LYAPUNOV":
            if collinear_point not in (None, 1, 2, 3):
                raise ValueError(
                    f"LYAPUNOV collinear_point 必须为 1、2 或 3，当前 {collinear_point!r}"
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

        无平动点条件的族 point 为 None。HALO、LISSAJOUS 与 LYAPUNOV 按
        平动点展开（HALO 为 L1/L2 两档独立域，LISSAJOUS 1/2 同表、3 独立，
        LYAPUNOV 1/2 同表、3 独立）。
        """
        contexts = [(orbit_type, None) for orbit_type in _ORBIT_TYPE_RANGES]
        return (
            *contexts,
            ("HALO", 1),
            ("HALO", 2),
            ("LISSAJOUS", 1),
            ("LISSAJOUS", 2),
            ("LISSAJOUS", 3),
            ("LYAPUNOV", 3),
        )

    @classmethod
    def field_units(cls) -> Mapping[str, str]:
        """design_orbit 条件字段的单位表；未列出者为无量纲或计数值。"""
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
    def _validate_orbit_type(self) -> DesignOrbitRequest:
        sel = self.orbit_type.upper()
        if self.direction is not None and self.direction not in ("prograde", "retrograde"):
            raise ValueError(f"direction 必须为 prograde 或 retrograde，当前 {self.direction!r}")
        if sel == "LOW_LUNAR_ORBIT" and self.direction is None:
            self.direction = "prograde"
        # duration 默认：CR3BP 1 年，ELFO 60 天。DPO 与顺行低月轨由算法层按
        # 修正后的单圈周期折算默认圈数（见 _resolve_dpo_duration），因为折算
        # 依赖振幅决定的周期，模型层拿不到；逆行低月轨沿用 DRO 的一年。
        if self.duration is None and not (
            sel == "DPO" or (sel == "LOW_LUNAR_ORBIT" and self.direction == "prograde")
        ):
            if sel == "ELFO":
                self.duration = 5184000.0
            elif sel in _EARTH_ORBIT_TYPES:
                self.duration = 86400.0
            elif sel == "LYAPUNOV" and self.collinear_point == 3:
                # L3 默认取约一个周期，与设计包络的星历标定一致。
                self.duration = 2400000.0
            else:
                self.duration = 31557600.0

        if sel in _EARTH_ORBIT_TYPES:
            self._apply_earth_orbit_defaults(sel)
            self._validate_conditional_ranges(sel)
            self._validate_earth_orbit(sel)
            return self

        if sel == "ELFO":
            if self.semi_major_axis is None:
                raise ValueError("ELFO 必须提供 semi_major_axis")
            if self.inclination is None:
                self.inclination = 75.0
            if self.arg_of_pericenter is None:
                self.arg_of_pericenter = 270.0
            if self.perilune_height is None:
                self.perilune_height = 200.0
            self._validate_conditional_ranges(sel)
            return self

        # CR3BP 类型：按类型填默认值
        if sel == "DRO":
            if self.amplitude is None:
                self.amplitude = 10000.0
            if self.phase is None:
                self.phase = 0.5001
        elif sel == "DPO":
            if self.amplitude is None:
                self.amplitude = 20000.0
            if self.phase is None:
                self.phase = 0.5001
        elif sel == "LOW_LUNAR_ORBIT":
            if self.amplitude is None:
                self.amplitude = 8000.0
            if self.phase is None:
                self.phase = 0.5001
        elif sel == "HALO":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.amplitude is None:
                self.amplitude = 30000.0
            if self.phase is None:
                self.phase = 0.0
            if self.collinear_point not in (1, 2):
                raise ValueError(f"HALO collinear_point 必须为 1 或 2，当前 {self.collinear_point}")
        elif sel == "NRHO":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.north_south is None:
                self.north_south = 2
            if self.perilune_height is None:
                self.perilune_height = 5000.0
            if self.phase is None:
                self.phase = 0.5
            if self.collinear_point not in (1, 2):
                raise ValueError(f"NRHO collinear_point 必须为 1 或 2，当前 {self.collinear_point}")
        elif sel == "LISSAJOUS":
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
        elif sel in ("L4", "L5"):
            if self.amplitude_in is None:
                self.amplitude_in = 8000.0
            if self.amplitude_out is None:
                self.amplitude_out = 6000.0
            if self.phase_in is None:
                self.phase_in = 0.0
            if self.phase_out is None:
                self.phase_out = 0.0
        elif sel == "LYAPUNOV":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.amplitude is None:
                self.amplitude = 10000.0 if self.collinear_point == 3 else 12000.0
            if self.phase is None:
                self.phase = 0.0
            if self.collinear_point not in (1, 2, 3):
                raise ValueError(
                    f"LYAPUNOV collinear_point 必须为 1、2 或 3，当前 {self.collinear_point}"
                )
        elif sel == "AXIAL":
            if self.collinear_point is None:
                self.collinear_point = 2
            if self.amplitude is None:
                self.amplitude = 5000.0
            if self.phase is None:
                self.phase = 0.0
        elif sel == "VERTICAL":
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
                    f"VERTICAL collinear_point 必须为 1 或 2，当前 {self.collinear_point}"
                )
        elif sel in ("L4_SPO", "L5_SPO"):
            if self.amplitude is None:
                self.amplitude = 10000.0
            if self.phase is None:
                self.phase = 0.0
        elif sel in ("L4_LPO", "L5_LPO"):
            if self.amplitude is None:
                self.amplitude = 50000.0
            if self.phase is None:
                self.phase = 0.0
        elif sel in ("L4_HORSESHOE", "L5_HORSESHOE"):
            if self.amplitude is None:
                self.amplitude = 100000.0
            if self.phase is None:
                self.phase = 0.0
        elif sel == "RO":
            if self.resonance_p is None:
                self.resonance_p = 3
            if self.resonance_q is None:
                self.resonance_q = 1
            if self.resonance_direction is None:
                self.resonance_direction = "prograde"
            if self.resonance_direction not in RO_RESONANCE_DIRECTIONS:
                raise ValueError(
                    f"RO resonance_direction 必须为 {'/'.join(RO_RESONANCE_DIRECTIONS)}，"
                    f"当前 {self.resonance_direction!r}"
                )
            if (
                self.resonance_p,
                self.resonance_q,
                self.resonance_direction,
            ) not in RO_SUPPORTED_RESONANCES:
                raise ValueError(
                    f"RO 共振比 {self.resonance_p}:{self.resonance_q}"
                    f"（{self.resonance_direction}）不支持；"
                    f"支持 {ro_supported_text()}（p:q = 卫星:月球惯性圈数比）"
                )
            # amplitude 缺省保持 None：返回精确成员（会合系周期恰为
            # 2πq，即 q 个恒星月内惯性绕地 p 圈）。
            if self.phase is None:
                self.phase = 0.0
        else:
            raise ValueError(
                f"orbit_type 必须为 DRO/DPO/LOW_LUNAR_ORBIT"
                f"/NRHO/HALO/LYAPUNOV/LISSAJOUS/L4/L5/AXIAL/VERTICAL/RO"
                f"/L4_SPO/L5_SPO/L4_LPO/L5_LPO/L4_HORSESHOE/L5_HORSESHOE/ELFO"
                f"/LOW_EARTH_ORBIT/MEDIUM_EARTH_ORBIT/HIGHLY_ELLIPTICAL_ORBIT，当前 {sel!r}"
            )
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
        远地点高度分档与分类器共用 ``earth_orbit_class``，避免请求侧与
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

        未显式指定时静默分派默认值；显式传入与族冲突的值时告警后改写
        （不拒绝，兼容既有调用方）。请求对象经此即为事实，算法层只做
        防御检查。
        """
        if selection == "LOW_LUNAR_ORBIT":
            if self.direction == "prograde":
                self._coerce_correction_method(
                    "segmented",
                    "顺行低月轨复用 DPO 的不稳定分支，星历修正只支持 segmented",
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
        """把修正方法改写到目标值；显式冲突时先告警。"""
        if self.correction_method == target:
            return
        if "correction_method" in self.model_fields_set:
            warnings.warn(
                f"{reason}：correction_method={self.correction_method!r} 已改写为 {target!r}",
                UserWarning,
                stacklevel=3,
            )
        self.correction_method = target


class DesignOrbitResponse(ResultResponse):
    """任务轨道设计输出。

    几何字段（``mu`` / ``states`` / ``times`` / ``ephemeris``）让下游
    （画图 / 落盘 / design→control 链式）可仅依赖 Facade，不必穿透 algorithm
    层。``states`` / ``times`` 为 CR3BP 参考周期轨道（无量纲会合系），
    ``ephemeris`` 为标称星历（GCRS km / 速度 m/s + 会合系，``EphemerisTable``
    全字段）。ELFO 场景下 CR3BP/修正字段为 None/默认值，漂移字段填充。
    """

    orbit_type: str
    epoch_utc: str
    duration_day: float
    initial_state: list[float]
    cr3bp_jacobi: float
    correction_iterations: int
    correction_method: str | None = Field(
        default=None,
        description="实际执行的星历修正方法；ELFO 场景（无星历修正）为 None",
    )
    force_config: dict[str, Any]
    mu: float | None = Field(
        default=None,
        description="CR3BP 质量比 μ = m₂/(m₁+m₂)；ELFO 场景为 None",
    )
    states: list[list[float]] = Field(
        default_factory=list,
        description="CR3BP 参考周期轨道状态序列 (n,6)，无量纲会合系",
    )
    taxonomy_labels: list[str] = Field(
        default_factory=list,
        description="分类学标签（ADR 0042）：对 CR3BP 参考轨道的实测多标签"
        "（规范字符串，如 halo_l2_northern）；ELFO 等无 CR3BP 场景为空表",
    )
    orbit_class: str | None = Field(
        default=None,
        description="实测轨道类别（ADR 0068）；近地与 ELFO 由传播星历判定，CR3BP 参考轨道保持 None",
    )
    times: list[float] = Field(
        default_factory=list,
        description="CR3BP 参考周期轨道时间序列 (n,)，无量纲",
    )
    ephemeris: dict[str, Any] | None = Field(
        default=None,
        description="标称星历（EphemerisTable 全字段：UTC + GCRS km/m/s + 会合系）",
    )
    drift_e: float | None = Field(default=None, description="传播弧段 Δe（仅 ELFO）")
    drift_aop_deg: float | None = Field(default=None, description="传播弧段 Δω 度（仅 ELFO）")
    drift_rp_km: float | None = Field(default=None, description="传播弧段 Δrp km（仅 ELFO）")
    secular_aop_rate_deg_per_year: float | None = Field(
        default=None, description="ω 线性拟合年漂移率（仅 ELFO）"
    )
    record_id: str | None = Field(
        default=None,
        description="产物自动入库的记录 id（ADR 0031）；库关闭或无产物时为 None",
    )
