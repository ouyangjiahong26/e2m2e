"""驻留轨道参数扫描的请求与结局模型。"""

from __future__ import annotations

import math
from collections.abc import Mapping
from types import MappingProxyType
from typing import Literal

from pydantic import Field, model_validator

from e2m2e._core.models.shared import ResultResponse, _ApiModel
from e2m2e.status import ConvergenceState, FailureCause

from .family import OrbitFamilySpec

__all__ = [
    "OrbitSweepTaskRequest",
    "OrbitSweepPointOutcome",
]

#: 驻留轨道参数扫描各族可作主参数维度的请求字段（条件取值域的单一来源）：
#: lissajous 只走二维振幅网格（能量窗口不适用），
#: 其余族一维振幅/近月点维度与能量窗口二选一。
_SWEEP_GRID_DIMENSIONS: Mapping[str, frozenset[str]] = MappingProxyType(
    {
        "halo": frozenset({"max_amplitudes_km", "jacobi_windows"}),
        "nrho": frozenset({"perilune_heights_max_km", "jacobi_windows"}),
        "axial": frozenset({"max_amplitudes_km", "jacobi_windows"}),
        "lyapunov": frozenset({"max_amplitudes_km", "jacobi_windows"}),
        "vertical": frozenset({"max_amplitudes_km"}),
        "lissajous": frozenset({"amplitude_ins_km", "amplitude_outs_km"}),
        "short_period_orbit": frozenset({"max_amplitudes_km", "jacobi_windows"}),
        "long_period_orbit": frozenset({"max_amplitudes_km", "jacobi_windows"}),
        "horseshoe": frozenset({"max_amplitudes_km", "jacobi_windows"}),
        "direct_prograde_orbit": frozenset({"max_amplitudes_km", "family_requests"}),
        "dro": frozenset({"family_requests"}),
        "low_lunar_orbit": frozenset({"family_requests"}),
        "resonant_orbit": frozenset({"family_requests"}),
        "figure_eight": frozenset({"family_requests"}),
        "ring": frozenset({"family_requests"}),
    }
)

_SWEEP_TYPE_VALUES_TEXT = "/".join(_SWEEP_GRID_DIMENSIONS)


class OrbitSweepTaskRequest(_ApiModel):
    """参数空间扫描批量生成并入库（编排复用 Rust 族生成）。

    扫描网格 = 族 × 平动点 × 主参数维度。主参数维度三选一（同传报错）：

    - 一维主参数：halo、axial、lyapunov、vertical、short_period_orbit、
      long_period_orbit、horseshoe 与 direct_prograde_orbit 扫
      ``max_amplitudes_km``，nrho 扫 ``perilune_heights_max_km``。
      direct_prograde_orbit 是月心族，不带平动点维度。
    - 能量（Jacobi）窗口：``jacobi_windows``。同一（族、平动点）只走
      一次延拓 trace（族延拓范围取各族默认），各窗口成员分别成记录，
      记录 jacobi 包络落在窗口内。窗口零成员时该点无记录、结局可查。
    - lissajous 二维振幅网格：``amplitude_ins_km`` × ``amplitude_outs_km``
      笛卡尔积逐点采样（相位取请求默认值）。能量窗口不适用于 lissajous
      （其族生成是参数采样而非延拓 trace）、direct_prograde_orbit
      （月心族无平动点）与 vertical（族生成未提供窗口筛选入口）。

    部分参数点失败时已产出的记录保留（软失败语义）。
    """

    kind: Literal["orbit_sweep"] = Field(
        default="orbit_sweep",
        description="设计任务种类：驻留轨道参数扫描",
    )
    orbit_types: list[str] = Field(
        default_factory=list,
        description=f"族集合：{_SWEEP_TYPE_VALUES_TEXT}",
    )
    family_requests: list[OrbitFamilySpec] | None = Field(
        default=None,
        min_length=1,
        description=(
            "直接给出已校验的族任务。每项携带完整族参数和默认平动点，"
            "因此可扫描全部十五个族，并与族延拓使用同一套校验。"
        ),
    )
    libration_points: list[int] | None = Field(
        default=None,
        description="平动点集合。缺省按各族默认（共线 L2、三角 L4）。"
        "direct_prograde_orbit 不绑定平动点，不得给出",
    )
    max_amplitudes_km: list[float] | None = Field(
        default=None,
        description="族振幅上限网格（km）。halo/axial/vertical 带符号区分北/南（上/下）族。"
        "lyapunov 为正值（一个周期内 max|y|）。"
        "short_period_orbit、long_period_orbit、horseshoe、direct_prograde_orbit"
        "与 lyapunov 的下限取各族默认",
    )
    perilune_heights_max_km: list[float] | None = Field(
        default=None, description="近月点高度上限网格（km），仅 nrho 用"
    )
    jacobi_windows: list[list[float]] | None = Field(
        default=None,
        min_length=1,
        description="能量（Jacobi）窗口网格 [[min, max], ...]，边界包含。"
        "与 max_amplitudes_km/perilune_heights_max_km 互斥。lissajous 不适用",
    )
    amplitude_ins_km: list[float] | None = Field(
        default=None,
        min_length=1,
        description="lissajous 面内振幅网格（km）。须与 amplitude_outs_km 同给，与其他网格维度互斥",
    )
    amplitude_outs_km: list[float] | None = Field(
        default=None,
        min_length=1,
        description="lissajous 面外振幅网格（km）。须与 amplitude_ins_km 同给",
    )
    n_orbits: int = Field(default=20, ge=1, description="每点族成员数量上限")

    @classmethod
    def supported_grid_dimensions(cls, orbit_type: str) -> tuple[str, ...]:
        """返回该族可作为扫描主参数维度的请求字段（条件取值域公开）。

        调用方不得解析错误文本或维护本地副本。
        design_orbit 的网格展开与校验共用本接口。lissajous 的两个振幅字段是
        同一维度（须同给）。其余族的 ``jacobi_windows`` 与一维振幅字段
        互斥，由请求级校验器拒绝同传。
        """
        if not isinstance(orbit_type, str):
            raise ValueError(f"orbit_type 必须为字符串，当前 {orbit_type!r}")
        try:
            return tuple(sorted(_SWEEP_GRID_DIMENSIONS[orbit_type] | {"family_requests"}))
        except KeyError as exc:
            raise ValueError(f"不支持的 orbit_type: {orbit_type!r}") from exc

    @model_validator(mode="after")
    def _validate_grid_dimensions(self) -> OrbitSweepTaskRequest:
        """主参数维度互斥与能量窗口取值域（同源规则）。"""
        amplitude_grid = (
            self.max_amplitudes_km is not None or self.perilune_heights_max_km is not None
        )
        lissajous_grid = self.amplitude_ins_km is not None or self.amplitude_outs_km is not None
        given = [
            name
            for name, present in (
                ("max_amplitudes_km/perilune_heights_max_km", amplitude_grid),
                ("jacobi_windows", self.jacobi_windows is not None),
                ("amplitude_ins_km/amplitude_outs_km", lissajous_grid),
                ("family_requests", self.family_requests is not None),
            )
            if present
        ]
        if len(given) > 1:
            raise ValueError(f"扫描主参数维度互斥：{' 与 '.join(given)} 同传，一次调用只选一个维度")
        if (self.amplitude_ins_km is None) != (self.amplitude_outs_km is None):
            raise ValueError(
                "lissajous 二维振幅网格须同时给出 amplitude_ins_km 与 amplitude_outs_km"
            )
        if self.family_requests is not None and self.orbit_types:
            raise ValueError("family_requests 与 orbit_types 不能同时给出")
        if self.family_requests is not None and self.libration_points is not None:
            raise ValueError("family_requests 与 libration_points 不能同时给出")
        if self.family_requests is not None and "n_orbits" in self.model_fields_set:
            raise ValueError("family_requests 的成员上限写在各族请求中，不能同时给出顶层 n_orbits")
        if self.family_requests is None and not self.orbit_types:
            raise ValueError("扫描需要 orbit_types 或 family_requests")
        if self.family_requests is None:
            for selection in self.orbit_types:
                dimensions = set(self.supported_grid_dimensions(selection))
                for field_name, supplied in (
                    ("max_amplitudes_km", self.max_amplitudes_km is not None),
                    ("perilune_heights_max_km", self.perilune_heights_max_km is not None),
                    ("jacobi_windows", self.jacobi_windows is not None),
                    ("amplitude_ins_km", self.amplitude_ins_km is not None),
                    ("amplitude_outs_km", self.amplitude_outs_km is not None),
                ):
                    if supplied and field_name not in dimensions:
                        raise ValueError(f"{selection} 不支持扫描维度 {field_name}")
        for window in self.jacobi_windows or ():
            valid_length = len(window) == 2
            finite = all(math.isfinite(value) for value in window)
            if not valid_length or not finite or not window[0] < window[1]:
                raise ValueError(
                    f"jacobi_windows 每项须为有限数对 [min, max] 且 min < max，当前 {window!r}"
                )
        return self


class OrbitSweepPointOutcome(_ApiModel):
    """扫描单参数点的结局：成功（含软失败）保留 family_id，硬失败保留原因。"""

    orbit_type: str
    libration_point: int | None = Field(
        description="平动点编号 1–5。月心族 direct_prograde_orbit 为空"
    )
    parameter_km: float | None = Field(
        default=None,
        description="网格点主参数值（振幅或近月点高度上限，km）。能量窗口与二维振幅点为 None",
    )
    jacobi_window: list[float] | None = Field(
        default=None, description="能量窗口点的 [min, max] Jacobi 窗口"
    )
    amplitudes_km: list[float] | None = Field(
        default=None, description="lissajous 二维网格点的 [面内, 面外] 振幅（km）"
    )
    status: ConvergenceState
    cause: FailureCause
    message: str
    family_id: str | None
    generated_members: int


class OrbitSweepDetails(ResultResponse):
    """驻留轨道参数扫描的详细结果。

    ``succeeded`` 为产出记录的参数点数（含软失败但有成员产出的点）。
    ``failed`` 为硬失败（无产出）参数点数。软失败且零成员的点两者都
    不计，其结局见 ``points`` 逐点状态。
    """

    points: list[OrbitSweepPointOutcome]
    family_ids: list[str] = Field(description="成功参数点的生成批次标识列表（成员记录逐条入库）")
    succeeded: int
    failed: int
