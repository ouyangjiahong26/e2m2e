"""转移轨道设计（transfer_design）请求/响应模型。"""

from __future__ import annotations

import math
from typing import Any, Literal

from pydantic import ConfigDict, Field, field_validator, model_validator

from e2m2e._core.models.shared import _ApiModel

from .design_results import OrbitDesignMember, OrbitDesignTaskResponse, OrbitDesignTrajectory

__all__ = [
    "BplaneTarget",
    "DepartureAsymptote",
    "GenericTransferShape",
    "HohmannTransferShape",
    "LowThrustTransferShape",
    "LunarGravityAssistTransferShape",
    "PatchedConicTransferShape",
    "TransferDesignRequest",
    "TransferShape",
    "TransferWindow",
    "WeakStabilityBoundaryTransferShape",
    "ManeuverEvent",
    "TransferCandidate",
    "BplaneInfo",
    "TransferDesignResponse",
]


class BplaneTarget(_ApiModel):
    """patched_conic 到达模式目标：月心 B-plane（Vallado 定义，#635）。

    B 平面坐标：``bdot_t_km`` 沿 T_hat = normalize(z_hat×S_hat)、``bdot_r_km`` 沿
    R_hat = S_hat×T_hat（S_hat 为入射渐近线速度方向）。``perilune_alt_km`` 为月面以上
    近月点高度。
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    perilune_alt_km: float = Field(gt=0.0, description="目标近月点高度 (km，月面以上)")
    bdot_t_km: float = Field(description="目标 B·T (km)")
    bdot_r_km: float = Field(default=0.0, description="目标 B·R (km)，默认 0")


class DepartureAsymptote(_ApiModel):
    """地球出发双曲渐近线参数化（TLI 设计入口，#635）。"""

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    rha_deg: float = Field(ge=0.0, lt=360.0, description="渐近线赤经 (deg)")
    dha_deg: float = Field(ge=-90.0, le=90.0, description="渐近线赤纬 (deg)")
    c3_km2_s2: float = Field(gt=0.0, description="C3 能量 (km^2/s^2)，双曲出发须 >0")


def _validate_tof_range(value: list[float] | None) -> list[float] | None:
    """``tof_range`` 须为有限数对 ``[min, max]`` 且 ``min < max``（#698）。"""
    if value is None:
        return None
    finite = all(math.isfinite(item) for item in value)
    if len(value) != 2 or not finite or not value[0] < value[1]:
        raise ValueError(f"tof_range 须为有限数对 [min, max] 且 min < max，当前 {value!r}")
    return value


class TransferWindow(_ApiModel):
    """全部转移任务共用的出发窗口设置。"""

    tli_epoch: Any = Field(description="TLI 历元（UTC ISO 字符串或 JD_TDB 浮点数）")
    parking_alt_km: float = Field(default=200.0, gt=0.0, description="地球停泊轨道高度 (km)")
    incl_deg: float = Field(
        default=28.5,
        ge=0.0,
        le=180.0,
        description="轨道倾角（度，patched_conic 路径不参与构造）",
    )
    flight_path_deg: float = Field(
        default=0.0,
        ge=0.0,
        le=0.0,
        description="航迹角（度，仅支持 0，patched_conic 路径不参与构造）",
    )


class _TransferShapeBase(_ApiModel):
    """转移类型形状请求基类。"""

    transfer_type: str = Field(description="转移类型")
    top_n: int | None = Field(
        default=None,
        ge=1,
        le=50,
        description="可选 top-N 可行解上限，缺省不开启",
    )


class HohmannTransferShape(_TransferShapeBase):
    """Hohmann 转移形状参数。"""

    transfer_type: Literal["hohmann"] = Field(default="hohmann", description="转移类型：Hohmann")
    target_orbit_radius_km: float | None = Field(
        default=None,
        gt=0.0,
        description="目标圆轨道地心距（km），hohmann 必需",
    )
    tof_range: list[float] | None = Field(
        default=None,
        min_length=2,
        max_length=2,
        description="飞行时间搜索窗口 [min, max]（天），须为有限数对且 min < max",
    )

    @field_validator("tof_range")
    @classmethod
    def _validate_tof(cls, value: list[float] | None) -> list[float] | None:
        return _validate_tof_range(value)


class LunarGravityAssistTransferShape(_TransferShapeBase):
    """月球借力转移形状参数。"""

    transfer_type: Literal["lunar_gravity_assist"] = Field(
        default="lunar_gravity_assist", description="转移类型：月球借力"
    )
    target_ephemeris: Any = Field(
        default=None,
        description="目标星历，要求会合旋转系物理单位状态",
    )
    lga_search_params: Any = Field(
        default=None, description="月球借力搜索参数（LgaSearchParams 实例）"
    )


class WeakStabilityBoundaryTransferShape(_TransferShapeBase):
    """弱稳定边界转移形状参数。"""

    transfer_type: Literal["weak_stability_boundary"] = Field(
        default="weak_stability_boundary", description="转移类型：弱稳定边界"
    )
    target_ephemeris: Any = Field(
        default=None,
        description="目标星历，要求会合旋转系物理单位状态",
    )
    wsb_search_params: Any = Field(
        default=None, description="弱稳定边界搜索参数（WsbSearchParams 实例）"
    )
    tof_range: list[float] | None = Field(
        default=None,
        min_length=2,
        max_length=2,
        description="飞行时间搜索窗口 [min, max]（天），须为有限数对且 min < max",
    )

    @field_validator("tof_range")
    @classmethod
    def _validate_tof(cls, value: list[float] | None) -> list[float] | None:
        return _validate_tof_range(value)


class LowThrustTransferShape(_TransferShapeBase):
    """低推力转移形状参数。"""

    transfer_type: Literal["low_thrust"] = Field(
        default="low_thrust", description="转移类型：低推力转移"
    )
    target_ephemeris: Any = Field(
        default=None,
        description="目标星历（可选，地心惯性系 km/km/s 状态）",
    )
    engine_config: dict[str, Any] | None = Field(
        default=None,
        description="推进配置：{'t_max': 最大推力 N, 'isp': 比冲 s}",
    )
    initial_mass: float | None = Field(default=None, gt=0.0, description="初始质量 (kg)")
    n_segments: int = Field(default=10, gt=0, description="求解器段数，缺省 10")
    target_oe: list[float] | None = Field(
        default=None,
        min_length=3,
        max_length=3,
        description="Q-law 目标 [a_T (km), e_T, i_T (弧度)]",
    )
    solver_method: str = Field(default="shooting", description="求解方法 shooting/collocation")
    duration_days: float = Field(default=30.0, gt=0.0, description="飞行时间（天）")
    departure_state: list[float] | None = Field(
        default=None,
        min_length=6,
        max_length=6,
        description="出发状态 [x,y,z,vx,vy,vz]（地心惯性系，km, km/s）",
    )
    target_state: list[float] | None = Field(
        default=None,
        min_length=6,
        max_length=6,
        description="目标末态 [x,y,z,vx,vy,vz]（地心惯性系，km, km/s）",
    )


class PatchedConicTransferShape(_TransferShapeBase):
    """圆锥曲线拼接转移形状参数。"""

    transfer_type: Literal["patched_conic"] = Field(
        default="patched_conic", description="转移类型：圆锥曲线拼接"
    )
    tof_range: list[float] | None = Field(
        default=None,
        min_length=2,
        max_length=2,
        description="飞行时间搜索窗口 [min, max]（天），须为有限数对且 min < max",
    )
    bplane_target: BplaneTarget | None = Field(
        default=None,
        description="到达模式月心 B-plane 目标，与 departure_asymptote 二选一",
    )
    departure_asymptote: DepartureAsymptote | None = Field(
        default=None,
        description="出发模式双曲渐近线，与 bplane_target 二选一",
    )

    @field_validator("tof_range")
    @classmethod
    def _validate_tof(cls, value: list[float] | None) -> list[float] | None:
        return _validate_tof_range(value)

    @model_validator(mode="after")
    def _validate_target(self) -> PatchedConicTransferShape:
        if (self.bplane_target is None) == (self.departure_asymptote is None):
            raise ValueError(
                "patched_conic 转移须在 bplane_target 与 departure_asymptote 中恰给一个"
            )
        return self


class GenericTransferShape(_TransferShapeBase):
    """未知 transfer_type 的原样传递形状，交由算法层报告 TRANSFER_FAILED。"""

    target_ephemeris: Any = Field(default=None, description="目标星历")
    target_orbit_radius_km: float | None = Field(
        default=None, gt=0.0, description="目标轨道半径（km）"
    )
    tof_range: list[float] | None = Field(
        default=None, min_length=2, max_length=2, description="飞行时间窗口（天）"
    )
    lga_search_params: Any = Field(default=None, description="月球借力搜索参数")
    wsb_search_params: Any = Field(default=None, description="弱稳定边界搜索参数")
    engine_config: dict[str, Any] | None = Field(default=None, description="推进配置")
    initial_mass: float | None = Field(default=None, gt=0.0, description="初始质量（kg）")
    n_segments: int = Field(default=10, gt=0, description="低推力求解器段数")
    target_oe: list[float] | None = Field(
        default=None, min_length=3, max_length=3, description="Q-law 目标根数"
    )
    solver_method: str = Field(default="shooting", description="低推力求解方法")
    duration_days: float = Field(default=30.0, gt=0.0, description="飞行时间（天）")
    departure_state: list[float] | None = Field(
        default=None, min_length=6, max_length=6, description="出发状态"
    )
    target_state: list[float] | None = Field(
        default=None, min_length=6, max_length=6, description="目标末态"
    )
    bplane_target: BplaneTarget | None = Field(default=None, description="月心 B-plane 目标")
    departure_asymptote: DepartureAsymptote | None = Field(default=None, description="出发渐近线")

    @field_validator("tof_range")
    @classmethod
    def _validate_tof(cls, value: list[float] | None) -> list[float] | None:
        return _validate_tof_range(value)

    @model_validator(mode="after")
    def _reject_known_type(self) -> GenericTransferShape:
        if self.transfer_type in _TRANSFER_SHAPE_MODEL_BY_TYPE:
            raise ValueError(f"transfer_type={self.transfer_type!r} 应使用对应的转移形状模型")
        return self


TransferShape = (
    HohmannTransferShape
    | LunarGravityAssistTransferShape
    | WeakStabilityBoundaryTransferShape
    | LowThrustTransferShape
    | PatchedConicTransferShape
    | GenericTransferShape
)

_TRANSFER_SHAPE_MODEL_BY_TYPE: dict[str, type[_TransferShapeBase]] = {
    "hohmann": HohmannTransferShape,
    "lunar_gravity_assist": LunarGravityAssistTransferShape,
    "weak_stability_boundary": WeakStabilityBoundaryTransferShape,
    "low_thrust": LowThrustTransferShape,
    "patched_conic": PatchedConicTransferShape,
}
_TRANSFER_WINDOW_FIELDS = frozenset({"tli_epoch", "parking_alt_km", "incl_deg", "flight_path_deg"})
_TRANSFER_SHAPE_FIELDS = frozenset(
    {
        "target_ephemeris",
        "target_orbit_radius_km",
        "tof_range",
        "lga_search_params",
        "wsb_search_params",
        "engine_config",
        "initial_mass",
        "n_segments",
        "target_oe",
        "solver_method",
        "duration_days",
        "departure_state",
        "target_state",
        "top_n",
        "bplane_target",
        "departure_asymptote",
    }
)


class TransferDesignRequest(_ApiModel):
    """转移轨道设计任务。

    转移类型由 ``shape`` 中一组独立模型表达，只接受该转移类型需要的字段。
    全部转移共用的 TLI 历元与停泊轨道设置位于 ``window``。进程内构造也接受
    把 ``transfer_type`` 与同类型字段平铺在顶层的写法。
    """

    kind: Literal["transfer_design"] = Field(
        default="transfer_design",
        description="设计任务种类：转移轨道设计",
    )
    shape: TransferShape = Field(description="按 transfer_type 判别的转移形状参数")
    window: TransferWindow = Field(description="出发窗口与停泊轨道设置")

    @model_validator(mode="before")
    @classmethod
    def _pack_flat_input(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        values = dict(data)
        if "shape" in values:
            extra = (
                set(values)
                - _TRANSFER_WINDOW_FIELDS
                - _TRANSFER_SHAPE_FIELDS
                - {
                    "kind",
                    "shape",
                    "window",
                    "transfer_type",
                }
            )
            if extra:
                names = ", ".join(sorted(extra))
                raise ValueError(f"不能同时给出 shape 与顶层转移字段：{names}")
            return values
        if "transfer_type" not in values:
            raise ValueError("缺少 transfer_type 或 shape")
        selection = values.pop("transfer_type")
        if not isinstance(selection, str):
            raise ValueError(f"transfer_type 必须为字符串，当前 {selection!r}")
        model = _TRANSFER_SHAPE_MODEL_BY_TYPE.get(selection, GenericTransferShape)
        allowed = set(model.model_fields) - {"transfer_type"}
        shape_data: dict[str, Any] = {"transfer_type": selection}
        for field in allowed:
            if field in values:
                shape_data[field] = values.pop(field)
        window_data: dict[str, Any] = {}
        for field in _TRANSFER_WINDOW_FIELDS:
            if field in values:
                window_data[field] = values.pop(field)
        unknown = set(values) - {"kind", "shape", "window"}
        if unknown:
            names = ", ".join(sorted(unknown))
            raise ValueError(f"{selection} 不适用字段：{names}")
        values["shape"] = shape_data
        if window_data:
            existing = values.get("window")
            values["window"] = (
                {**existing, **window_data} if isinstance(existing, dict) else window_data
            )
        return values

    @property
    def transfer_type(self) -> str:
        return self.shape.transfer_type

    def __getattr__(self, name: str) -> Any:
        if name in _TRANSFER_WINDOW_FIELDS:
            return getattr(self.window, name)
        if name in _TRANSFER_SHAPE_FIELDS:
            return getattr(self.shape, name, None)
        raise AttributeError(name)


class ManeuverEvent(_ApiModel):
    """单次机动事件（#575 的接口约定，与 transfer catalog record 的 details 块共用 schema）。

    ``kind`` 为开放枚举（departure/perilune/arrival/…）。``t_sec`` 为 TLI
    起算秒（与 trajectory_times 同基准）。非脉冲事件（perilune 旗标）的
    ``dv_km_s`` 为 0.0。
    """

    kind: str = Field(description="事件类别：departure/perilune/arrival/…（开放枚举）")
    t_sec: float = Field(ge=0.0, description="TLI 起算秒（t=0 为出发脉冲）")
    dv_km_s: float = Field(ge=0.0, description="该次机动脉冲大小，非脉冲事件为 0.0")
    note: str | None = Field(default=None, description="可选人类可读注记")


class TransferCandidate(_ApiModel):
    """top-N 可行解接口约定的单个候选（#583）。"""

    delta_v_km_s: float = Field(
        description=(
            "该候选的总 Delta v (km/s)。选中解与顶层 delta_v 定义一致。"
            "未精化候选（refined=False）为搜索网格估计（精化前）"
        )
    )
    tli_epoch: float | str | None = Field(
        description="出发历元（UTC 字符串或 JD_TDB 浮点）。low_thrust 出发态直传路径为 None"
    )
    tof_sec: float = Field(description="飞行时间 (秒)，TLI 起算")
    trajectory: list[list[float]] | None = Field(
        default=None,
        description=(
            "轨迹快照 (n, 6)，数据系由 state_frame 标注"
            "（lunar_gravity_assist 与 weak_stability_boundary 未精化候选为候选自由飞行弧，"
            "选中解与顶层 trajectory 同一条）。"
            "快照组装失败为 None"
        ),
    )
    trajectory_times: list[float] | None = Field(
        default=None,
        description=(
            "快照时刻 (n,) 秒，TLI 起算，与 trajectory 逐行对齐。无时刻（low_thrust）为 None"
        ),
    )
    # 字面量与 e2m2e/algorithm/transfer 的 STATE_FRAME_* 常量同源（同顶层
    # state_frame 字段，改动须两侧同步。此处不导入以保持 models 层轻依赖）
    state_frame: Literal["synodic_barycentric_km", "force_model_state"] = Field(
        description="快照的数据系标签（state_frame 词汇，同顶层字段）"
    )
    selected: bool = Field(
        description=("是否为选中解（与默认路径最优解一致的那一个），恰有一个候选为 True")
    )
    refined: bool = Field(
        description=(
            "Delta v 的定义：True 为打靶精化后数值（与顶层定义一致），False 为搜索"
            "网格估计（精化前）。hohmann/low_thrust 无搜索-精化两级，恒为 True"
        )
    )


class BplaneInfo(_ApiModel):
    """达成的月心 B-plane 参数（patched_conic 响应出口字段，#635）。

    ``perilune_alt_km`` 为近月点半径 - 月球平均半径。交会解（``CONVERGED``）为月面
    以上正值，撞月解（``COLLISION``，失败路径同样回显几何）为负值。
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    v_inf_km_s: float = Field(description="月心到达剩余速度 vinf (km/s)")
    c3_km2_s2: float = Field(description="月心到达 C3 = vinf^2 (km^2/s^2)")
    rha_deg: float = Field(description="月心到达渐近线赤经 (deg)")
    dha_deg: float = Field(description="月心到达渐近线赤纬 (deg)")
    bdot_r_km: float = Field(description="达成 B·R (km)")
    bdot_t_km: float = Field(description="达成 B·T (km)")
    b_mag_km: float = Field(description="瞄准距离 |B| (km)")
    theta_deg: float = Field(description="B 矢量角 atan2(B·R, B·T) (deg)")
    perilune_alt_km: float = Field(
        description="近月点高度 = 近月点半径 - 月球平均半径 (km)：交会解为月面以上正值，撞月解为负"
    )


def _sanitize_nonfinite(value: Any) -> Any:
    """递归把非有限浮点（``nan``/``inf``）替换为 ``None``（#698）。

    ``details`` 是自由字段，后端在缺几何/零结果时用 ``nan``/``inf`` 占位。
    ``model_dump(mode="json")`` 仍保留它们，信封的 ``json.dumps`` 于是写出非法
    JSON 记号（``NaN``/``Infinity``），故响应构造期统一转换。处理方式与 catalog
    写侧 ``catalog_ingest._sanitize_value`` 一致：``None`` 表示缺位。递归覆盖
    dict/list/tuple（与 ``Any`` 字段的常见嵌套形态一致）。
    """
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {key: _sanitize_nonfinite(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_sanitize_nonfinite(item) for item in value]
    return value


class TransferDesignResponse(OrbitDesignTaskResponse):
    """转移轨道设计输出，沿用统一任务框架并保留转移摘要。"""

    kind: Literal["transfer_design"] = "transfer_design"

    transfer_type: str
    delta_v: float
    trajectory: list[list[float]] | None = Field(
        default=None,
        description=(
            "转移轨迹 (n, 6)：地月会合旋转系、质心原点、物理单位 km / km/s"
            "（hohmann 为两体几何的相位对齐显示约定，low_thrust 暂为"
            "力模型状态系的已知不一致）"
        ),
    )
    trajectory_times: list[float] | None = Field(
        default=None,
        description="轨迹时刻 (n,) 秒，TLI 起算（t=0 为出发脉冲），与 trajectory 逐行对齐",
    )
    trajectory_gcrs_km: list[list[float]] | None = Field(
        default=None,
        description=(
            "惯性几何段 (n, 6)（#584）：地心原点、不旋转轴"
            "（GCRS 约定）物理 km / km/s，与 trajectory 逐行对齐、共享"
            " trajectory_times（时刻不双份）。hohmann 为两体弧构造系原样，"
            "lunar_gravity_assist 与 weak_stability_boundary 为会合几何旋回惯性"
            "（theta_0=0 理想化方位，无星历语义），"
            "patched_conic 为原生 GCRS 两段弧拼接（月亮段逐行加月球惯性位置），"
            "low_thrust 与零结果为 None。段的数据系即词汇值 gcrs_km"
        ),
    )
    # 字面量与 e2m2e/algorithm/transfer 的 STATE_FRAME_* 常量同源，改动须两侧同步。
    # 此处不导入以保持 models 层轻依赖（schema 出口）。
    state_frame: Literal["synodic_barycentric_km", "force_model_state"] = Field(
        description=(
            "trajectory 的数据系标签：synodic_barycentric_km"
            " = 地月会合旋转系质心原点物理 km/km/s"
            "（hohmann/lunar_gravity_assist/weak_stability_boundary/patched_conic）。"
            "force_model_state = 力模型状态系（low_thrust，已知不一致）。"
            "词汇 gcrs_km 已由并行惯性段 trajectory_gcrs_km 启用（#584），"
            "synodic_barycentric_nd 待后续批次接入"
        ),
    )
    maneuver_events: list[ManeuverEvent] = Field(
        default_factory=list,
        description=(
            "结构化机动事件列表（#575，按 t_sec 升序）：hohmann 为 departure/"
            "arrival 两条（到达点即近月点）。lunar_gravity_assist 与"
            "weak_stability_boundary 含 perilune 旗标"
            "（dv_km_s=0）。patched_conic 为 departure/arrival 两条（arrival 即近月点"
            "圆化 LOI 单脉冲）。low_thrust 连续推进恒为空。搜索零结果恒为空。"
            "旧 details Delta v 字段保留一个版本后废弃"
        ),
    )
    candidates: list[TransferCandidate] | None = Field(
        default=None,
        description=(
            "top-N 可行解候选（#583，opt-in 参数 top_n 开启时"
            "才下发）：按上报 Delta v 升序，恰一个 selected=True 且与顶层结果定义"
            "一致。未精化候选的 Delta v 为网格估计（refined=False）。默认（不开）"
            "为 None。搜索零结果不携带"
        ),
    )
    bplane: BplaneInfo | None = Field(
        default=None,
        description=("达成的月心 B-plane 参数（#635，仅 patched_conic 路径填充，其余为 None）"),
    )
    departure_asymptote: DepartureAsymptote | None = Field(
        default=None,
        description=(
            "实际使用的出发双曲渐近线（#635，仅 patched_conic 填充，与请求同 schema 回显实际值）"
        ),
    )
    details: dict[str, Any]
    record_id: str | None = Field(
        default=None,
        description="结果数据自动入库的记录 id（#574）。库关闭或无轨迹结果数据时为 None",
    )

    @model_validator(mode="after")
    def _sanitize_details(self) -> TransferDesignResponse:
        """``details`` 出口统一转换非有限值（#698）。

        patched_conic 等后端在缺几何/零结果时以 ``nan``/``inf`` 占位。不转换会让
        ``model_dump(mode="json")`` 保留它们，信封的 ``json.dumps`` 写出
        ``NaN``/``Infinity`` 记号。转换只作用于这个自由字段，显式定型的顶层字段
        （如零结果的 ``delta_v=inf``）保持接口约定不变。
        """
        self.details = _sanitize_nonfinite(self.details)
        if not self.members:
            trajectory = None
            if self.trajectory is not None:
                trajectory = OrbitDesignTrajectory(
                    states=self.trajectory,
                    times=self.trajectory_times or [],
                    family_type=self.transfer_type,
                    frame=self.state_frame,
                    units="km and km/s",
                )
            self.members = [
                OrbitDesignMember(
                    status=self.status,
                    cause=self.cause,
                    message=self.message,
                    orbit_type=self.transfer_type,
                    parameters={
                        "transfer_type": self.transfer_type,
                        "delta_v_km_s": self.delta_v,
                    },
                    orbit=trajectory,
                )
            ]
        return self
