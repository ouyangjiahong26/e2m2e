"""低月轨族：CR3BP 月心周期族在最大月心距不超过 0.031 DU 内的低端延拓。

低月轨不是独立延拓出来的族。顺行方向复用 direct_prograde_orbit 主族单圈
分支的低端延拓，逆行方向复用 DRO 的低端延拓，再按与分类器同源的月心距
阈值筛掉远端成员（ADR 0068 决策 5）。族名统一记为 ``low_lunar_orbit``。
"""

from __future__ import annotations

from ....data.types.orbit import OrbitFamily
from ....status import ConvergenceState, FailureCause
from ...dynamics import CR3BP_Dynamics
from ...orbit_taxonomy import LOW_MOON_RHO_MAX_DU
from ...results import FamilyGenerationResult
from .dro import design_direct_prograde_orbit_family, design_dro_family
from .walk import _moon_distance_minmax

__all__ = ["design_low_lunar_family"]

#: 低月轨族的记录族名（ADR 0068 决策 5）。
_LOW_LUNAR_FAMILY_TYPE = "low_lunar_orbit"


def design_low_lunar_family(
    min_amplitude_km: float,
    max_amplitude_km: float,
    *,
    direction: str = "prograde",
    n_orbits: int = 50,
    dynamics: CR3BP_Dynamics | None = None,
) -> FamilyGenerationResult:
    """生成低月轨族：月心周期族中振幅落入请求范围且贴近月球的成员。

    振幅定义同 dro 与 direct_prograde_orbit（一个周期内距月心距离最小与
    最大的均值，km）。``direction="prograde"`` 复用 direct_prograde_orbit
    主族单圈分支的低端延拓，``direction="retrograde"`` 复用 dro 的低端延拓；
    成员再按整周期最大月心距不超过 0.031 DU 过滤，阈值与分类器同源。返回成员的
    ``family_type`` 与族容器族名均为 ``low_lunar_orbit``。

    Args:
        min_amplitude_km: 族振幅下限（km）。
        max_amplitude_km: 族振幅上限（km）。
        direction: ``prograde`` 或 ``retrograde``；缺省顺行。
        n_orbits: 本次方向下的族成员数量上限。
        dynamics: CR3BP 动力学；缺省构造标准地月系统。

    Returns:
        :class:`FamilyGenerationResult`；过滤后无成员时返回
        ``INFEASIBLE`` 与 ``CONSTRAINT_VIOLATION``，不抛异常。
    """
    if direction not in ("prograde", "retrograde"):
        raise ValueError(f"direction 必须为 prograde 或 retrograde，当前 {direction!r}")
    if dynamics is None:
        from .walk import earth_moon_system

        dynamics = CR3BP_Dynamics(earth_moon_system())
    generate = design_direct_prograde_orbit_family if direction == "prograde" else design_dro_family
    result = generate(
        min_amplitude_km,
        max_amplitude_km,
        n_orbits=n_orbits,
        dynamics=dynamics,
    )

    kept = []
    for orbit in result.family.orbits:
        _, rho_max = _moon_distance_minmax(dynamics, orbit)
        if rho_max <= LOW_MOON_RHO_MAX_DU:
            kept.append(orbit)
    for orbit in kept:
        orbit.family_type = _LOW_LUNAR_FAMILY_TYPE

    family = OrbitFamily(
        orbits=kept,
        family_type=_LOW_LUNAR_FAMILY_TYPE,
        system=result.family.system,
    )
    family.metadata.update(result.family.metadata)
    family.metadata.pop("continuation_direction", None)
    family.metadata.update(
        direction=direction,
        sampling="natural-x0",
        amplitude_range_km=[float(min_amplitude_km), float(max_amplitude_km)],
    )

    dropped = result.generated_members - len(kept)
    if dropped == 0:
        status, cause, message = result.status, result.cause, result.message
    elif kept:
        status, cause = result.status, result.cause
        message = (
            f"{result.message}；按最大月心距不超过 {LOW_MOON_RHO_MAX_DU} DU 过滤，"
            f"保留 {len(kept)} 条"
        )
    else:
        status = ConvergenceState.INFEASIBLE
        cause = FailureCause.CONSTRAINT_VIOLATION
        message = (
            f"低月轨族在 [{min_amplitude_km}, {max_amplitude_km}] km 内没有"
            f"最大月心距不超过 {LOW_MOON_RHO_MAX_DU} DU 的成员"
        )
    return FamilyGenerationResult(
        status=status,
        cause=cause,
        message=message,
        family=family,
        requested_members=result.requested_members,
        generated_members=len(kept),
    )
