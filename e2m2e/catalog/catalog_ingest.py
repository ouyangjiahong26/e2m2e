"""由公开任务结果数据构建 catalog 记录的纯函数。

分类字段在生成时填写（不做事后推断）：构建器同时拿着原始请求模型与
算法层结果，族类型、平动点、能量都是已知量。主振幅统一为几何主振幅
（CR3BP 段位置三分量半极差最大值 × 特征长度，km）。各族定义不一的
参数振幅保留在 ``request`` 快照中，不进分类字段。

分类学标签是实测的：``taxonomy_labels`` 由分类器对轨迹
判定写入，设计侧族标签保留为溯源信息。两者冲突记 warning 不失败。
不在分类学内的族（拟周期 lissajous、horseshoe、椭圆冻结轨道）按映射
表置空标签，不跑分类器。

轨道类别同样是实测的：``orbit_class`` 取设计结果的
实测类别（近地三类与 ELFO），CR3BP 周期族与转移记录留空。

无结果数据时不建记录（返回 ``None``）：族零成员、站保全样本失败（受控
星历缺失）、转移无轨迹（组装失败或搜索零结果）都不产生记录。
"""

from __future__ import annotations

import dataclasses
import logging
import math
import uuid
from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

import numpy as np

from e2m2e._core.serialization import finite_or_none
from e2m2e.algorithm.orbit_taxonomy import classify_orbit
from e2m2e.data.catalog import (
    cr3bp_segment_arrays,
    ephemeris_segment_arrays,
    geometric_amplitude_km,
    member_array_key,
    numeric_or_none,
    point_interval,
    transfer_segment_arrays,
)
from e2m2e.status import ConvergenceState, FailureCause

if TYPE_CHECKING:
    from e2m2e.data.types.trajectory import EphemerisTable

__all__ = [
    "build_control_record",
    "build_design_record",
    "build_family_bundle",
    "build_family_records",
    "build_transfer_record",
    "stamp_taxonomy_labels",
]

_LOGGER = logging.getLogger(__name__)

#: design_orbit 的 orbit_type 对应的 (orbit_family, libration_point)。
#: halo/nrho/lissajous/axial/vertical 的平动点取请求的 collinear_point，不在此表。
_DESIGN_FAMILY_POINT: dict[str, tuple[str, int | None]] = {
    "dro": ("dro", None),
    "direct_prograde_orbit": ("direct_prograde_orbit", None),
    "low_lunar_orbit": ("low_lunar_orbit", None),
    "l4": ("lissajous", 4),
    "l5": ("lissajous", 5),
    "l4_short_period_orbit": ("short_period_orbit", 4),
    "l5_short_period_orbit": ("short_period_orbit", 5),
    "l4_long_period_orbit": ("long_period_orbit", 4),
    "l5_long_period_orbit": ("long_period_orbit", 5),
    "l4_horseshoe": ("horseshoe", 4),
    "l5_horseshoe": ("horseshoe", 5),
    "elliptical_lunar_frozen_orbit": ("elliptical_lunar_frozen_orbit", None),
    "resonant_orbit": ("resonant_orbit", None),
}

#: 设计侧 orbit_family 对应的分类学期望标签（映射表）。nrho 折叠
#: 进 halo（同族高振幅近直线段）。空集 = 该族不在分类学内（拟周期
#: lissajous、horseshoe、elliptical_lunar_frozen_orbit、tadpole），
#: 入库直接置空标签。direct_prograde_orbit 的期望不含 distant_retrograde，
#: 逆行解与该族语义不符（#587 修复后族行走不再落在逆行支）。若仍出现
#: 实测逆行，由冲突告警路径处理。
_DESIGN_TAXONOMY_EXPECTATIONS: dict[str, set[str]] = {
    "halo": {
        "halo_l1_northern",
        "halo_l1_southern",
        "halo_l2_northern",
        "halo_l2_southern",
        "halo_l3_northern",
        "halo_l3_southern",
    },
    "nrho": {
        "halo_l1_northern",
        "halo_l1_southern",
        "halo_l2_northern",
        "halo_l2_southern",
    },
    "axial": {"axial_l1", "axial_l2", "axial_l3", "axial_l4", "axial_l5"},
    "vertical": {"vertical_l1", "vertical_l2"},
    "lyapunov": {"lyapunov_l1", "lyapunov_l2", "lyapunov_l3"},
    "dro": {"distant_retrograde", "low_retrograde"},
    # resonant_orbit 的期望标签随请求的共振比走（resonant_p_q），静态表取 11 个
    # 共振标签的全集。成员周期随振幅漂移出通约容差时实测与期望不符，
    # 走冲突告警路径，不失败。
    "resonant_orbit": {
        "resonant_1_1",
        "resonant_1_2",
        "resonant_1_3",
        "resonant_1_4",
        "resonant_2_1",
        "resonant_3_1",
        "resonant_3_2",
        "resonant_3_4",
        "resonant_2_3",
        "resonant_4_1",
        "resonant_4_3",
    },
    "direct_prograde_orbit": {"distant_prograde", "low_prograde_eastern", "low_prograde_western"},
    "short_period_orbit": {"shortperiod_l4", "shortperiod_l5"},
    "long_period_orbit": {"longperiod_l4", "longperiod_l5"},
    # 周期倍化两族（#821）：族名闭值与几何标签并存（裁定不改穿越判据）。
    # 成员每周期只有 2 次垂直 y=0 穿越，分类器判 halo 南北。0 形族段内
    # 混有 axial_l2 实测（4 次穿越中 2 次斜穿越的成员形态）。
    "figure_eight": {"halo_l2_northern", "halo_l2_southern"},
    "ring": {"halo_l2_northern", "halo_l2_southern", "axial_l2"},
    "lissajous": set(),
    "horseshoe": set(),
    "elliptical_lunar_frozen_orbit": set(),
    "tadpole": set(),
}

#: 低月轨族的分类学期望随请求方向收窄（#883）：顺行只覆盖
#: ``low_prograde_eastern``/``low_prograde_western``，逆行只覆盖
#: ``low_retrograde``。方向未知时取并集，供未传方向的直接调用方沿用旧行为。
_LOW_LUNAR_ORBIT_EXPECTATIONS: dict[str, set[str]] = {
    "prograde": {"low_prograde_eastern", "low_prograde_western"},
    "retrograde": {"low_retrograde"},
}


def _design_taxonomy_expectations(
    orbit_family: str | None, direction: str | None
) -> set[str] | None:
    """返回族的分类学期望集。None 表示不在分类学内，空集表示已知但置空。

    低月轨族的期望按请求方向收窄。方向未知时取顺行与逆行的并集。
    """
    if orbit_family == "low_lunar_orbit":
        if direction in _LOW_LUNAR_ORBIT_EXPECTATIONS:
            return _LOW_LUNAR_ORBIT_EXPECTATIONS[direction]
        return set().union(*_LOW_LUNAR_ORBIT_EXPECTATIONS.values())
    return _DESIGN_TAXONOMY_EXPECTATIONS.get(orbit_family or "")


def stamp_taxonomy_labels(
    orbit_family: str | None,
    orbits: Sequence[Any],
    *,
    periodicity: str = "periodic",
    context: str = "",
    resonance_direction: str | None = None,
    direction: str | None = None,
) -> tuple[list[str], list[str | None]]:
    """对轨道成员做分类学实测打标。

    期望集为空的族不跑分类器、全体置空。成员 states 为单点时按最小
    形态（须有 period）传播一个周期后分类。实测 primary 不在期望集时
    记 warning 不失败（两边都保留，设计侧标签是溯源信息）。
    ``resonance_direction`` 给出设计侧请求的共振方向时，实测方向不符也走
    同一条告警路径。``direction`` 给出低月轨请求的顺逆行方向时，期望集
    按方向收窄，方向不符即落在期望集之外，走冲突告警。

    Returns:
        （记录级去重排序标签列表，成员级 primary 标签列表，无标签
        成员为 ``None``）。
    """
    expected = _design_taxonomy_expectations(orbit_family, direction)
    if expected is not None and not expected:
        return [], [None] * len(orbits)
    record_labels: set[str] = set()
    member_labels: list[str | None] = []
    for index, orbit in enumerate(orbits):
        mu = getattr(getattr(orbit, "system", None), "mu", None)
        result = classify_orbit(
            orbit.states,
            orbit.times,
            period=getattr(orbit, "period", None),
            mu=mu,
            periodicity=periodicity,
        )
        label = None if result.primary is None else result.primary.canonical
        if label is not None:
            record_labels.add(label)
            if expected is not None and label not in expected:
                _LOGGER.warning(
                    "分类学冲突（%s 成员 %d）：设计侧族 %r 期望 %s，实测 %s",
                    context or orbit_family or "?",
                    index,
                    orbit_family,
                    sorted(expected),
                    label,
                )
            measured_direction = (
                None
                if result.primary is None or result.primary.resonance_direction is None
                else result.primary.resonance_direction.value
            )
            if (
                resonance_direction is not None
                and measured_direction is not None
                and measured_direction != resonance_direction
            ):
                _LOGGER.warning(
                    "共振方向冲突（%s 成员 %d）：设计侧 %r，实测 %s",
                    context or orbit_family or "?",
                    index,
                    resonance_direction,
                    measured_direction,
                )
        member_labels.append(label)
    return sorted(record_labels), member_labels


def build_design_record(request: Any, result: Any) -> tuple[dict, dict[str, np.ndarray]] | None:
    """从 design_orbit 的请求与结果构建记录（双段并存）。

    Args:
        request: ``OrbitDesignTaskRequest``（已校验、含默认值）。
        result: ``OrbitDesignResult``。
    """
    arrays: dict[str, np.ndarray] = {}
    cr3bp_orbit = result.cr3bp_orbit
    char_length_km: float | None = None
    mu: float | None = None
    amplitude: list[float] | None = None
    parameters: dict[str, Any] = {}
    if cr3bp_orbit is not None:
        arrays.update(cr3bp_segment_arrays(cr3bp_orbit.states, cr3bp_orbit.times))
        system = cr3bp_orbit.system
        char_length_km = getattr(system, "characteristic_length", None)
        mu = getattr(system, "mu", None)
        amplitude = point_interval(geometric_amplitude_km(cr3bp_orbit.states, char_length_km))
        parameters = dict(getattr(cr3bp_orbit, "parameters", {}) or {})
    if result.ephemeris is not None:
        arrays.update(ephemeris_segment_arrays(result.ephemeris))
    if not arrays:
        return None

    selection = request.orbit_type
    if selection in _DESIGN_FAMILY_POINT:
        orbit_family, libration_point = _DESIGN_FAMILY_POINT[selection]
    else:
        orbit_family, libration_point = selection.lower(), request.collinear_point

    jacobi = finite_or_none(result.cr3bp_jacobi)
    correction = result.correction
    taxonomy_labels: list[str] = []
    if cr3bp_orbit is not None:
        requested_direction = request.resonance_direction if selection == "resonant_orbit" else None
        orbit_direction = request.direction if orbit_family == "low_lunar_orbit" else None
        taxonomy_labels, _ = stamp_taxonomy_labels(
            orbit_family,
            [cr3bp_orbit],
            context="design_orbit",
            resonance_direction=requested_direction,
            direction=orbit_direction,
        )
    meta = _base_meta(
        source_tool="design_orbit",
        source_record_id=None,
        classification={
            "orbit_family": orbit_family,
            "libration_point": libration_point,
            "orbit_class": result.orbit_class,
            "jacobi": point_interval(jacobi),
            "amplitude": amplitude,
            "has_cr3bp": cr3bp_orbit is not None,
            "has_ephemeris": result.ephemeris is not None,
            "taxonomy_labels": taxonomy_labels,
        },
        status=result.status,
        cause=result.cause,
        message=result.message,
        scalars={
            "orbit_type": selection,
            "epoch_utc": result.epoch_utc,
            "duration_day": result.duration_day,
            "output_step_sec": result.output_step_sec,
            "mu": mu,
            "char_length_km": char_length_km,
            "parameters": _sanitize_value(parameters),
            "iterations": correction.iterations if correction is not None else 0,
            "correction_method": result.correction_method,
        },
        request=_request_snapshot(request),
    )
    return meta, arrays


def family_member_rows(
    family: Any,
    members: list[Any],
    *,
    periodicity: str,
    context: str,
    resonance_direction: str | None = None,
    direction: str | None = None,
) -> tuple[list[str], list[dict[str, Any]]]:
    """逐成员事实：实测标签（去重集合 + 逐成员 primary）与参数表。

    成员表字段与 v1 族束 / v2 成员记录共用：``index``/``period``/
    ``closure_error``/``jacobi``/``amplitude_km``（几何主振幅，km）/
    ``amplitudes``/``parameters``/``taxonomy_label``。
    """
    taxonomy_labels, member_labels = stamp_taxonomy_labels(
        family.family_type,
        members,
        periodicity=periodicity,
        context=context,
        resonance_direction=resonance_direction,
        direction=direction,
    )
    system = family.system
    char_length_km = getattr(system, "characteristic_length", None)
    rows: list[dict[str, Any]] = []
    for index, orbit in enumerate(members):
        rows.append(
            {
                "index": index,
                "period": finite_or_none(orbit.period),
                "closure_error": finite_or_none(getattr(orbit, "closure_error", None)),
                "jacobi": _member_jacobi(system, orbit),
                "amplitude_km": geometric_amplitude_km(orbit.states, char_length_km),
                "amplitudes": _sanitize_value(getattr(orbit, "amplitudes", {})),
                "parameters": _sanitize_value(getattr(orbit, "parameters", {})),
                "taxonomy_label": member_labels[index],
            }
        )
    return taxonomy_labels, rows


def build_family_records(
    request: Any,
    *,
    family: Any,
    status: ConvergenceState,
    cause: FailureCause,
    message: str,
    requested_members: int,
    generated_members: int,
    rows: list[dict[str, Any]] | None = None,
    mission_results: Sequence[Any | None] | None = None,
) -> tuple[str, list[tuple[dict[str, Any], dict[str, np.ndarray]]]] | None:
    """从族结果构建逐成员记录列表（一轨一记录，绝不把多条轨迹并进一条记录）。

    返回 ``(family_id, [(meta, arrays), …])``。零成员返回 None。
    每条成员记录：族标签三件套（orbit_family + family_id +
    member_index）、CR3BP 段（states/times）、单点 jacobi 包络、几何
    主振幅、成员 primary 实测标签。运行级溯源（请求快照、
    requested/generated、mu、特征长度、periodicity）随每条成员走。

    Args:
        request: ``OrbitFamilySpec``（已校验、含默认值）。
        family: ``OrbitFamily``（或读取接口兼容的响应对象）。
        rows: 已计算的成员实测行。调用方已经为响应打标时传入，避免重复分类。
        mission_results: 与族成员一一对应的星历修正结果。给定该项时只写入
            非 None 的成员，并在每条记录中同时保存 CR3BP 段与星历段。
    """
    members = list(family.orbits)
    if not members:
        return None
    system = family.system
    char_length_km = getattr(system, "characteristic_length", None)
    mu = getattr(system, "mu", None)
    periodicity = family.metadata.get("periodicity", "periodic")
    if rows is None:
        _, rows = family_member_rows(
            family,
            members,
            periodicity=periodicity,
            context="design_orbit",
            resonance_direction=(
                request.resonance_direction if family.family_type == "resonant_orbit" else None
            ),
            direction=request.direction if family.family_type == "low_lunar_orbit" else None,
        )
    elif len(rows) != len(members):
        raise ValueError("预计算的成员行数与族成员数不一致")
    if mission_results is not None and len(mission_results) != len(members):
        raise ValueError("星历修正结果数与族成员数不一致")
    family_id = uuid.uuid4().hex[:12]
    records: list[tuple[dict[str, Any], dict[str, np.ndarray]]] = []
    for row in rows:
        index = row["index"]
        mission = None if mission_results is None else mission_results[index]
        if mission_results is not None and mission is None:
            continue
        ephemeris = getattr(mission, "ephemeris", None) if mission is not None else None
        member_status = getattr(mission, "status", status) if mission is not None else status
        member_cause = getattr(mission, "cause", cause) if mission is not None else cause
        member_message = getattr(mission, "message", message) if mission is not None else message
        correction = getattr(mission, "correction", None) if mission is not None else None
        label = row["taxonomy_label"]
        meta = _base_meta(
            source_tool="design_orbit",
            source_record_id=None,
            classification={
                "orbit_family": family.family_type,
                "libration_point": request.libration_point,
                "orbit_class": getattr(mission, "orbit_class", None),
                "jacobi": point_interval(row["jacobi"]),
                "amplitude": point_interval(row["amplitude_km"]),
                "has_cr3bp": True,
                "has_ephemeris": ephemeris is not None,
                "taxonomy_labels": [label] if label else None,
            },
            status=member_status,
            cause=member_cause,
            message=member_message,
            scalars={
                "requested_members": requested_members,
                "generated_members": generated_members,
                "periodicity": periodicity,
                "mu": mu,
                "char_length_km": char_length_km,
                "period": row["period"],
                "closure_error": row["closure_error"],
                "amplitude_km": row["amplitude_km"],
                "amplitudes": row["amplitudes"],
                "parameters": row["parameters"],
                "epoch_utc": getattr(mission, "epoch_utc", None),
                "duration_day": getattr(mission, "duration_day", None),
                "output_step_sec": getattr(mission, "output_step_sec", None),
                "correction_method": getattr(mission, "correction_method", None),
                "iterations": getattr(correction, "iterations", 0) if correction else 0,
            },
            request=_request_snapshot(request),
            family_id=family_id,
            member_index=index,
        )
        arrays = {
            "cr3bp/states": np.asarray(members[index].states, dtype=float),
            "cr3bp/times": np.asarray(members[index].times, dtype=float),
        }
        if ephemeris is not None:
            arrays.update(ephemeris_segment_arrays(ephemeris))
        records.append((meta, arrays))
    if not records:
        return None
    return family_id, records


def build_family_bundle(
    request: Any,
    *,
    family: Any,
    status: ConvergenceState,
    cause: FailureCause,
    message: str,
    requested_members: int,
    generated_members: int,
) -> tuple[dict, dict[str, np.ndarray]] | None:
    """从族结果构建 v1 族束（基线分发包）。

    仅供 ``scripts/generate_catalog_baseline.py`` 打 data-baseline 分发包。库内记录
    一律经 :func:`build_family_records` 逐成员写入。成员参数在元数据
    ``members`` 内，成员数组在 ``cr3bp/members/`` 段（传输格式冻结
    在 v1 布局，显式导入经 ``data/catalog/bundle.py`` 展开）。

    Args:
        request: ``OrbitFamilySpec``（已校验、含默认值）。
        family: ``OrbitFamily``（或读取接口兼容的响应对象）。
    """
    members = list(family.orbits)
    if not members:
        return None
    system = family.system
    char_length_km = getattr(system, "characteristic_length", None)
    mu = getattr(system, "mu", None)
    periodicity = family.metadata.get("periodicity", "periodic")
    taxonomy_labels, rows = family_member_rows(
        family,
        members,
        periodicity=periodicity,
        context="design_orbit",
        resonance_direction=(
            request.resonance_direction if family.family_type == "resonant_orbit" else None
        ),
        direction=request.direction if family.family_type == "low_lunar_orbit" else None,
    )

    arrays: dict[str, np.ndarray] = {}
    jacobis: list[float] = []
    amplitudes: list[float] = []
    for index, orbit in enumerate(members):
        arrays[member_array_key(index, "states")] = np.asarray(orbit.states, dtype=float)
        arrays[member_array_key(index, "times")] = np.asarray(orbit.times, dtype=float)
        if rows[index]["jacobi"] is not None:
            jacobis.append(rows[index]["jacobi"])
        if rows[index]["amplitude_km"] is not None:
            amplitudes.append(rows[index]["amplitude_km"])

    meta = _base_meta(
        source_tool="design_orbit",
        source_record_id=None,
        classification={
            "orbit_family": family.family_type,
            "libration_point": request.libration_point,
            "orbit_class": None,
            "jacobi": _envelope(jacobis),
            "amplitude": _envelope(amplitudes),
            "has_cr3bp": True,
            "has_ephemeris": False,
            "taxonomy_labels": taxonomy_labels,
        },
        status=status,
        cause=cause,
        message=message,
        scalars={
            "member_count": len(members),
            "requested_members": requested_members,
            "generated_members": generated_members,
            "periodicity": periodicity,
            "mu": mu,
            "char_length_km": char_length_km,
        },
        request=_request_snapshot(request),
    )
    # v1 传输格式专用键（库内 v2 记录无 members）
    meta["members"] = rows
    return meta, arrays


def build_control_record(
    request: Any,
    result: Any,
    *,
    source_meta: dict[str, Any] | None = None,
) -> tuple[dict, dict[str, np.ndarray]] | None:
    """从 control_orbit 的请求与结果构建记录（只含星历段）。

    谱系：``source_meta`` 给出被控轨道记录的元数据时（经
    ``input_record_id`` 输入），``source_record_id`` 指向它并继承其
    族/平动点分类。裸星历输入时谱系为空。全样本失败（受控星历缺失）
    不建记录。

    Args:
        request: ``ControlOrbitRequest``。
        result: ``ControlOrbitResult``。
        source_meta: 被控轨道记录的元数据（可选）。
    """
    ephemeris: EphemerisTable | None = result.controlled_ephemeris
    if ephemeris is None:
        return None
    arrays: dict[str, np.ndarray] = ephemeris_segment_arrays(ephemeris)
    arrays["result/maneuvers_mjd_tdb"] = np.asarray(result.maneuvers.mjd_tdb, dtype=float)
    arrays["result/maneuvers_delta_v_mps"] = np.asarray(result.maneuvers.delta_v_mps, dtype=float)
    arrays["result/sk_rows"] = np.asarray(result.sk_statistic.rows, dtype=float)

    source_classification = (source_meta or {}).get("classification", {})
    meta = _base_meta(
        source_tool="control_orbit",
        source_record_id=request.input_record_id,
        classification={
            "orbit_family": source_classification.get("orbit_family"),
            "libration_point": source_classification.get("libration_point"),
            "orbit_class": None,
            "jacobi": None,
            "amplitude": None,
            "has_cr3bp": False,
            "has_ephemeris": True,
        },
        status=result.status,
        cause=result.cause,
        message=result.message,
        scalars={
            "control_mode": request.control_mode,
            "num_failed": result.num_failed,
            "mu": request.mu,
            "delta_v_total_mps": float(np.sum(result.maneuvers.delta_v_mps)),
        },
        request=_request_snapshot(request),
    )
    return meta, arrays


def build_transfer_record(request: Any, result: Any) -> tuple[dict, dict[str, np.ndarray]] | None:
    """从 transfer_design 的请求与结果构建记录（#574 transfer record type）。

    transfer 专属元数据（transfer_type/delta_v/tli_epoch/tof_sec/
    state_frame）放 ``scalars``，轨道分类 6 键置 None/False，SCHEMA_VERSION
    因此保持 1，零破坏。轨迹大数据走 ``transfer/`` 二进制段（states + times）。
    轨迹的数据系由 ``state_frame`` 标量注明，惯性几何另存
    ``states_gcrs_km``（#584），时刻共用 times，段键自带数据系标注。
    ``tli_epoch`` 原样存（UTC 字符串或 JD_TDB 浮点）。数值历元才入
    索引区间列（UTC 字符串历元不作区间过滤）。``details`` 块原样存
    （后端 details 字段 + #575 结构化机动事件，共用约定）。无轨迹
    （组装失败或搜索零结果）不建记录。

    Args:
        request: ``TransferDesignRequest``（已校验、含默认值）。
        result: ``TransferDesignResult``。
    """
    trajectory = getattr(result, "trajectory", None)
    trajectory_times = getattr(result, "trajectory_times", None)
    if trajectory is None or trajectory_times is None:
        return None
    # 惯性段（#584）：与主几何同行对齐。缺位（low_thrust/零结果）不落段
    gcrs_trajectory = getattr(result, "trajectory_gcrs_km", None)
    arrays = transfer_segment_arrays(trajectory, trajectory_times, gcrs_trajectory)
    tof_sec = _details_tof_sec(result.details)

    meta = _base_meta(
        source_tool="transfer_design",
        source_record_id=None,
        classification={
            "orbit_family": None,
            "libration_point": None,
            "orbit_class": None,
            "jacobi": None,
            "amplitude": None,
            "has_cr3bp": False,
            "has_ephemeris": False,
        },
        status=result.status,
        cause=result.cause,
        message=result.message,
        scalars={
            "transfer_type": result.transfer_type,
            "delta_v_km_s": numeric_or_none(result.delta_v),
            "tli_epoch": _sanitize_value(request.tli_epoch),
            "tof_sec": tof_sec,
            "state_frame": result.state_frame,
            "n_points": int(np.asarray(trajectory).shape[0]),
        },
        request=_request_snapshot(request),
    )
    meta["details"] = _details_block(result)
    return meta, arrays


def _details_block(result: Any) -> dict[str, Any]:
    """record 的 details 块：后端 details 字段原样 + 结构化机动事件（#575）。

    dataclass/dict 字段逐个 JSON 化（ndarray 转 list）。``maneuver_events``
    取结果顶层按约定给出的字段（元组 of ``ManeuverEvent``），空列表原样保留。
    """
    details = getattr(result, "details", None)
    if dataclasses.is_dataclass(details) and not isinstance(details, type):
        block = {
            field.name: _sanitize_value(getattr(details, field.name))
            for field in dataclasses.fields(details)
        }
    elif isinstance(details, dict):
        block = {key: _sanitize_value(value) for key, value in details.items()}
    else:
        block = {}
    block["maneuver_events"] = [
        {
            "kind": event.kind,
            "t_sec": event.t_sec,
            "dv_km_s": event.dv_km_s,
            "note": event.note,
        }
        for event in getattr(result, "maneuver_events", ()) or ()
    ]
    return block


def _details_tof_sec(details: Any) -> float | None:
    """details 里的飞行时间秒。四个脉冲后端有、low_thrust 无。"""
    if dataclasses.is_dataclass(details) and not isinstance(details, type):
        return numeric_or_none(getattr(details, "tof_sec", None))
    if isinstance(details, dict):
        return numeric_or_none(details.get("tof_sec"))
    return None


def _base_meta(
    *,
    source_tool: str,
    source_record_id: str | None,
    classification: dict[str, Any],
    status: ConvergenceState,
    cause: FailureCause,
    message: str,
    scalars: dict[str, Any],
    request: dict[str, Any],
    family_id: str | None = None,
    member_index: int | None = None,
) -> dict[str, Any]:
    """记录元数据的公共框架。schema_version/record_id/created_at/arrays
    指针由存储引擎在写入时填写。族维度默认不带族归属
    （``family_id``/``member_index`` 均为 None）。"""
    return {
        "source_tool": source_tool,
        "source_record_id": source_record_id,
        "family_id": family_id,
        "member_index": member_index,
        "classification": classification,
        "status": ConvergenceState(status).value,
        "cause": FailureCause(cause).value,
        "message": message,
        "scalars": scalars,
        "request": request,
        "tags": [],
        "note": "",
    }


def _request_snapshot(request: Any) -> dict[str, Any]:
    """原始请求模型的 JSON 快照（可追溯、可复算）。

    非 JSON 原生类型的字段值（EphemerisTable、EngineLayout 等）以类型
    标记 + 摘要表示，保证快照可序列化。
    """
    raw = request.model_dump()
    if isinstance(raw.get("shape"), dict):
        shape = raw.pop("shape")
        for block in ("window", "advanced"):
            nested = raw.pop(block, None)
            if isinstance(nested, dict):
                raw.update(nested)
        raw.update(shape)
    elif isinstance(raw.get("family"), dict):
        family = raw.pop("family")
        for block in ("window", "advanced"):
            nested = raw.pop(block, None)
            if isinstance(nested, dict):
                raw.update(nested)
        raw.update(family)
    return {key: _sanitize_value(value) for key, value in raw.items()}


def _sanitize_value(value: Any) -> Any:
    """递归序列化为 JSON 兼容类型。非原生对象给类型标记摘要。"""
    if value is None or isinstance(value, (str, int, float, bool)):
        if isinstance(value, float) and not math.isfinite(value):
            return None
        return value
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (list, tuple)):
        return [_sanitize_value(item) for item in value]
    if isinstance(value, dict):
        return {str(key): _sanitize_value(item) for key, item in value.items()}
    if hasattr(value, "position_km") and hasattr(value, "velocity_mps"):
        return {"_type": "EphemerisTable", "points": len(value.year)}
    return {"_type": type(value).__name__, "repr": repr(value)}


def _member_jacobi(system: Any, orbit: Any) -> float | None:
    """成员初态 Jacobi 常数。系统不具备该能力时为 None。"""
    if system is None or not hasattr(system, "get_jacobi_constant"):
        return None
    return finite_or_none(system.get_jacobi_constant(orbit.states[0]))


def _envelope(values: list[float]) -> list[float] | None:
    if not values:
        return None
    return [min(values), max(values)]
