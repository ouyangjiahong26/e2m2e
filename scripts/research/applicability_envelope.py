#!/usr/bin/env python
"""模型适用包络与验收（#967）。

按 #951 与 #967 的硬阈值，汇总 #954、#955、#956、#957、#960、#963、#964
与 #966 的已运行结果，判定杨驰航相对运动模型在高保真拟 DRO 抵近观测中
的适用包络。脚本只聚合研究结果，不重新传播轨道，也不放宽阈值。

阈值
----

线性误差不超过 5%，每段放大不超过 10 倍，模态系数一周期漂移不超过 5%，
特征值模相对误差不超过 5%，特征向量子空间夹角不超过 5 度，参考闭合残差优于
1 km 与 1 mm/s，终端位置误差不超过 100 m，禁入球违约不超过 5%，速度
增量相对开环增加不超过 10%。

来源
----

参考闭合残差取 #954 与 MR !1000 的 32 节点 z 规范搜索结果。频闪 Floquet 与
模态漂移取 #955 与 MR !1001 在 2026-01-01 历元的结果。线性有效域取 #956
与 MR !1002。差分光压取 #960 与 MR !1009。逐段修正取 #963 与 MR !1008。
闭环 UKF 取 #964 与 MR !1010。三方法对比取 #966 与 MR !1011。力项差分
预算取 #957 与 MR !1005。每个常量都带 issue、MR 与来源文档注释。

用法
----

    .venv/bin/python scripts/research/applicability_envelope.py \\
        --output /tmp/applicability_envelope.md \\
        --json /tmp/applicability_envelope.json

脚本不加载 SPICE，不访问内核，可在没有计算资产的机器上重新运行。
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

__all__ = [
    "MISSION_CASES",
    "SENSITIVITY_ANCHORS",
    "THRESHOLDS",
    "ThresholdSpec",
    "evaluate_envelope",
    "interpolate_sensitivity",
    "minimum_segments",
    "render_markdown",
]


@dataclass(frozen=True)
class ThresholdSpec:
    """一条硬阈值的定义。"""

    key: str
    label: str
    threshold: float
    unit: str
    scope: str


THRESHOLDS: dict[str, ThresholdSpec] = {
    "linear_error": ThresholdSpec("linear_error", "5% 线性误差", 0.05, "相对误差", "mission"),
    "segment_amplification": ThresholdSpec(
        "segment_amplification", "每段放大不超过 10 倍", 10.0, "倍", "mission"
    ),
    "modal_coefficient_drift": ThresholdSpec(
        "modal_coefficient_drift", "模态系数一周期漂移", 0.05, "相对漂移", "mode"
    ),
    "eigenvalue_modulus_error": ThresholdSpec(
        "eigenvalue_modulus_error", "特征值模相对误差", 0.05, "相对误差", "mode"
    ),
    "subspace_angle": ThresholdSpec("subspace_angle", "特征向量子空间夹角", 5.0, "度", "mode"),
    "closure_position": ThresholdSpec("closure_position", "参考闭合位置", 1.0, "km", "reference"),
    "closure_velocity": ThresholdSpec("closure_velocity", "参考闭合速度", 1.0, "mm/s", "reference"),
    "terminal_position": ThresholdSpec("terminal_position", "终端位置误差", 0.1, "km", "mission"),
    "keep_out_violation": ThresholdSpec(
        "keep_out_violation", "禁入球违约", 0.05, "比例", "mission"
    ),
    "delta_v_increase": ThresholdSpec("delta_v_increase", "速度增量增加", 0.10, "比例", "mission"),
}


@dataclass(frozen=True)
class SourceRef:
    """一条结果的来源。"""

    issue: str
    mr: str
    document: str
    note: str = ""


@dataclass(frozen=True)
class Observation:
    """某条阈值的一次已运行观测。"""

    value: float
    case: str
    source: SourceRef
    note: str = ""


@dataclass(frozen=True)
class CaseRecord:
    """一个任务级算例的阈值指标。"""

    key: str
    label: str
    segments: int | None
    inplane_km: float | None
    normal_km: float | None
    force_subset: str
    protocol: str
    terminal_position_km: float | None
    total_dv_m_s: float | None
    baseline_dv_m_s: float | None
    segment_amplification: float | None
    keep_out_violation: float | None
    linear_error_pass: bool | None
    source: SourceRef


@dataclass(frozen=True)
class ConstraintVerdict:
    """一条阈值的判定结果。"""

    key: str
    label: str
    threshold: float
    unit: str
    scope: str
    observed: float
    observed_case: str
    closest: float
    closest_case: str
    status: str
    ratio: float
    source_issue: str
    source_mr: str
    source_document: str
    note: str


SOURCE_954 = SourceRef("#954", "!1000", "MR !1000 描述与 #954 issue 评论", "高保真闭合搜索的负结果")
SOURCE_955 = SourceRef("#955", "!1001", "MR !1001 描述", "2026-01-01 历元频闪 Floquet 结果")
SOURCE_956 = SourceRef("#956", "!1002", "MR !1002 描述", "2026-01-01 历元线性有效域结果")
SOURCE_960 = SourceRef(
    "#960", "!1009", "docs/plans/differential-srp-noise.md", "差分光压与过程噪声"
)
SOURCE_963 = SourceRef(
    "#963", "!1008", "docs/plans/segment-correction-frequency.md", "逐段修正频率"
)
SOURCE_964 = SourceRef(
    "#964", "!1010", "docs/plans/closed-loop-ukf-proximity.md", "闭环 UKF 最终结果"
)
SOURCE_966 = SourceRef("#966", "!1011", "docs/plans/method-comparison.md", "三方法对比")
SOURCE_957 = SourceRef("#957", "!1005", "docs/plans/force-difference-budget.md", "力项差分预算")

#: 参考闭合残差与模态阈值的已运行观测。键为阈值名。
REFERENCE_OBSERVATIONS: dict[str, tuple[Observation, ...]] = {
    "closure_position": (
        Observation(
            469.0,
            "32 节点 z 规范最小二乘，300 次评估",
            SOURCE_954,
            "最佳闭合位置残差，无规范档为 505 km",
        ),
        Observation(
            505.0,
            "32 节点无规范最小二乘，300 次评估",
            SOURCE_954,
            "无规范档位置残差",
        ),
        Observation(
            450000.0,
            "四历元全模型 16 节点上界",
            SOURCE_954,
            "四历元闭合残差 7.7e3 至 4.5e5 km 的上界",
        ),
    ),
    "closure_velocity": (
        Observation(
            796.0,
            "32 节点 z 规范最小二乘，300 次评估",
            SOURCE_954,
            "最佳闭合速度残差，无规范档为 1500 mm/s",
        ),
        Observation(
            1500.0,
            "32 节点无规范最小二乘，300 次评估",
            SOURCE_954,
            "无规范档速度残差",
        ),
    ),
    "eigenvalue_modulus_error": (
        Observation(
            3.551,
            "高保真频闪 k=10 最大模相对误差",
            SOURCE_955,
            "十周期最大模相对误差",
        ),
        Observation(
            0.189,
            "高保真频闪 k=0 面内复对模相对误差上限",
            SOURCE_955,
            "一周期谱已经偏离 CR3BP",
        ),
        Observation(
            0.051,
            "高保真频闪 k=0 面内复对模相对误差下限",
            SOURCE_955,
            "全表最小模相对误差",
        ),
    ),
    "subspace_angle": (
        Observation(
            89.0,
            "高保真频闪 k=10 最大 principal angle",
            SOURCE_955,
            "由 1.5533 rad 换算，全周期范围 0.0421 至 1.5533 rad",
        ),
        Observation(
            2.41,
            "高保真频闪全周期最小 principal angle",
            SOURCE_955,
            "由 0.0421 rad 换算，只在部分周期边界出现",
        ),
    ),
    "modal_coefficient_drift": (
        Observation(
            1.766381,
            "1 km 径向探针 k=1 全体系数相对 CR3BP 漂移",
            SOURCE_955,
            "系数向量相对 CR3BP 的范数漂移",
        ),
        Observation(
            35.957265,
            "1 km 径向探针 k=10 全体系数相对 CR3BP 漂移",
            SOURCE_955,
            "十周期系数向量相对 CR3BP 的范数漂移",
        ),
    ),
}

#: 线性误差敏感性锚点。键为阈值，值为方向与误差量到 10 周期最大分离量的映射。
#: 边界单位 km，速度误差边界表示该相对速度误差阈值对应的分离量。
SENSITIVITY_ANCHORS: dict[float, dict[tuple[str, str], float]] = {
    0.01: {
        ("radial", "position"): 0.489,
        ("radial", "velocity"): 0.665,
        ("along_track", "position"): 6.45,
        ("along_track", "velocity"): 8.92,
    },
    0.05: {
        ("radial", "position"): 2.54,
        ("radial", "velocity"): 3.47,
        ("along_track", "position"): 33.5,
        ("along_track", "velocity"): 46.3,
    },
    0.10: {
        ("radial", "position"): 5.21,
        ("radial", "velocity"): 7.08,
        ("along_track", "position"): 68.3,
        ("along_track", "velocity"): 94.3,
    },
}

#: 5% 线性误差在各弧长下的最大分离量，km。键为方向与误差量。
LINEAR_BOUNDARY_5PCT: dict[tuple[str, str], dict[float, float]] = {
    ("radial", "position"): {0.1: 1000.0, 1.0: 1000.0, 10.0: 2.54},
    ("radial", "velocity"): {0.1: 1000.0, 1.0: 1000.0, 10.0: 3.47},
    ("along_track", "position"): {0.1: 1000.0, 1.0: 588.0, 10.0: 33.5},
    ("along_track", "velocity"): {0.1: 1000.0, 1.0: 1000.0, 10.0: 46.3},
}


#: 任务级已运行算例。#963 表中数值取自 docs/plans/segment-correction-frequency.md，
#: #964 与 #966 的 MR 尚未合并，数值取自 MR 描述。
MISSION_CASES: tuple[CaseRecord, ...] = (
    CaseRecord(
        "full_1km_7",
        "全模型，面内 1 km，每周期 7 段",
        7,
        1.0,
        0.4,
        "full",
        "three_pulse",
        0.000219,
        2.358088,
        0.307112,
        20.8305,
        0.0,
        True,
        SOURCE_963,
    ),
    CaseRecord(
        "full_1km_14",
        "全模型，面内 1 km，每周期 14 段",
        14,
        1.0,
        0.4,
        "full",
        "three_pulse",
        0.000040,
        3.851369,
        0.307112,
        31.6684,
        0.0,
        True,
        SOURCE_963,
    ),
    CaseRecord(
        "full_1km_21",
        "全模型，面内 1 km，每周期 21 段",
        21,
        1.0,
        0.4,
        "full",
        "three_pulse",
        0.000017,
        5.141742,
        0.307112,
        50.7897,
        0.0,
        True,
        SOURCE_963,
    ),
    CaseRecord(
        "full_2km_7",
        "全模型，面内 2 km，每周期 7 段",
        7,
        2.0,
        0.8,
        "full",
        "three_pulse",
        0.000227,
        2.502434,
        0.307086,
        20.8305,
        0.0,
        True,
        SOURCE_963,
    ),
    CaseRecord(
        "full_2km_14",
        "全模型，面内 2 km，每周期 14 段",
        14,
        2.0,
        0.8,
        "full",
        "three_pulse",
        0.000042,
        4.105062,
        0.307086,
        31.6684,
        0.0,
        True,
        SOURCE_963,
    ),
    CaseRecord(
        "full_2km_21",
        "全模型，面内 2 km，每周期 21 段",
        21,
        2.0,
        0.8,
        "full",
        "three_pulse",
        0.000018,
        5.392885,
        0.307086,
        50.7897,
        0.0,
        True,
        SOURCE_963,
    ),
    CaseRecord(
        "point_mass_1km_7",
        "质点基准，面内 1 km，每周期 7 段",
        7,
        1.0,
        0.4,
        "point_mass",
        "three_pulse",
        0.000198,
        2.354328,
        0.307112,
        20.8263,
        0.0,
        True,
        SOURCE_963,
    ),
    CaseRecord(
        "earth_ns_1km_7",
        "加地球非球形，面内 1 km，每周期 7 段",
        7,
        1.0,
        0.4,
        "earth_non_spherical",
        "three_pulse",
        0.000198,
        2.354306,
        0.307112,
        20.8262,
        0.0,
        True,
        SOURCE_963,
    ),
    CaseRecord(
        "moon_ns_1km_7",
        "加月球非球形，面内 1 km，每周期 7 段",
        7,
        1.0,
        0.4,
        "moon_non_spherical",
        "three_pulse",
        0.000198,
        2.354258,
        0.307112,
        20.8265,
        0.0,
        True,
        SOURCE_963,
    ),
    CaseRecord(
        "ukf_4pulse",
        "闭环 UKF，1 km 与 100 mm/s 定轨误差界，四脉冲方案",
        None,
        1.0,
        None,
        "full",
        "four_pulse",
        0.230,
        0.493,
        0.447051,
        None,
        0.0,
        None,
        SOURCE_964,
    ),
    CaseRecord(
        "ukf_3pulse",
        "闭环 UKF，1 km 与 100 mm/s 定轨误差界，统一到三脉冲基准",
        None,
        1.0,
        None,
        "full",
        "three_pulse",
        0.230,
        0.493,
        0.307112,
        None,
        0.0,
        None,
        SOURCE_964,
    ),
    CaseRecord(
        "open_loop",
        "开环 CR3BP，高保真执行",
        None,
        1.0,
        0.4,
        "full",
        "four_pulse",
        29723.234619,
        0.447051,
        0.447051,
        None,
        0.0,
        None,
        SOURCE_966,
    ),
)

#: 不直接对应单条阈值、但用于包络判读的已运行结果。
CONTEXT_OBSERVATIONS: tuple[dict[str, Any], ...] = (
    {
        "issue": "#960",
        "mr": "!1009",
        "document": "docs/plans/differential-srp-noise.md",
        "quantity": "t0 差分光压加速度",
        "value": 7.050481e-08,
        "unit": "m/s2",
        "note": "目标 A/m 0.01、追踪器 0.02、Cr 1.5",
    },
    {
        "issue": "#960",
        "mr": "!1009",
        "document": "docs/plans/differential-srp-noise.md",
        "quantity": "十周期差分光压归因位置",
        "value": 6655.485,
        "unit": "km",
        "note": "1 km 间隔、Delta Cr 0，超过参考闭合与终端阈值",
    },
    {
        "issue": "#957",
        "mr": "!1005",
        "document": "docs/plans/force-difference-budget.md",
        "quantity": "1 km 间隔地球非球形差分加速度",
        "value": 4.426e-14,
        "unit": "m/s2",
        "note": "十周期状态差 2.070 km 与 2.496e-03 m/s",
    },
    {
        "issue": "#966",
        "mr": "!1011",
        "document": "MR !1011 描述",
        "quantity": "无路线满足全部硬阈值",
        "value": 0.0,
        "unit": "计数",
        "note": "7 段终端 0.219 m，闭环 UKF 最好 0.230 km，开环 29723 km",
    },
)

#: 力项子集的中文标签。
FORCE_SUBSET_LABELS = {
    "point_mass": "质点基准",
    "earth_non_spherical": "加地球非球形",
    "moon_non_spherical": "加月球非球形",
    "full": "全模型",
}


def minimum_segments(monodromy_norm: float, allowed_amplification: float = 10.0) -> int:
    """按单周期 STM 范数与每段允许放大给出每周期段数下限。

    Args:
        monodromy_norm: 单周期 STM 的 2 范数，须为正有限数。
        allowed_amplification: 每段允许的最大放大倍数，须大于 1。

    Returns:
        每周期最少段数。

    Raises:
        ValueError: 范数非正有限或允许放大不大于 1。
    """
    if not math.isfinite(monodromy_norm) or monodromy_norm <= 0.0:
        raise ValueError(f"单周期 STM 范数须为正有限数，当前 {monodromy_norm}")
    if allowed_amplification <= 1.0:
        raise ValueError(f"每段允许放大须大于 1，当前 {allowed_amplification}")
    return max(
        1,
        int(math.ceil(math.log(monodromy_norm) / math.log(allowed_amplification))),
    )


#: 观测选择规则。闭合取最佳残差，模态取十周期窗口内的最坏值，
#: 模态系数取一周期内按同一规则得到的观测。
OBSERVATION_SELECTION = {
    "closure_position": "min",
    "closure_velocity": "min",
    "eigenvalue_modulus_error": "max",
    "subspace_angle": "max",
    "modal_coefficient_drift": "min",
}

#: 任务级阈值名。
MISSION_THRESHOLD_KEYS = (
    "linear_error",
    "segment_amplification",
    "terminal_position",
    "keep_out_violation",
    "delta_v_increase",
)


def _select_observation(key: str, observations: tuple[Observation, ...]) -> Observation:
    """按选择规则选出用于判定的观测。"""
    mode = OBSERVATION_SELECTION[key]
    values = [item.value for item in observations]
    target = min(values) if mode == "min" else max(values)
    return next(item for item in observations if item.value == target)


def _verdict_from_observations(
    key: str, observations: tuple[Observation, ...]
) -> ConstraintVerdict:
    """由参考或模态观测构造阈值判定。"""
    spec = THRESHOLDS[key]
    chosen = _select_observation(key, observations)
    closest = min(item.value for item in observations)
    closest_item = next(item for item in observations if item.value == closest)
    status = "pass" if chosen.value <= spec.threshold else "fail"
    return ConstraintVerdict(
        key=key,
        label=spec.label,
        threshold=spec.threshold,
        unit=spec.unit,
        scope=spec.scope,
        observed=chosen.value,
        observed_case=chosen.case,
        closest=closest,
        closest_case=closest_item.case,
        status=status,
        ratio=chosen.value / spec.threshold,
        source_issue=chosen.source.issue,
        source_mr=chosen.source.mr,
        source_document=chosen.source.document,
        note=chosen.note,
    )


def _dv_increase(case: CaseRecord) -> float | None:
    """返回相对开环基准的速度增量增加比例。"""
    if case.total_dv_m_s is None or case.baseline_dv_m_s is None:
        return None
    if case.baseline_dv_m_s <= 0.0:
        return None
    return case.total_dv_m_s / case.baseline_dv_m_s - 1.0


def _case_value(case: CaseRecord, key: str) -> float | None:
    """返回算例在一条任务级阈值上的观测值。"""
    if key == "segment_amplification":
        return case.segment_amplification
    if key == "terminal_position":
        return case.terminal_position_km
    if key == "keep_out_violation":
        return case.keep_out_violation
    if key == "delta_v_increase":
        return _dv_increase(case)
    if key == "linear_error":
        if case.linear_error_pass is None:
            return None
        return 0.0 if case.linear_error_pass else THRESHOLDS[key].threshold * 2.0
    return None


def _case_status(case: CaseRecord, key: str) -> str:
    """返回算例在一条任务级阈值上的状态。"""
    value = _case_value(case, key)
    if value is None:
        return "not_reported"
    if key == "linear_error":
        return "pass" if case.linear_error_pass else "fail"
    return "pass" if value <= THRESHOLDS[key].threshold else "fail"


def _closest_case() -> CaseRecord:
    """选出通过任务级阈值最多、违约最轻的算例。"""
    ranked: list[tuple[int, float, float, CaseRecord]] = []
    for case in MISSION_CASES:
        if case.force_subset != "full":
            continue
        statuses = [_case_status(case, key) for key in MISSION_THRESHOLD_KEYS]
        passed = statuses.count("pass")
        ratios = []
        for key in MISSION_THRESHOLD_KEYS:
            value = _case_value(case, key)
            if value is not None and _case_status(case, key) == "fail":
                ratios.append(value / THRESHOLDS[key].threshold)
        worst_ratio = max(ratios) if ratios else 0.0
        terminal = case.terminal_position_km
        terminal = terminal if terminal is not None else math.inf
        ranked.append((passed, -worst_ratio, -terminal, case))
    ranked.sort(key=lambda item: (item[0], item[1], item[2]), reverse=True)
    return ranked[0][3]


def _mission_verdict(closest: CaseRecord, key: str) -> ConstraintVerdict:
    """由最接近算例构造任务级阈值判定。"""
    spec = THRESHOLDS[key]
    if key == "linear_error":
        # #956 MR !1002：10 周期径向 1、10、100、1000 km 的位置误差为
        # 2.03%、18.8%、85%、196%。1 km 是任务基准分离量。
        observed = 0.0203
        observed_case = "10 周期径向 1 km 位置相对误差"
        source = SOURCE_956
        closest_value = 0.0203
        closest_case = observed_case
        note = "1 km 分离在 10 周期内通过，径向边界 2.54 km"
    else:
        observed = _case_value(closest, key)
        if observed is None:
            raise ValueError(f"最接近算例缺少阈值 {key} 的观测")
        observed_case = closest.label
        source = closest.source
        values = [
            (value, case.label)
            for case in MISSION_CASES
            if (value := _case_value(case, key)) is not None
        ]
        closest_value, closest_case = min(values, key=lambda item: item[0])
        note = ""
    status = "pass" if observed <= spec.threshold else "fail"
    return ConstraintVerdict(
        key=key,
        label=spec.label,
        threshold=spec.threshold,
        unit=spec.unit,
        scope=spec.scope,
        observed=observed,
        observed_case=observed_case,
        closest=closest_value,
        closest_case=closest_case,
        status=status,
        ratio=observed / spec.threshold,
        source_issue=source.issue,
        source_mr=source.mr,
        source_document=source.document,
        note=note,
    )


def interpolate_sensitivity(
    threshold: float,
    direction: str = "radial",
    quantity: str = "position",
) -> float:
    """按 1%、5%、10% 锚点在 log10 坐标上插值 10 周期最大分离量。

    阈值低于 1% 时返回 1% 锚点，高于 10% 时返回 10% 锚点，不外推。
    边界单位 km，速度误差边界表示该相对速度误差阈值对应的分离量。

    Args:
        threshold: 线性误差阈值，取 0 到 1 之间的小数。
        direction: ``radial`` 或 ``along_track``。
        quantity: ``position`` 或 ``velocity``。

    Returns:
        插值后的最大分离量，km。

    Raises:
        ValueError: 阈值非正，或方向与误差量未知。
    """
    if not math.isfinite(threshold) or threshold <= 0.0:
        raise ValueError(f"阈值须为正有限数，当前 {threshold}")
    key = (direction, quantity)
    if key not in SENSITIVITY_ANCHORS[0.05]:
        raise ValueError(f"未知方向或误差量 {key!r}")
    anchors = {level: values[key] for level, values in SENSITIVITY_ANCHORS.items()}
    levels = sorted(anchors)
    if threshold <= levels[0]:
        return anchors[levels[0]]
    if threshold >= levels[-1]:
        return anchors[levels[-1]]
    for low, high in zip(levels, levels[1:], strict=False):
        if low <= threshold <= high:
            if threshold == low:
                return anchors[low]
            if threshold == high:
                return anchors[high]
            fraction = (math.log10(threshold) - math.log10(low)) / (
                math.log10(high) - math.log10(low)
            )
            value = math.log10(anchors[low]) + fraction * (
                math.log10(anchors[high]) - math.log10(anchors[low])
            )
            return float(10.0**value)
    raise ValueError(f"阈值 {threshold} 不在锚点区间内")


def _sensitivity_rows() -> list[dict[str, float]]:
    """把敏感性锚点整理成表格行。"""
    rows = []
    for level in sorted(SENSITIVITY_ANCHORS):
        values = SENSITIVITY_ANCHORS[level]
        rows.append(
            {
                "threshold": level,
                "radial_position_km": values[("radial", "position")],
                "radial_velocity_km": values[("radial", "velocity")],
                "along_track_position_km": values[("along_track", "position")],
                "along_track_velocity_km": values[("along_track", "velocity")],
            }
        )
    return rows


def _force_subset_rows() -> list[dict[str, Any]]:
    """整理 1 km、7 段算例的力项子集速度增量。"""
    rows = []
    for case in MISSION_CASES:
        if case.segments != 7 or case.inplane_km != 1.0:
            continue
        increase = _dv_increase(case)
        rows.append(
            {
                "force_subset": case.force_subset,
                "label": FORCE_SUBSET_LABELS[case.force_subset],
                "total_dv_m_s": case.total_dv_m_s,
                "baseline_dv_m_s": case.baseline_dv_m_s,
                "increase": increase,
                "passes_delta_v": bool(increase is not None and increase <= 0.10),
                "source_issue": case.source.issue,
                "source_mr": case.source.mr,
            }
        )
    return rows


def _dimension_rows(passed_keys: set[str] | None = None) -> list[dict[str, Any]]:
    """给出分离量、弧长、振幅与力项子集的单独上界。

    Args:
        passed_keys: 已通过的阈值键集合。维度可行要求其全部阻断阈值通过。
    """
    rows = [
        {
            "key": "separation",
            "label": "分离量",
            "tested": "0.1、1、10、100、1000 km",
            "individual_best": "10 周期径向 2.54 km，沿轨 33.5 km，短弧不小于 1000 km 受网格上限",
            "feasible": False,
            "blocked_by": ["closure_position", "closure_velocity", "eigenvalue_modulus_error"],
        },
        {
            "key": "arc",
            "label": "弧长",
            "tested": "0.1、1、10 个频闪周期",
            "individual_best": "0.1 km 分离下 10 周期仍在 5% 内，网格上限",
            "feasible": False,
            "blocked_by": ["closure_position", "closure_velocity", "subspace_angle"],
        },
        {
            "key": "amplitude",
            "label": "绕飞振幅",
            "tested": "面内 1 km 与 2 km，法向 0.4 km 与 0.8 km",
            "individual_best": "2 km 档终端 0.000227 km 通过，速度增量增加 714.90%",
            "feasible": False,
            "blocked_by": ["delta_v_increase", "segment_amplification"],
        },
        {
            "key": "force_subset",
            "label": "力项子集",
            "tested": "质点基准、加地球非球形、加月球非球形、全模型",
            "individual_best": "加月球非球形 7 段总速度增量 2.354258 m/s，增加 666.58%",
            "feasible": False,
            "blocked_by": ["delta_v_increase", "closure_velocity"],
        },
    ]
    keys = passed_keys or set()
    for row in rows:
        row["feasible"] = set(row["blocked_by"]) <= keys
    return rows


def _case_payload(case: CaseRecord) -> dict[str, Any]:
    """把算例整理成可序列化字典。"""
    return {
        "key": case.key,
        "label": case.label,
        "segments": case.segments,
        "inplane_km": case.inplane_km,
        "normal_km": case.normal_km,
        "force_subset": case.force_subset,
        "protocol": case.protocol,
        "terminal_position_km": case.terminal_position_km,
        "total_dv_m_s": case.total_dv_m_s,
        "baseline_dv_m_s": case.baseline_dv_m_s,
        "delta_v_increase": _dv_increase(case),
        "segment_amplification": case.segment_amplification,
        "keep_out_violation": case.keep_out_violation,
        "statuses": {key: _case_status(case, key) for key in MISSION_THRESHOLD_KEYS},
        "source_issue": case.source.issue,
        "source_mr": case.source.mr,
        "source_document": case.source.document,
    }


def evaluate_envelope() -> dict[str, Any]:
    """评估全部阈值并返回包络结论。

    Returns:
        含 ``feasible``、``constraints``、``binding``、``near_misses``、
        ``dimensions``、``closest_case``、``sensitivity`` 与 ``force_subsets``
        的字典。
    """
    verdicts: list[ConstraintVerdict] = []
    for key in (
        "closure_position",
        "closure_velocity",
        "eigenvalue_modulus_error",
        "subspace_angle",
        "modal_coefficient_drift",
    ):
        verdicts.append(_verdict_from_observations(key, REFERENCE_OBSERVATIONS[key]))
    closest = _closest_case()
    for key in MISSION_THRESHOLD_KEYS:
        verdicts.append(_mission_verdict(closest, key))
    failures = sorted(
        (item for item in verdicts if item.status == "fail"),
        key=lambda item: item.ratio,
        reverse=True,
    )
    near_misses = []
    for key in MISSION_THRESHOLD_KEYS:
        candidates = [
            (
                _case_value(case, key),
                case,
            )
            for case in MISSION_CASES
            if case.force_subset == "full"
            and _case_value(case, key) is not None
            and _case_status(case, key) == "fail"
        ]
        if not candidates:
            continue
        value, case = min(candidates, key=lambda item: item[0])
        near_misses.append(
            {
                "key": key,
                "case": case.label,
                "observed": value,
                "threshold": THRESHOLDS[key].threshold,
                "ratio": value / THRESHOLDS[key].threshold,
            }
        )
    near_misses.sort(key=lambda item: item["ratio"])
    feasible = all(item.status == "pass" for item in verdicts)
    passed_keys = {item.key for item in verdicts if item.status == "pass"}
    dimensions = _dimension_rows(passed_keys)
    if feasible:
        envelope = {
            "status": "insufficient_data",
            "separation_km": None,
            "arc_periods": None,
            "inplane_amplitude_km": None,
            "force_subset": None,
            "reason": "全部阈值通过，但现有网格只覆盖离散档位，未求解各维度边界",
        }
    else:
        envelope = {
            "status": "empty",
            "separation_km": None,
            "arc_periods": None,
            "inplane_amplitude_km": None,
            "force_subset": None,
            "reason": "参考闭合、Floquet 模态与任务级阈值至少各有一项不满足",
        }
    return {
        "feasible": feasible,
        "envelope": envelope,
        "constraints": [asdict(item) for item in verdicts],
        "binding": [asdict(item) for item in failures],
        "near_misses": near_misses[:6],
        "dimensions": dimensions,
        "closest_case": _case_payload(closest),
        "cases": [_case_payload(case) for case in MISSION_CASES],
        "sensitivity": _sensitivity_rows(),
        "force_subsets": _force_subset_rows(),
        "context": list(CONTEXT_OBSERVATIONS),
        "sources": [
            asdict(source)
            for source in (
                SOURCE_954,
                SOURCE_955,
                SOURCE_956,
                SOURCE_957,
                SOURCE_960,
                SOURCE_963,
                SOURCE_964,
                SOURCE_966,
            )
        ],
    }


def _format_value(value: float | None, unit: str) -> str:
    """按单位格式化数值。"""
    if value is None:
        return "无数据"
    if unit in {"比例", "相对误差", "相对漂移"}:
        return f"{value * 100.0:.6g}%"
    if unit == "倍":
        return f"{value:.6g} 倍"
    return f"{value:.7g} {unit}"


def _status_text(status: str) -> str:
    """把状态翻成中文。"""
    return {"pass": "通过", "fail": "不满足", "not_reported": "未报告"}.get(status, status)


def _source_text(issue: str, mr: str) -> str:
    """把 issue 与 MR 编号拼成来源。"""
    return f"{issue} {mr}"


def render_markdown(payload: dict[str, Any]) -> str:
    """把包络结论渲染成 Markdown。"""
    lines = ["# 模型适用包络与验收（#967）", ""]
    lines.append(
        "本脚本只聚合已运行的研究结果，不重新传播轨道，也不放宽 #967 的阈值。"
        "参考闭合、模态漂移、线性有效域、差分光压与逐段修正分别取 #954、#955、"
        "#956、#960 与 #963 的已合并结果。三方法对比取 #966 与 `docs/plans/"
        "method-comparison.md`，闭环 UKF 取 #964 与 `docs/plans/"
        "closed-loop-ukf-proximity.md`。"
    )
    lines.append("")
    lines.append("## 包络结论")
    lines.append("")
    if not payload["feasible"]:
        lines.append("不存在满足全部硬阈值的包络。")
    elif payload["envelope"]["status"] == "insufficient_data":
        lines.append("既有观测全部通过，但本次网格不足以给出包络边界数值。")
    else:
        lines.append("存在满足全部硬阈值的包络。")
    lines.append("")
    lines.append("| 维度 | 测试范围 | 单独最好结果 | 是否满足全部阈值 |")
    lines.append("| --- | --- | --- | --- |")
    for row in payload["dimensions"]:
        lines.append(
            f"| {row['label']} | {row['tested']} | {row['individual_best']} | "
            f"{'是' if row['feasible'] else '否'} |"
        )
    lines.append("")
    if payload["envelope"]["status"] == "empty":
        lines.append(
            "满足全部阈值的最大分离量、弧长、振幅与力项子集均为空。参考闭合与 "
            "Floquet 模态阈值与任务尺度无关，先于任务级阈值把包络压空。"
        )
    else:
        lines.append("包络数值未给出。原因：" + payload["envelope"]["reason"] + "。")
    lines.append("")
    lines.append("## 逐阈值判定")
    lines.append("")
    lines.append("| 阈值 | 阈值 | 观测 | 观测算例 | 判定 | 阈值比 | 来源 |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- |")
    for item in payload["constraints"]:
        lines.append(
            f"| {item['label']} | {_format_value(item['threshold'], item['unit'])} | "
            f"{_format_value(item['observed'], item['unit'])} | {item['observed_case']} | "
            f"{_status_text(item['status'])} | {item['ratio']:.4g} | "
            f"{_source_text(item['source_issue'], item['source_mr'])} |"
        )
    lines.append("")
    lines.append("阈值比是观测值与阈值之比，大于 1 表示不满足。")
    lines.append("")
    lines.append("## 绑定约束排序")
    lines.append("")
    lines.append("| 名次 | 阈值 | 观测 | 阈值 | 阈值比 | 来源 |")
    lines.append("| ---: | --- | --- | --- | ---: | --- |")
    for index, item in enumerate(payload["binding"], start=1):
        lines.append(
            f"| {index} | {item['label']} | "
            f"{_format_value(item['observed'], item['unit'])} | "
            f"{_format_value(item['threshold'], item['unit'])} | {item['ratio']:.4g} | "
            f"{_source_text(item['source_issue'], item['source_mr'])} |"
        )
    lines.append("")
    if payload["binding"]:
        top_labels = "、".join(item["label"] for item in payload["binding"][:3])
        lines.append(f"绑定的前三项是{top_labels}。")
        reference_keys = {
            "closure_position",
            "closure_velocity",
            "eigenvalue_modulus_error",
            "subspace_angle",
            "modal_coefficient_drift",
        }
        if {item["key"] for item in payload["binding"][:3]} <= reference_keys:
            lines.append("它们与任务控制无关，增加修正频率或缩小振幅都不能改变。")
    else:
        lines.append("本次评估没有不满足的阈值。")
    lines.append("")
    lines.append("## 最接近的观测")
    lines.append("")
    lines.append("| 阈值 | 算例 | 观测 | 阈值 | 阈值比 |")
    lines.append("| --- | --- | --- | --- | ---: |")
    for item in payload["near_misses"]:
        spec = THRESHOLDS[item["key"]]
        lines.append(
            f"| {spec.label} | {item['case']} | "
            f"{_format_value(item['observed'], spec.unit)} | "
            f"{_format_value(item['threshold'], spec.unit)} | {item['ratio']:.4g} |"
        )
    lines.append("")
    near_by_key = {item["key"]: item for item in payload["near_misses"]}
    delta_miss = near_by_key.get("delta_v_increase")
    terminal_miss = near_by_key.get("terminal_position")
    if delta_miss is not None:
        spec = THRESHOLDS["delta_v_increase"]
        sentence = (
            f"{delta_miss['case']} 的 {_format_value(delta_miss['observed'], spec.unit)} "
            f"最接近 {_format_value(spec.threshold, spec.unit)} 阈值"
        )
        if terminal_miss is not None:
            terminal_spec = THRESHOLDS["terminal_position"]
            sentence += (
                f"，但终端 {_format_value(terminal_miss['observed'], terminal_spec.unit)} "
                f"不满足 {_format_value(terminal_spec.threshold, terminal_spec.unit)}"
            )
        lines.append(sentence + "。")
        lines.append("")
    closest = payload["closest_case"]
    lines.append("## 最接近算例")
    lines.append("")
    lines.append(f"按通过任务级阈值最多、违约最轻选出：{closest['label']}。")
    lines.append("")
    lines.append("| 指标 | 数值 | 阈值 | 判定 |")
    lines.append("| --- | --- | --- | --- |")
    checks = [
        ("终端位置", closest["terminal_position_km"], 0.1, "km"),
        ("每段放大", closest["segment_amplification"], 10.0, "倍"),
        ("速度增量增加", closest["delta_v_increase"], 0.10, "比例"),
        ("禁入球违约", closest["keep_out_violation"], 0.05, "比例"),
    ]
    for label, value, threshold, unit in checks:
        status = "通过" if value is not None and value <= threshold else "不满足"
        lines.append(
            f"| {label} | {_format_value(value, unit)} | "
            f"{_format_value(threshold, unit)} | {status} |"
        )
    linear_status = closest["statuses"]["linear_error"]
    lines.append(
        f"| 线性误差 5% | {_status_text(linear_status)} | 5% | {_status_text(linear_status)} |"
    )
    lines.append("")
    lines.append("线性误差的观测边界见敏感性表，未报告时按未报告处理。")
    lines.append("")
    lines.append("## 线性误差敏感性")
    lines.append("")
    lines.append("| 阈值 | 径向位置 km | 径向速度 km | 沿轨位置 km | 沿轨速度 km |")
    lines.append("| ---: | ---: | ---: | ---: | ---: |")
    for row in payload["sensitivity"]:
        lines.append(
            f"| {row['threshold'] * 100.0:g}% | {row['radial_position_km']:g} | "
            f"{row['radial_velocity_km']:g} | {row['along_track_position_km']:g} | "
            f"{row['along_track_velocity_km']:g} |"
        )
    lines.append("")
    lines.append(
        "表内为 10 周期最大分离量。速度列是该相对速度误差阈值对应的分离量，"
        "不是速度本身。1% 与 5% 之间、5% 与 10% 之间可按 log10 插值。"
    )
    lines.append("")
    lines.append("## 力项子集")
    lines.append("")
    lines.append("| 力项子集 | 总速度增量 m/s | 基线 m/s | 增加 | 是否满足 10% |")
    lines.append("| --- | ---: | ---: | ---: | --- |")
    for row in payload["force_subsets"]:
        increase = row["increase"]
        increase_text = f"{increase * 100.0:.2f}%" if increase is not None else "无数据"
        lines.append(
            f"| {row['label']} | {row['total_dv_m_s']:.6f} | "
            f"{row['baseline_dv_m_s']:.6f} | {increase_text} | "
            f"{'是' if row['passes_delta_v'] else '否'} |"
        )
    lines.append("")
    lines.append("四种力项子集的 7 段速度增量差异小于 0.2%，阈值不因力项子集而改变。")
    lines.append("")
    lines.append("## 相关结果")
    lines.append("")
    lines.append("| 量 | 数值 | 来源 | 说明 |")
    lines.append("| --- | --- | --- | --- |")
    for item in payload["context"]:
        lines.append(
            f"| {item['quantity']} | {_format_value(item['value'], item['unit'])} | "
            f"{_source_text(item['issue'], item['mr'])} | {item['note']} |"
        )
    lines.append("")
    lines.append("## 限制")
    lines.append("")
    lines.append("限制按来源分别记录。")
    lines.append("")
    lines.append(
        "- 参考闭合 #954 使用月球 360 阶，搜索是受限评估的负结果，不是不存在闭合解的证明。"
    )
    lines.append("- 线性有效域 #956 使用月球 10 阶，速度边界是分离量，不是速度误差。")
    lines.append("- 逐段修正 #963 使用月球 60 阶，不含差分光压与导航执行误差。")
    lines.append("- 闭环 UKF #964 包含目标导航估计与量测噪声。")
    lines.append(
        "- 以上结果均为单历元 2026-01-01，任务级算例不含相对论与差分光压。"
        "逐段修正为单种子，闭环 UKF 为两组种子实现，最优算例不可复现。"
    )
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    """命令行入口。"""
    parser = argparse.ArgumentParser(description="汇总模型适用包络与验收（#967）")
    parser.add_argument("--output", type=Path, help="Markdown 输出路径")
    parser.add_argument("--json", type=Path, help="JSON 输出路径")
    args = parser.parse_args(argv)

    payload = evaluate_envelope()
    markdown = render_markdown(payload)
    if args.output is not None:
        args.output.write_text(markdown + "\n", encoding="utf-8")
    else:
        print(markdown)
    if args.json is not None:
        args.json.write_text(
            json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
