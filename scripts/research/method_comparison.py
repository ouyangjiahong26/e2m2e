#!/usr/bin/env python
"""对比三条抵近观测求解方法（#966）。

本脚本把 #951 下同一条抵近观测任务、同一初值的三种求解方法的已有实测结果
整理成可复现的对比表，给出排序、适用条件与失效模式。三种方法是：

1. 开环 CR3BP。按 #961 的 CR3BP 标称四脉冲计划开环执行，用 #954 的
   高保真模型传播，不做中途修正。
2. 开环加高保真逐段修正。按 #963 的段首终端位置打靶，在每周期 7、14、
   21 段的扫描下修正。
3. 闭环 UKF。按 #964 的目标绝对状态 UKF 与每周期一次观测弧更新，弧后
   重算标称计划并施加脉冲。

本脚本不重新传播轨道。来源数值是各条 MR 与结果文档中的实测值，逐项写在
:data:`DEFAULT_CASES` 并注明 issue 与 MR 编号。脚本只做指标归一、阈值判定、
排序、Markdown 与 JSON 输出。重新运行三种方法请分别使用
``scripts/research/proximity_mission_model.py``、
``scripts/research/segment_correction_frequency.py`` 与
``scripts/research/closed_loop_ukf_proximity.py``。

任务模型
--------

三种方法共用 #961 的任务模型。目标取 #954 的 2:1 地月拟 DRO 成员，即
33 点、法向振幅 0.0255 的环面在截面相位 1.5 pi 的状态，频闪周期
3.397136 TU，约 14.7520 d。观测窗口 10 个频闪周期，其中接近 1 个周期、
绕飞 8 个周期、撤离 1 个周期。绕飞面内 1 km、法向 0.4 km，禁入球
0.1 km，接近从目标当地径向 10 km 出发，撤离到当地径向 50 km。观测
走廊取目标当地径向，基准半角 60 度，扫描 30、45、60、75 度。历元
2026-01-01T00:00:00 UTC。高保真模型为 EGM96 地球 10 阶、GRGM900C
月球 60 阶、地球与月球固体潮、太阳与金星木星第三体、炮弹光压
5 m2、500 kg、Cr 1.5 与地月圆锥阴影。

指标与阈值
----------

终端误差取相对 CR3BP 标称终端相对状态的偏差，位置单位 km，速度单位
m/s。总速度增量按各脉冲合矢量范数求和。相对开环增加按各自脉冲方案
的开环基准计算。逐段修正不施加原标称第四脉冲，用三脉冲方案，1 km
振幅的基准为 0.307112 m/s。开环 CR3BP 与闭环 UKF 用四脉冲方案，基准
为 0.447051 m/s。这两种基准不能混用，表中逐行给出脉冲方案与基准。分阶段
速度增量按接近、绕飞与撤离拆分，开环行为标称脉冲，逐段修正行为修正
脉冲。禁入球阈值比为相对距离小于 0.1 km 的采样比例。走廊可见比例取
60 度径向走廊。

硬阈值取终端位置误差不超过 100 m，总速度增量相对同一脉冲方案的开环基准
增加不超过 10%，禁入球阈值比不超过 5%。缺少任一指标的算例不能判为
满足全部硬阈值。为了说明不同脉冲方案之间的量级，脚本另给出统一三脉冲基准
的增加比例，闭环 UKF 的 0.493 m/s 统一后约为 60.53%。

排序规则
--------

先按是否满足全部硬阈值分组，满足者在前。组内按终端位置误差升序，
再按总速度增量升序，最后按算例键。缺少终端误差的算例排在已知值之后。
没有算例满足全部硬阈值时，排名靠前只表示终端误差更小，不表示速度
增量可以接受，判读时必须同时看阈值列与分阶段速度增量。

用法
----

    .venv/bin/python scripts/research/method_comparison.py --output /tmp/method_comparison.md

加 ``--json /tmp/method_comparison.json`` 输出结构化结果。
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.proximity_mission_model import (  # noqa: E402
    DEFAULT_APPROACH_KM,
    DEFAULT_APPROACH_PERIODS,
    DEFAULT_CORRIDOR_DEG,
    DEFAULT_CORRIDOR_SCAN_DEG,
    DEFAULT_DEPARTURE_KM,
    DEFAULT_DEPARTURE_PERIODS,
    DEFAULT_EPOCH,
    DEFAULT_INPLANE_KM,
    DEFAULT_KEEP_OUT_KM,
    DEFAULT_NORMAL_KM,
    DEFAULT_PERIODS,
)

__all__ = [
    "DEFAULT_CASES",
    "DEFAULT_METHOD_NOTES",
    "DEFAULT_SCAN_SUMMARY",
    "DEFAULT_THRESHOLDS",
    "DEFAULT_VARIANTS",
    "FOUR_IMPULSE_OPEN_LOOP_DV_M_S",
    "SCHEME_FOUR_IMPULSE",
    "SCHEME_LABELS",
    "SCHEME_THREE_IMPULSE",
    "THREE_IMPULSE_OPEN_LOOP_DV_M_S",
    "TWO_KM_THREE_IMPULSE_OPEN_LOOP_DV_M_S",
    "ComparisonEntry",
    "ComparisonThresholds",
    "GateStatus",
    "MethodCase",
    "MethodNote",
    "TaskModel",
    "build_comparison",
    "comparison_payload",
    "dv_increase_ratio",
    "evaluate_gates",
    "json_payload",
    "render_markdown",
    "render_table",
    "unified_three_impulse_ratio",
]

#: 四脉冲方案的 CR3BP 标称总速度增量，m/s。来源 #961 计划，#963 开环行
#: 与它一致到 3e-8 m/s。闭环 UKF 的总速度增量仍按这一脉冲方案统计。
FOUR_IMPULSE_OPEN_LOOP_DV_M_S = 0.44705109982845653

#: 三脉冲方案的 CR3BP 开环基准，m/s。逐段修正不施加原标称第四脉冲，
#: 开环基准取同振幅 CR3BP 前三脉冲之和，1 km 振幅为 0.307112 m/s。
THREE_IMPULSE_OPEN_LOOP_DV_M_S = 0.307112

#: 2 km 振幅的三脉冲开环基准，m/s。来源只给出相对增加比例，这里由
#: 2.502434 / (1 + 7.1490) 反算并取 0.307085。
TWO_KM_THREE_IMPULSE_OPEN_LOOP_DV_M_S = 0.307085

#: 脉冲方案标识。逐段修正用三脉冲方案，开环 CR3BP 与闭环 UKF 用四脉冲方案。
SCHEME_THREE_IMPULSE = "three_impulse"
SCHEME_FOUR_IMPULSE = "four_impulse"
SCHEME_LABELS = {
    SCHEME_THREE_IMPULSE: "三脉冲",
    SCHEME_FOUR_IMPULSE: "四脉冲",
}

#: 拟 DRO 种子参数，来源 #961。
SEED_GRID = 33
SEED_AMPLITUDE = 0.0255
SEED_PERIOD_TU = 3.3971363358870206
SEED_PERIOD_DAYS = 14.7520

#: 任务阶段顺序，用于分阶段速度增量的表头与 JSON 字段。
PHASE_ORDER = ("approach", "flyaround", "departure")
PHASE_LABELS = {"approach": "接近", "flyaround": "绕飞", "departure": "撤离"}

#: 方法标识。
METHOD_OPEN_LOOP = "open_loop_cr3bp"
METHOD_SEGMENT = "segment_correction"
METHOD_CLOSED_LOOP = "closed_loop_ukf"
METHOD_LABELS = {
    METHOD_OPEN_LOOP: "开环 CR3BP",
    METHOD_SEGMENT: "开环加高保真逐段修正",
    METHOD_CLOSED_LOOP: "闭环 UKF",
}
TRUTH_MODEL_LABELS = {"cr3bp": "CR3BP", "high_fidelity": "高保真"}

#: MethodCase 保存的径向可见比例对应的走廊半角，度。
CORRIDOR_VISIBILITY_DEG = 60.0


@dataclass(frozen=True)
class TaskModel:
    """三种方法共用的任务模型，字段与 #961 一致。

    Attributes:
        epoch: 起始历元，UTC。
        periods: 观测窗口，频闪周期。
        approach_periods: 接近时长，频闪周期。
        flyaround_periods: 绕飞时长，频闪周期。
        departure_periods: 撤离时长，频闪周期。
        inplane_km: 绕飞面内振幅，km。
        normal_km: 绕飞法向振幅，km。
        keep_out_km: 禁入球半径，km。
        approach_km: 接近出发点当地径向距离，km。
        departure_km: 撤离终点当地径向距离，km。
        corridor_deg: 观测走廊基准半角，度。
        corridor_scan_deg: 走廊扫描半角，度。
        seed_grid: 拟 DRO 环面网格点数。
        seed_amplitude: 拟 DRO 法向振幅。
        seed_period_tu: 频闪周期，TU。
        seed_period_days: 频闪周期，d。
    """

    epoch: str = DEFAULT_EPOCH
    periods: float = DEFAULT_PERIODS
    approach_periods: float = DEFAULT_APPROACH_PERIODS
    flyaround_periods: float = (
        DEFAULT_PERIODS - DEFAULT_APPROACH_PERIODS - DEFAULT_DEPARTURE_PERIODS
    )
    departure_periods: float = DEFAULT_DEPARTURE_PERIODS
    inplane_km: float = DEFAULT_INPLANE_KM
    normal_km: float = DEFAULT_NORMAL_KM
    keep_out_km: float = DEFAULT_KEEP_OUT_KM
    approach_km: float = DEFAULT_APPROACH_KM
    departure_km: float = DEFAULT_DEPARTURE_KM
    corridor_deg: float = DEFAULT_CORRIDOR_DEG
    corridor_scan_deg: tuple[float, ...] = DEFAULT_CORRIDOR_SCAN_DEG
    seed_grid: int = SEED_GRID
    seed_amplitude: float = SEED_AMPLITUDE
    seed_period_tu: float = SEED_PERIOD_TU
    seed_period_days: float = SEED_PERIOD_DAYS


DEFAULT_TASK = TaskModel()


@dataclass(frozen=True)
class ComparisonThresholds:
    """硬阈值。

    Attributes:
        terminal_position_km: 终端位置误差上限，km。
        dv_increase_ratio: 总速度增量相对开环 CR3BP 的增加比例上限。
        keep_out_violation_fraction: 禁入球阈值比上限。
        corridor_deg: 报告可见比例所用的走廊半角，度。
    """

    terminal_position_km: float = 0.1
    dv_increase_ratio: float = 0.10
    keep_out_violation_fraction: float = 0.05
    corridor_deg: float = DEFAULT_CORRIDOR_DEG


DEFAULT_THRESHOLDS = ComparisonThresholds()


@dataclass(frozen=True)
class MethodCase:
    """一种方法的实测结果。

    Attributes:
        key: 算例键，用于稳定排序与 JSON。
        method: 方法标识，取 :data:`METHOD_LABELS` 的键。
        label: 算例名称。
        truth_model: 终端误差所用的真值模型，``cr3bp`` 或 ``high_fidelity``。
        pulse_scheme: 脉冲方案，``three_impulse`` 或 ``four_impulse``。
        open_loop_dv_m_s: 同一脉冲方案下的开环 CR3BP 基准速度增量，m/s。
        source_issue: 来源 issue 编号。
        source_mr: 来源 MR 编号。
        source_detail: 来源位置说明。
        terminal_position_error_km: 终端位置误差，km。``None`` 表示未报告。
        terminal_velocity_error_m_s: 终端速度误差，m/s。``None`` 表示未报告。
        total_dv_m_s: 总速度增量，m/s。
        phase_dv_m_s: 分阶段速度增量，按接近、绕飞、撤离排列。``None``
            表示源结果未按阶段拆分。
        phase_dv_kind: 分阶段数值的定义，``nominal``、``correction`` 或
            ``unreported``。
        keep_out_violation_fraction: 禁入球阈值比。``None`` 表示未报告。
        corridor_visibility_60deg: 60 度径向走廊的可见比例。``None`` 表示未报告。
        segments_per_period: 每周期修正段数。开环与闭环方法为 ``None``。
        notes: 定义与来源的补充说明。
        reported_dv_increase_ratio: 来源直接给出的相对开环增加比例。用于
            保留来源百分比的舍入值，并校验与总量、基准复算值一致。
    """

    key: str
    method: str
    label: str
    truth_model: str
    pulse_scheme: str
    open_loop_dv_m_s: float
    source_issue: int
    source_mr: int
    source_detail: str
    terminal_position_error_km: float | None
    terminal_velocity_error_m_s: float | None
    total_dv_m_s: float | None
    phase_dv_m_s: tuple[tuple[str, float], ...] | None
    phase_dv_kind: str
    keep_out_violation_fraction: float | None
    corridor_visibility_60deg: float | None
    segments_per_period: int | None = None
    notes: str = ""
    reported_dv_increase_ratio: float | None = None


@dataclass(frozen=True)
class GateStatus:
    """一种方法对三项硬阈值的判定。

    Attributes:
        position: 终端位置阈值。``None`` 表示缺数据，不能判定。
        dv_increase: 速度增量阈值。``None`` 表示缺数据。
        keep_out: 禁入球阈值。``None`` 表示缺数据。
    """

    position: bool | None
    dv_increase: bool | None
    keep_out: bool | None

    @property
    def feasible(self) -> bool:
        """三项阈值都已知且都满足时为真。"""
        return self.position is True and self.dv_increase is True and self.keep_out is True

    @property
    def met(self) -> int:
        """已知且满足的阈值数量。"""
        return sum(value is True for value in (self.position, self.dv_increase, self.keep_out))

    @property
    def known(self) -> int:
        """有数据可判定的阈值数量。"""
        return sum(value is not None for value in (self.position, self.dv_increase, self.keep_out))


@dataclass(frozen=True)
class ComparisonEntry:
    """排序后的对比行。

    Attributes:
        case: 方法实测结果。
        gates: 阈值判定。
        dv_increase_ratio: 计算得到的速度增量增加比例。``None`` 表示缺数据。
    """

    case: MethodCase
    gates: GateStatus
    dv_increase_ratio: float | None


@dataclass(frozen=True)
class MethodNote:
    """一种方法的适用条件与失效模式。

    Attributes:
        method: 方法标识。
        applicability: 适用条件。
        failure_modes: 失效模式列表。
    """

    method: str
    applicability: str
    failure_modes: tuple[str, ...]


@dataclass(frozen=True)
class ScanSummary:
    """来源扫描的摘要行。

    Attributes:
        item: 扫描项目。
        result: 结果说明。
        source: 来源 issue 与 MR。
    """

    item: str
    result: str
    source: str


#: 主对比算例。数值逐项来自来源 MR 与结果文档，不由本脚本重新传播。
DEFAULT_CASES: tuple[MethodCase, ...] = (
    MethodCase(
        key="open_loop_high_fidelity",
        method=METHOD_OPEN_LOOP,
        label="开环 CR3BP，高保真开环执行",
        truth_model="high_fidelity",
        pulse_scheme=SCHEME_FOUR_IMPULSE,
        open_loop_dv_m_s=FOUR_IMPULSE_OPEN_LOOP_DV_M_S,
        source_issue=961,
        source_mr=1006,
        source_detail="MR !1006 Evidence 与 #963 全模型开环行",
        terminal_position_error_km=29723.234619212533,
        terminal_velocity_error_m_s=168.6108943738094,
        total_dv_m_s=FOUR_IMPULSE_OPEN_LOOP_DV_M_S,
        phase_dv_m_s=(
            ("approach", 0.02585669345648001 + 0.04711796302948983),
            ("flyaround", 0.0),
            ("departure", 0.23413708125960075 + 0.13993933234415434),
        ),
        phase_dv_kind="nominal",
        keep_out_violation_fraction=0.0,
        corridor_visibility_60deg=0.3092478982049534,
        notes=(
            "四脉冲方案。CR3BP 模型内复飞终端距离 50.405 km，横向偏差 "
            "5.583 km，速度 0.368 m/s，60 度径向可见比例 0.0952。高保真"
            "开环相对 CR3BP 复飞终端的偏差列在本行。"
        ),
        reported_dv_increase_ratio=0.0,
    ),
    MethodCase(
        key="segment_7",
        method=METHOD_SEGMENT,
        label="逐段修正，7 段/周期",
        truth_model="high_fidelity",
        pulse_scheme=SCHEME_THREE_IMPULSE,
        open_loop_dv_m_s=THREE_IMPULSE_OPEN_LOOP_DV_M_S,
        source_issue=963,
        source_mr=1008,
        source_detail="MR !1008 修复后全模型 7 段行",
        terminal_position_error_km=0.00021881781077731668,
        terminal_velocity_error_m_s=0.1907056191395575,
        total_dv_m_s=2.358088,
        phase_dv_m_s=(
            ("approach", 0.6675499231070774),
            ("flyaround", 0.2417530343954867),
            ("departure", 1.1541451197424324),
        ),
        phase_dv_kind="correction",
        keep_out_violation_fraction=0.0,
        corridor_visibility_60deg=0.3069756873437855,
        segments_per_period=7,
        notes=(
            "三脉冲方案。修正律为段首单脉冲终端位置打靶，不施加原标称"
            "第四脉冲，总速度增量含前三脉冲与修正合矢量。"
        ),
        reported_dv_increase_ratio=6.6783,
    ),
    MethodCase(
        key="segment_14",
        method=METHOD_SEGMENT,
        label="逐段修正，14 段/周期",
        truth_model="high_fidelity",
        pulse_scheme=SCHEME_THREE_IMPULSE,
        open_loop_dv_m_s=THREE_IMPULSE_OPEN_LOOP_DV_M_S,
        source_issue=963,
        source_mr=1008,
        source_detail="MR !1008 修复后全模型 14 段行",
        terminal_position_error_km=4.0125888290608556e-05,
        terminal_velocity_error_m_s=0.10839288657162756,
        total_dv_m_s=3.851369,
        phase_dv_m_s=(
            ("approach", 1.9268573184198448),
            ("flyaround", 0.2791769832847413),
            ("departure", 1.3467491842168187),
        ),
        phase_dv_kind="correction",
        keep_out_violation_fraction=0.0,
        corridor_visibility_60deg=0.3144739831856396,
        segments_per_period=14,
        notes=(
            "三脉冲方案。修正律为段首单脉冲终端位置打靶，不施加原标称"
            "第四脉冲，总速度增量含前三脉冲与修正合矢量。"
        ),
        reported_dv_increase_ratio=11.5406,
    ),
    MethodCase(
        key="segment_21",
        method=METHOD_SEGMENT,
        label="逐段修正，21 段/周期",
        truth_model="high_fidelity",
        pulse_scheme=SCHEME_THREE_IMPULSE,
        open_loop_dv_m_s=THREE_IMPULSE_OPEN_LOOP_DV_M_S,
        source_issue=963,
        source_mr=1008,
        source_detail="MR !1008 修复后全模型 21 段行",
        terminal_position_error_km=1.7089217968700074e-05,
        terminal_velocity_error_m_s=0.07486764909653071,
        total_dv_m_s=5.141742,
        phase_dv_m_s=(
            ("approach", 3.153579693067945),
            ("flyaround", 0.28754172006531753),
            ("departure", 1.4007730771802729),
        ),
        phase_dv_kind="correction",
        keep_out_violation_fraction=0.0,
        corridor_visibility_60deg=0.3153828675301068,
        segments_per_period=21,
        notes=(
            "三脉冲方案。修正律为段首单脉冲终端位置打靶，不施加原标称"
            "第四脉冲，总速度增量含前三脉冲与修正合矢量。"
        ),
        reported_dv_increase_ratio=15.7423,
    ),
    MethodCase(
        key="closed_loop_best",
        method=METHOD_CLOSED_LOOP,
        label="闭环 UKF，定轨误差界 1 km / 100 mm/s",
        truth_model="high_fidelity",
        pulse_scheme=SCHEME_FOUR_IMPULSE,
        open_loop_dv_m_s=FOUR_IMPULSE_OPEN_LOOP_DV_M_S,
        source_issue=964,
        source_mr=1010,
        source_detail="docs/plans/closed-loop-ukf-proximity.md 种子 964 最优算例",
        terminal_position_error_km=0.230,
        terminal_velocity_error_m_s=0.000449,
        total_dv_m_s=0.493,
        phase_dv_m_s=None,
        phase_dv_kind="unreported",
        keep_out_violation_fraction=0.0,
        corridor_visibility_60deg=0.3007,
        notes=(
            "四脉冲方案。定轨误差界 1 km / 100 mm/s，默认过程噪声 "
            "7.05e-08 m/s2。终端速度误差源值 0.449 mm/s，换算为 "
            "0.000449 m/s。总速度增量包含标称接近出发脉冲与全部修正"
            "脉冲。终端位置、速度与总速度增量为结果表中的舍入值。"
            "禁入球违约 0 与 60 度可见比例 0.3007 取 #964 最终结果。"
            "分阶段速度增量源结果未报告。若统一到三脉冲基准 "
            "0.307112 m/s，0.493 m/s 增加约 60.53%。"
        ),
        reported_dv_increase_ratio=0.1028,
    ),
)

#: 灵敏度算例，只作补充，不进入主排序。
DEFAULT_VARIANTS: tuple[MethodCase, ...] = (
    MethodCase(
        key="segment_2km_7",
        method=METHOD_SEGMENT,
        label="逐段修正，面内 2 km，7 段/周期",
        truth_model="high_fidelity",
        pulse_scheme=SCHEME_THREE_IMPULSE,
        open_loop_dv_m_s=TWO_KM_THREE_IMPULSE_OPEN_LOOP_DV_M_S,
        source_issue=963,
        source_mr=1008,
        source_detail="MR !1008 修复后面内 2 km 扫描行",
        terminal_position_error_km=0.00022682722572965253,
        terminal_velocity_error_m_s=0.1921395513810168,
        total_dv_m_s=2.502434,
        phase_dv_m_s=None,
        phase_dv_kind="unreported",
        keep_out_violation_fraction=0.0,
        corridor_visibility_60deg=0.35491933651442853,
        segments_per_period=7,
        notes=(
            "三脉冲方案。绕飞面内 2 km、法向 0.8 km。2 km 开环基准由"
            "来源相对增加比例反算，最终脉冲方案分阶段速度增量未报告。"
        ),
        reported_dv_increase_ratio=7.1490,
    ),
    MethodCase(
        key="segment_2km_14",
        method=METHOD_SEGMENT,
        label="逐段修正，面内 2 km，14 段/周期",
        truth_model="high_fidelity",
        pulse_scheme=SCHEME_THREE_IMPULSE,
        open_loop_dv_m_s=TWO_KM_THREE_IMPULSE_OPEN_LOOP_DV_M_S,
        source_issue=963,
        source_mr=1008,
        source_detail="MR !1008 修复后面内 2 km 扫描行",
        terminal_position_error_km=4.204683160079125e-05,
        terminal_velocity_error_m_s=0.10857097742504161,
        total_dv_m_s=4.105062,
        phase_dv_m_s=None,
        phase_dv_kind="unreported",
        keep_out_violation_fraction=0.0,
        corridor_visibility_60deg=0.35764598954783006,
        segments_per_period=14,
        notes=(
            "三脉冲方案。绕飞面内 2 km、法向 0.8 km。2 km 开环基准由"
            "来源相对增加比例反算，最终脉冲方案分阶段速度增量未报告。"
        ),
        reported_dv_increase_ratio=12.3678,
    ),
    MethodCase(
        key="segment_2km_21",
        method=METHOD_SEGMENT,
        label="逐段修正，面内 2 km，21 段/周期",
        truth_model="high_fidelity",
        pulse_scheme=SCHEME_THREE_IMPULSE,
        open_loop_dv_m_s=TWO_KM_THREE_IMPULSE_OPEN_LOOP_DV_M_S,
        source_issue=963,
        source_mr=1008,
        source_detail="MR !1008 修复后面内 2 km 扫描行",
        terminal_position_error_km=1.7628753343660336e-05,
        terminal_velocity_error_m_s=0.0748369170509883,
        total_dv_m_s=5.392885,
        phase_dv_m_s=None,
        phase_dv_kind="unreported",
        keep_out_violation_fraction=0.0,
        corridor_visibility_60deg=0.3574187684617132,
        segments_per_period=21,
        notes=(
            "三脉冲方案。绕飞面内 2 km、法向 0.8 km。2 km 开环基准由"
            "来源相对增加比例反算，最终脉冲方案分阶段速度增量未报告。"
        ),
        reported_dv_increase_ratio=16.5615,
    ),
)

#: 来源扫描摘要，覆盖主表之外的定轨误差界、过程噪声和力项子集。
DEFAULT_SCAN_SUMMARY: tuple[ScanSummary, ...] = (
    ScanSummary(
        item="逐段修正力项子集",
        result=(
            "质点、加地球非球形、加月球非球形与全模型的总修正速度增量"
            "差异小于 0.2%，代价由 CR3BP 与星历质点模型的几何差异主导。"
        ),
        source="#963 / !1008",
    ),
    ScanSummary(
        item="逐段修正段数",
        result=(
            "本种子 CR3BP 单周期 STM 2 范数 48.8，按每段 10 倍放大给出 2 段。"
            "高保真拟 DRO 研究记录的 3e6 参考量级给出 7 段。绕飞段最大段放大在 7 段时"
            "已低于 10，接近段局部峰值随网格变细反而增大。"
        ),
        source="#963 / !1008",
    ),
    ScanSummary(
        item="闭环 UKF 定轨误差界",
        result=(
            "默认过程噪声 7.05e-08 m/s2 下，两组先验与噪声实现共 18 组，"
            "6 组完成、2 组丢失目标、10 组控制残差超限。最优算例为 "
            "1 km / 100 mm/s，终端 0.230089 km。控制残差超限为 0.101 至 "
            "0.804 km，丢失目标组的终端误差为 2409 至 4325 km。最优算例在"
            "第二个种子上不可复现。"
        ),
        source="#964 / !1010",
    ),
    ScanSummary(
        item="闭环 UKF 过程噪声",
        result=(
            "改用 #960 的 2 h 弧建议值 4.835e-06 m/s2 重跑四组，全部丢失目标。"
            "终端误差 7.5e5 至 5.8e8 km，修正脉冲 394 至 5913 m/s。"
        ),
        source="#964 / !1010",
    ),
    ScanSummary(
        item="观测时序",
        result=(
            "来源结果只覆盖每周期一次 2 h 观测弧、5 个测点、0.5 h 间距，"
            "未扫描其他观测时序。本对比不对时序外推。"
        ),
        source="#964 / !1010",
    ),
)

#: 方法适用条件与失效模式。
DEFAULT_METHOD_NOTES: tuple[MethodNote, ...] = (
    MethodNote(
        method=METHOD_OPEN_LOOP,
        applicability=(
            "任务弧长短、分离量小、动力学可用 CR3BP 近似，且不需要高保真"
            "终端精度。适合设计阶段构造标称几何、模态绕飞与速度增量下限，"
            "也适合作为另外两种方法的计划输入。"
        ),
        failure_modes=(
            (
                "星历、高阶引力与光压使目标绝对位置在十周期内漂移约 "
                "584951 km，开环终端误差 29723 km 与 168.6 m/s。"
            ),
            (
                "CR3BP 模型内复飞本身也不闭合，终端距离 50.405 km，横向"
                "偏差 5.583 km，速度 0.368 m/s，绕飞最大面内距离 5.148 km。"
                "原因是拟 DRO 目标不是严格周期轨道，一周期模态基在八个周期"
                "上只是近似有界。"
            ),
            "速度增量最低，只有 0.447 m/s，但高保真执行误差不可接受。",
        ),
    ),
    MethodNote(
        method=METHOD_SEGMENT,
        applicability=(
            "有高保真参考轨迹与相对 STM，可以在段首施加脉冲，终端位置"
            "要求 100 m 级，并且允许速度增量显著高于开环计划的观测任务。"
            "适合作为无法稳定定轨时的开环备份，也适合作为高保真标称计划"
            "重新设计起点。"
        ),
        failure_modes=(
            (
                "7 段每周期已满足 100 m 与禁入球阈值，但总速度增量 "
                "2.358 m/s，是三脉冲开环基准 0.307112 m/s 的 7.68 倍。"
                "14 段与 21 段把位置压到厘米级，总速度增量升到 3.851 与 "
                "5.142 m/s，分别是开环的 12.54 与 16.74 倍。"
            ),
            (
                "修正代价集中在接近与撤离。7 段时分别为 0.668 与 1.154 m/s，"
                "绕飞段每周期约 0.03 m/s，且随段数基本不变。仅提高修正频率"
                "不能把总速度增量压到 10% 预算内。"
            ),
            (
                "速度增量预算被 CR3BP 标称计划与高保真几何的不匹配占用，"
                "需要先在高保真相对动力学下重新设计接近、撤离与绕飞。"
            ),
            (
                "修复后不再施加原标称第四脉冲，开环基准改为同振幅 CR3BP "
                "前三脉冲之和。总速度增量比修复前减少末脉冲 0.1399 m/s，"
                "终端位置与速度误差不变。"
            ),
        ),
    ),
    MethodNote(
        method=METHOD_CLOSED_LOOP,
        applicability=(
            "目标可稳定定轨，观测弧与修正时序足够密，过程噪声与非线性"
            "角度更新可控，追踪器自身状态已知。理论上速度增量最省，"
            "适合需要自主更新目标状态的长弧观测。"
        ),
        failure_modes=(
            (
                "形式协方差坍缩。默认过程噪声下 18 组中 6 组完成、2 组丢失"
                "目标、10 组控制残差超限。最优算例 1 km / 100 mm/s 的终端位置"
                "误差仍有 0.230 km，超过 100 m 阈值。总速度增量 0.493 m/s "
                "按四脉冲基准 0.447051 m/s "
                "增加 10.28%，按三脉冲基准 0.307112 m/s 增加 60.53%，两种"
                "定义都超过 10% 预算。"
            ),
            (
                "近距离弧更新后形式方差被压到 100 m 雷达噪声以下，均值"
                "误差随后放大到 1000 至 100000 km，修正脉冲发散。"
            ),
            (
                "改用 #960 建议的大过程噪声后四组全部丢失目标，终端误差 "
                "7.5e5 至 5.8e8 km，修正脉冲 394 至 5913 m/s。增大过程噪声"
                "会放大 Sigma 点散布与控制增益，不能单独修复闭环。"
            ),
            (
                "#964 报告禁入球违约 0 与 60 度可见比例 0.3007，但未扫描观测"
                "时序。种子 964 的最优算例在种子 1964 上控制残差超限，单种子"
                "最优算例不可复现。负结果不外推到其他控制律、观测时序或滤波实现。"
            ),
        ),
    ),
)

#: 已知限制。
LIMITATIONS: tuple[str, ...] = (
    "来源数值是 #961、#963 与 #964 的实测结果，本脚本不重新传播轨道。",
    "闭环 UKF 数值取 #964 与 `docs/plans/closed-loop-ukf-proximity.md`。",
    (
        "闭环 UKF 行取种子 964 的最优算例。同一算例在种子 1964 上控制残差 "
        "0.804333 km 超过 0.1 km 容差，结果为 CONTROL_ERROR，单种子"
        "最优算例不可复现。#964 未报告分阶段速度增量，本表该列标为未报告。"
    ),
    (
        "逐段修正改用三脉冲方案，闭环 UKF 与开环 CR3BP 仍用四脉冲方案。"
        "表中相对增加逐行按各自脉冲方案计算，跨脉冲方案的百分比不能直接比较。"
        "闭环 UKF 的 0.493 m/s 统一到三脉冲基准为 60.53%。"
    ),
    "来源没有观测时序扫描，本对比不覆盖每周期一次 2 h 弧以外的时序。",
    (
        "单历元 2026-01-01。逐段修正为单种子，闭环 UKF 为两组种子实现。"
        "月球 60 阶，无相对论，逐段修正无追踪器导航误差，无目标机动，"
        "光压用炮弹光压模型。"
    ),
    ("排序只处理本表列出的算例。没有算例满足全部硬阈值，排名靠前不代表可以直接用于任务设计。"),
)


def dv_increase_ratio(total_dv_m_s: float, baseline_dv_m_s: float) -> float:
    """计算总速度增量相对开环基准的增加比例。

    Args:
        total_dv_m_s: 总速度增量，m/s。
        baseline_dv_m_s: 开环 CR3BP 基准速度增量，m/s。

    Returns:
        增加比例，0.10 表示增加 10%。

    Raises:
        ValueError: 输入非有限，或基准不为正。
    """
    if not math.isfinite(total_dv_m_s) or not math.isfinite(baseline_dv_m_s):
        raise ValueError("速度增量须为有限数")
    if baseline_dv_m_s <= 0.0:
        raise ValueError("开环基准速度增量须为正")
    return float(total_dv_m_s / baseline_dv_m_s - 1.0)


def evaluate_gates(
    case: MethodCase,
    thresholds: ComparisonThresholds = DEFAULT_THRESHOLDS,
    dv_increase: float | None = None,
) -> GateStatus:
    """按硬阈值判定一种方法。

    Args:
        case: 方法实测结果。
        thresholds: 硬阈值。
        dv_increase: 已计算的速度增量增加比例。``None`` 时由算例与基准
            在 :func:`build_comparison` 中预先计算。

    Returns:
        :class:`GateStatus`。缺数据的阈值为 ``None``。
    """
    position = (
        None
        if case.terminal_position_error_km is None
        else case.terminal_position_error_km <= thresholds.terminal_position_km
    )
    dv = None if dv_increase is None else dv_increase <= thresholds.dv_increase_ratio
    keep_out = (
        None
        if case.keep_out_violation_fraction is None
        else case.keep_out_violation_fraction <= thresholds.keep_out_violation_fraction
    )
    return GateStatus(position=position, dv_increase=dv, keep_out=keep_out)


def build_comparison(
    cases: tuple[MethodCase, ...] = DEFAULT_CASES,
    thresholds: ComparisonThresholds = DEFAULT_THRESHOLDS,
) -> tuple[ComparisonEntry, ...]:
    """计算阈值并排序，相对增加按每个算例自己的脉冲方案基准计算。

    来源记录的增加比例用于展示，只作一致性核对。阈值判定使用由总速度
    增量与开环基准复算的值，避免来源舍入把临界算例判成满足阈值。

    Args:
        cases: 方法实测结果。
        thresholds: 硬阈值。

    Returns:
        排序后的 :class:`ComparisonEntry` 元组。

    Raises:
        ValueError: 算例键重复，或算例的开环基准不为正。
    """
    keys = [case.key for case in cases]
    if len(keys) != len(set(keys)):
        raise ValueError("算例键重复")
    entries = []
    for case in cases:
        if case.open_loop_dv_m_s <= 0.0:
            raise ValueError(f"算例 {case.key} 的开环基准须为正")
        computed = (
            None
            if case.total_dv_m_s is None
            else dv_increase_ratio(case.total_dv_m_s, case.open_loop_dv_m_s)
        )
        ratio = computed
        if case.reported_dv_increase_ratio is not None:
            if computed is None:
                raise ValueError(f"算例 {case.key} 缺少总速度增量")
            if abs(case.reported_dv_increase_ratio - computed) > 1e-3:
                raise ValueError(f"算例 {case.key} 的来源增加比例与总量、基准复算值不一致")
            ratio = case.reported_dv_increase_ratio
        entries.append(
            ComparisonEntry(
                case=case,
                gates=evaluate_gates(case, thresholds, computed),
                dv_increase_ratio=ratio,
            )
        )
    entries.sort(key=_rank_key)
    return tuple(entries)


def unified_three_impulse_ratio(case: MethodCase) -> float | None:
    """把总速度增量统一到同振幅三脉冲基准后的增加比例。

    三脉冲方案算例直接用自己的基准。四脉冲方案算例用 1 km 三脉冲
    基准 0.307112 m/s 换算，用于说明跨脉冲方案的量级差异。

    Args:
        case: 方法实测结果。

    Returns:
        增加比例。总速度增量缺失时为 ``None``。
    """
    if case.total_dv_m_s is None:
        return None
    if case.pulse_scheme == SCHEME_THREE_IMPULSE:
        return (
            case.reported_dv_increase_ratio
            if case.reported_dv_increase_ratio is not None
            else dv_increase_ratio(case.total_dv_m_s, case.open_loop_dv_m_s)
        )
    return dv_increase_ratio(case.total_dv_m_s, THREE_IMPULSE_OPEN_LOOP_DV_M_S)


def _rank_key(entry: ComparisonEntry) -> tuple[Any, ...]:
    """排序键：可行优先，再按终端位置误差与总速度增量，缺失值置后。"""
    position = entry.case.terminal_position_error_km
    total_dv = entry.case.total_dv_m_s
    return (
        0 if entry.gates.feasible else 1,
        0 if position is not None else 1,
        position if position is not None else 0.0,
        0 if total_dv is not None else 1,
        total_dv if total_dv is not None else 0.0,
        entry.case.key,
    )


def _format_number(value: float | None, digits: int = 6) -> str:
    """格式化数值，缺失写为未报告，过小或过大用科学计数法。"""
    if value is None:
        return "未报告"
    if not math.isfinite(value):
        return "nan"
    if value == 0.0:
        return "0"
    if abs(value) < 1e-3 or abs(value) >= 1e5:
        return f"{value:.3e}"
    return f"{value:.{digits}f}"


def _format_visibility(value: float | None) -> str:
    """格式化可见比例，保留四位小数。"""
    if value is None:
        return "未报告"
    if not math.isfinite(value):
        return "nan"
    return f"{value:.4f}"


def _format_percent(value: float | None) -> str:
    """格式化增加比例，缺失写为未报告。"""
    if value is None:
        return "未报告"
    return f"{value * 100.0:+.2f}%"


def _format_gate(value: bool | None) -> str:
    """格式化阈值判定。"""
    if value is None:
        return "未知"
    return "通过" if value else "不通过"


def _format_phase_dv(case: MethodCase) -> str:
    """格式化分阶段速度增量。"""
    if case.phase_dv_m_s is None:
        return "未报告"
    parts = [
        f"{PHASE_LABELS.get(phase, phase)} {_format_number(value, 4)}"
        for phase, value in case.phase_dv_m_s
    ]
    kind = {"nominal": "标称", "correction": "修正"}.get(case.phase_dv_kind, "定义未报告")
    return "、".join(parts) + f"（{kind}）"


def _source_label(case: MethodCase) -> str:
    """格式化来源编号。"""
    return f"#{case.source_issue} / !{case.source_mr}"


def _validate_corridor(task: TaskModel) -> None:
    """拒绝与 MethodCase 可见比例字段不一致的走廊半角。

    Raises:
        ValueError: ``task.corridor_deg`` 不是 60 度。
    """
    if task.corridor_deg != CORRIDOR_VISIBILITY_DEG:
        raise ValueError(
            f"MethodCase 只保存 {CORRIDOR_VISIBILITY_DEG:g} 度径向可见比例，"
            f"task.corridor_deg 只能为 {CORRIDOR_VISIBILITY_DEG:g}"
        )


def render_table(
    entries: tuple[ComparisonEntry, ...],
    task: TaskModel = DEFAULT_TASK,
    thresholds: ComparisonThresholds = DEFAULT_THRESHOLDS,
) -> str:
    """生成通用对比表，元数据与阈值从参数派生。

    只渲染表头、对比表与排序说明，不包含只适用于默认算例的判读、扫描摘要
    与已知限制。调用方传入的算例与阈值必须与 task 一致。
    """
    _validate_corridor(task)
    lines = ["# 三条抵近观测求解方法对比（#966）", ""]
    lines.append("- 生成脚本：`scripts/research/method_comparison.py`")
    lines.append("- 来源：#961 / !1006、#963 / !1008、#964 / !1010")
    lines.append(f"- 历元：{task.epoch} UTC")
    lines.append(
        f"- 目标：{task.seed_grid} 点 {task.seed_amplitude:.4f} 拟 DRO，"
        f"频闪周期 {task.seed_period_tu:.6f} TU，约 {task.seed_period_days:.4f} d"
    )
    lines.append(
        f"- 任务窗口：{task.periods:g} 个频闪周期，接近 {task.approach_periods:g}、"
        f"绕飞 {task.flyaround_periods:g}、撤离 {task.departure_periods:g}"
    )
    lines.append(
        f"- 绕飞尺度：面内 {task.inplane_km:g} km，法向 {task.normal_km:g} km，"
        f"禁入球 {task.keep_out_km:g} km"
    )
    lines.append(
        f"- 接近与撤离：从当地径向 {task.approach_km:g} km 出发，撤离到 {task.departure_km:g} km"
    )
    lines.append(
        f"- 观测走廊：基准半角 {task.corridor_deg:g} 度，扫描 "
        + "、".join(f"{half:g}" for half in task.corridor_scan_deg)
        + " 度"
    )
    lines.append(
        f"- 开环基准：三脉冲方案 1 km 为 {THREE_IMPULSE_OPEN_LOOP_DV_M_S:.6f} m/s，"
        f"四脉冲方案为 {FOUR_IMPULSE_OPEN_LOOP_DV_M_S:.6f} m/s。相对增加逐行"
        "按该行脉冲方案的开环基准计算。"
    )
    lines.append(
        f"- 硬阈值：终端位置误差不超过 {thresholds.terminal_position_km * 1000.0:g} m，"
        f"总速度增量相对同一脉冲方案的开环基准增加不超过 "
        f"{thresholds.dv_increase_ratio * 100.0:g}%，"
        f"禁入球阈值比不超过 {thresholds.keep_out_violation_fraction * 100.0:g}%"
    )
    lines.append("")
    lines.append("## 对比表")
    lines.append("")
    lines.append(
        "| 排名 | 方法与算例 | 真值 | 脉冲方案 | 开环基准 m/s | "
        "终端位置误差 km | 终端速度误差 m/s | 总速度增量 m/s | 相对开环 | "
        f"分阶段速度增量 m/s | 禁入球违约 | {CORRIDOR_VISIBILITY_DEG:g} 度径向可见比例 | "
        "位置 | 增量 | 禁入球 | 全部阈值 | 来源 |"
    )
    lines.append(
        "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | "
        "---: | ---: | --- | --- | --- | --- | --- |"
    )
    for index, entry in enumerate(entries, start=1):
        case = entry.case
        truth = TRUTH_MODEL_LABELS.get(case.truth_model, case.truth_model)
        protocol = SCHEME_LABELS.get(case.pulse_scheme, case.pulse_scheme)
        lines.append(
            f"| {index} | {case.label} | {truth} | {protocol} | "
            f"{case.open_loop_dv_m_s:.6f} | "
            f"{_format_number(case.terminal_position_error_km)} | "
            f"{_format_number(case.terminal_velocity_error_m_s)} | "
            f"{_format_number(case.total_dv_m_s)} | "
            f"{_format_percent(entry.dv_increase_ratio)} | "
            f"{_format_phase_dv(case)} | "
            f"{_format_number(case.keep_out_violation_fraction)} | "
            f"{_format_visibility(case.corridor_visibility_60deg)} | "
            f"{_format_gate(entry.gates.position)} | "
            f"{_format_gate(entry.gates.dv_increase)} | "
            f"{_format_gate(entry.gates.keep_out)} | "
            f"{'是' if entry.gates.feasible else '否'} | {_source_label(case)} |"
        )
    lines.append("")
    feasible = [entry for entry in entries if entry.gates.feasible]
    lines.append(f"本表共 {len(entries)} 个算例，其中满足全部硬阈值的有 {len(feasible)} 个。")
    lines.append(
        "排序先按是否满足全部硬阈值分组，组内按终端位置误差升序，再按总"
        "速度增量升序。没有算例满足全部硬阈值时，排名靠前只表示终端误差"
        "更小，不表示速度增量可以接受。"
    )
    return "\n".join(lines)


def render_markdown() -> str:
    """生成默认算例的完整报告。

    判读、基准与扫描摘要固定使用默认算例，不接受外部算例与阈值。需要渲染
    其他算例时使用 :func:`render_table` 与 :func:`comparison_payload`。
    """
    lines = [render_table(build_comparison())]
    lines.append("")
    lines.append(
        "脉冲方案不同。逐段修正方法不施加原标称第四脉冲，开环基准取同振幅 "
        "CR3BP 前三脉冲之和，1 km 为 0.307112 m/s。闭环 UKF 与开环 CR3BP "
        "高保真执行仍按四脉冲标称 0.447051 m/s 计。表中相对增加逐行按各自"
        "脉冲方案计算，不能把 +10.28% 与 +667.83% 当作同一基准的比较。若把闭环 "
        "UKF 的 0.493 m/s 统一到三脉冲基准 0.307112 m/s，增加约 60.53%，"
        "仍超过 10%。"
    )
    lines.append("")
    lines.append(
        "从方法上看，逐段修正的 7、14、21 段都通过终端位置与禁入球阈值，但总"
        "速度增量分别是三脉冲开环的 7.68、12.54、16.74 倍，全部超出 10% "
        "预算。闭环 UKF 最优算例终端位置 0.230 km，四脉冲方案内增加 10.28%，"
        "统一到三脉冲基准约 60.53%，两项都未过阈值，且默认过程噪声下多数算例"
        "丢失目标。开环 CR3BP 的速度增量最低，但高保真终端误差 29723 km，"
        "不能直接执行。若要沿用现有 CR3BP 标称计划，7 段/周期是在满足 100 m "
        "与禁入球前提下的最低增量算例，但需要先在高保真相对动力学下重新设计"
        "接近与撤离，才可能进入 10% 预算。"
    )
    lines.append("")
    lines.append("## 方法适用条件与失效模式")
    lines.append("")
    for note in DEFAULT_METHOD_NOTES:
        lines.append(f"### {METHOD_LABELS[note.method]}")
        lines.append("")
        lines.append(f"适用条件：{note.applicability}")
        lines.append("")
        lines.append("失效模式：")
        for item in note.failure_modes:
            lines.append(f"- {item}")
        lines.append("")
    lines.append("## 灵敏度与扫描摘要")
    lines.append("")
    lines.append(
        "| 算例 | 脉冲方案 | 开环基准 m/s | 终端位置误差 km | 终端速度误差 m/s | "
        "总速度增量 m/s | 相对开环 | 禁入球违约 | 60 度径向可见比例 | 来源 |"
    )
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
    for case in DEFAULT_VARIANTS:
        ratio = (
            None
            if case.total_dv_m_s is None
            else dv_increase_ratio(case.total_dv_m_s, case.open_loop_dv_m_s)
        )
        protocol = SCHEME_LABELS.get(case.pulse_scheme, case.pulse_scheme)
        lines.append(
            f"| {case.label} | {protocol} | {case.open_loop_dv_m_s:.6f} | "
            f"{_format_number(case.terminal_position_error_km)} | "
            f"{_format_number(case.terminal_velocity_error_m_s)} | "
            f"{_format_number(case.total_dv_m_s)} | {_format_percent(ratio)} | "
            f"{_format_number(case.keep_out_violation_fraction)} | "
            f"{_format_visibility(case.corridor_visibility_60deg)} | {_source_label(case)} |"
        )
    lines.append("")
    lines.append("| 扫描项目 | 结果 | 来源 |")
    lines.append("| --- | --- | --- |")
    for summary in DEFAULT_SCAN_SUMMARY:
        lines.append(f"| {summary.item} | {summary.result} | {summary.source} |")
    lines.append("")
    lines.append("## 参考行：开环 CR3BP 在 CR3BP 模型内的复飞")
    lines.append("")
    lines.append("这一行不是高保真方法的结果，只说明 CR3BP 标称计划自身的闭合程度，不进入排序。")
    lines.append("")
    lines.append("| 项目 | 数值 | 来源 |")
    lines.append("| --- | ---: | --- |")
    lines.append("| 脉冲方案 | 四脉冲 | #961 / !1006 |")
    lines.append("| 终端相对距离 km | 50.405 | #961 / !1006 |")
    lines.append("| 相对理想终端的横向偏差 km | 5.583 | #961 / !1006 |")
    lines.append("| 终端相对速度 m/s | 0.368 | #961 / !1006 |")
    lines.append("| 总速度增量 m/s | 0.447 | #961 / !1006 |")
    lines.append("| 绕飞最大面内距离 km | 5.148 | #961 / !1006 |")
    lines.append("| 绕飞最小距离 km | 0.186 | #961 / !1006 |")
    lines.append("| 60 度径向可见比例 | 0.0952 | #961 / !1006 |")
    lines.append("")
    lines.append("## 已知限制")
    lines.append("")
    for item in LIMITATIONS:
        lines.append(f"- {item}")
    lines.append("")
    return "\n".join(lines)


def _case_payload(case: MethodCase) -> dict[str, Any]:
    """把方法结果转为 JSON 可写结构。"""
    return {
        "key": case.key,
        "method": case.method,
        "method_label": METHOD_LABELS.get(case.method, case.method),
        "label": case.label,
        "truth_model": case.truth_model,
        "truth_model_label": TRUTH_MODEL_LABELS.get(case.truth_model, case.truth_model),
        "pulse_scheme": case.pulse_scheme,
        "pulse_scheme_label": SCHEME_LABELS.get(case.pulse_scheme, case.pulse_scheme),
        "open_loop_dv_m_s": case.open_loop_dv_m_s,
        "segments_per_period": case.segments_per_period,
        "metrics": {
            "terminal_position_error_km": case.terminal_position_error_km,
            "terminal_velocity_error_m_s": case.terminal_velocity_error_m_s,
            "total_dv_m_s": case.total_dv_m_s,
            "phase_dv_m_s": None if case.phase_dv_m_s is None else dict(case.phase_dv_m_s),
            "phase_dv_kind": case.phase_dv_kind,
            "keep_out_violation_fraction": case.keep_out_violation_fraction,
            "corridor_visibility_60deg": case.corridor_visibility_60deg,
        },
        "source": {
            "issue": case.source_issue,
            "mr": case.source_mr,
            "detail": case.source_detail,
        },
        "notes": case.notes,
    }


def _entry_payload(entry: ComparisonEntry, rank: int | None = None) -> dict[str, Any]:
    """把一条排序结果转为 JSON 可写结构。"""
    payload = _case_payload(entry.case)
    if rank is not None:
        payload["rank"] = rank
    payload["dv_increase_ratio"] = entry.dv_increase_ratio
    payload["computed_dv_increase_ratio"] = (
        None
        if entry.case.total_dv_m_s is None
        else dv_increase_ratio(entry.case.total_dv_m_s, entry.case.open_loop_dv_m_s)
    )
    payload["reported_dv_increase_ratio"] = entry.case.reported_dv_increase_ratio
    payload["unified_three_impulse_dv_increase_ratio"] = unified_three_impulse_ratio(entry.case)
    payload["gates"] = {
        "terminal_position": entry.gates.position,
        "dv_increase": entry.gates.dv_increase,
        "keep_out": entry.gates.keep_out,
        "feasible": entry.gates.feasible,
        "met": entry.gates.met,
        "known": entry.gates.known,
    }
    return payload


def comparison_payload(
    entries: tuple[ComparisonEntry, ...],
    task: TaskModel = DEFAULT_TASK,
    thresholds: ComparisonThresholds = DEFAULT_THRESHOLDS,
) -> dict[str, Any]:
    """组装通用结构化结果，不含只适用于默认算例的扫描摘要与限制。"""
    _validate_corridor(task)
    cases = [_entry_payload(entry, index) for index, entry in enumerate(entries, start=1)]
    return {
        "task_model": asdict(task),
        "scheme_baselines": {
            "three_impulse_1km_m_s": THREE_IMPULSE_OPEN_LOOP_DV_M_S,
            "four_impulse_m_s": FOUR_IMPULSE_OPEN_LOOP_DV_M_S,
            "three_impulse_2km_m_s": TWO_KM_THREE_IMPULSE_OPEN_LOOP_DV_M_S,
        },
        "protocol_note": (
            "相对增加逐行按各自脉冲方案的开环基准计算。逐段修正用三脉冲"
            "方案，开环 CR3BP 与闭环 UKF 用四脉冲方案。跨脉冲方案百分比不能"
            "直接比较。"
        ),
        "thresholds": asdict(thresholds),
        "ranking_rule": (
            "先按是否满足全部硬阈值分组，满足者在前。组内按终端位置误差升序，"
            "再按总速度增量升序，最后按算例键。缺少终端误差的算例排在已知值之后。"
        ),
        "cases": cases,
    }


def json_payload() -> dict[str, Any]:
    """组装默认算例的完整结构化结果。"""
    entries = build_comparison()
    payload = comparison_payload(entries, DEFAULT_TASK, DEFAULT_THRESHOLDS)
    variants = [
        _entry_payload(build_comparison((case,), DEFAULT_THRESHOLDS)[0])
        for case in DEFAULT_VARIANTS
    ]
    payload["variants"] = variants
    payload["scan_summary"] = [asdict(item) for item in DEFAULT_SCAN_SUMMARY]
    payload["method_notes"] = [asdict(item) for item in DEFAULT_METHOD_NOTES]
    payload["limitations"] = list(LIMITATIONS)
    return payload


def main(argv: list[str] | None = None) -> int:
    """命令行入口。"""
    parser = argparse.ArgumentParser(description="对比三条抵近观测求解方法")
    parser.add_argument("--output", default=None, help="Markdown 输出路径")
    parser.add_argument("--json", default=None, help="JSON 输出路径")
    args = parser.parse_args(argv)

    text = render_markdown()
    if args.output:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text + "\n", encoding="utf-8")
        print(f"写入 {output}")
    else:
        print(text)
    if args.json:
        json_path = Path(args.json)
        json_path.parent.mkdir(parents=True, exist_ok=True)
        json_path.write_text(
            json.dumps(json_payload(), ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
        print(f"写入 {json_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
