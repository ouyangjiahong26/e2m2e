#!/usr/bin/env python
"""光压模型矩阵（#959）。

模型说明
======

一、常数取值
------------

矩阵使用仓库力路径的唯一基准 ``SOLAR_PRESSURE_1AU = 4.559821e-6 N/m^2``，
由参考辐照度 ``1367 W/m^2`` 除以光速派生。模型说明、结果表与 JSON 都写
``P_ref``。仓库另有 ``1361 W/m^2`` 的 TSI 取值，只保留为实验覆盖值，不进入
本矩阵。所有加速度按 ``a = flux * P_ref * (AU / r_sun)^2 * 系数`` 计算，
``r_sun`` 是航天器到太阳的距离，``flux`` 是阴影光照份额。太阳辐照度不随
太阳活动、日心纬度或光谱变化，矩阵未含 TSI 变化。

二、坐标与系数语义
------------------

D 是太阳到航天器的单位向量，即 ``unit(r_sc - r_sun)``，正系数沿 D 给出
背离太阳的斥力。标准 ECOM 的 ``e_D`` 是航天器到太阳的单位向量，
``e_D = -D``，因此同一物理加速度在标准 ECOM 的 D 方向系数上反号。

Y 是轨道法向 ``unit(r x v)``，不是帆板轴，也不是轨道面内的横向。早期
说明曾把 Y 写成位置与 D 的叉积，当前包内 ECOM 实现已改取轨道法向，矩阵与
模型说明以当前源码为准。B 等于 ``D x Y``，不归一化，模长是 D 与 Y 夹角的
正弦。标准 ECOM 的 ``B_std = e_D x Y`` 取单位向量，方向与 B 相反，B 方向
系数换算还要乘 ``|D x Y|``。

幅角 u 定义为 ``u = atan2(r 点乘 B, r 点乘 D)``，是 D 在轨道面内投影到 r 的
有符号夹角，覆盖负 pi 到 pi。标准 ECOM 的 u 是相对升交点的纬度幅角，
ECOM2 用相对太阳投影的差值，相位零点与仓库不同。太阳方向与轨道面法向
重合时 B 为零，实现取 u 等于 0，加速度保持有限。

``dyb[0]`` 是等效面质比，单位 m^2/kg。``dyb[1..8]`` 是相对 ``dyb[0]`` 的
比值，不是 1 AU 处的绝对加速度。矩阵中 ECOM 的 ``dyb[0]`` 取 ``Cr`` 乘
``A/m``，与炮弹光压模型的定义一致。外部标准 ECOM 系数按 D 反向、B 反号与相对比值
换算，公式见 ``e2m2e/algorithm/forces/ecom_srp.py`` 的模块文档。

三、模型形式
------------

炮弹光压模型。参数为面质比 ``A/m`` 与反射系数 ``Cr``：

    a = flux * P_ref * (AU / r_sun)^2 * Cr * (A / m) * D

ECOM 光压。参数为 9 个 DYB 系数：

    a = a0 * [
        (1 + dyb1 cos u + dyb2 sin u + dyb3 cos 2u + dyb4 sin 2u) D
        + (dyb5 cos u + dyb6 sin u) Y
        + (dyb7 + dyb8 cos u) B
    ]
    a0 = flux * P_ref * (AU / r_sun)^2 * dyb0

``u`` 冻结为 0 时，``d_comp = 1 + dyb1 + dyb3``，``y_comp = dyb5``，
``b_comp = dyb7 + dyb8``，``dyb2``、``dyb4``、``dyb6`` 完全无效，其余周期项
退化为常值偏置。包内实现的 9 参数布局没有常量 Y 项，因此矩阵的冻结算例把 D 与 B
的常值偏置折叠进等效 ``dyb0`` 与 ``dyb7``，并把 ``dyb5``、``dyb6`` 取零。
折叠后的系数在包内 ECOM 实现中逐点复现冻结 u 等于 0 的加速度，用于把
冻结算例与时变 u 周期项算例放在同一条包内实现的传播路径上比较。时变算例使用
``dyb1`` 到 ``dyb4`` 与 ``dyb8`` 非零、``dyb5`` 与 ``dyb6`` 为零的系数，
两组系数只差周期调制，便于归因。

变质量光压。``VariableMassSolarRadiationPressure`` 在每个增广状态里读取
质量，``a = flux * P_ref * (AU / r_sun)^2 * Cr * area / m * D``。当前 6D
``ForceModel.propagate`` 没有质量状态，固定质量路径会拒绝该力。只有
``VariableMassFiniteBurn`` 触发的 7D ``propagate_compiled_lowthrust`` 路径
能携带质量。``force_config`` 未注册该类型，也没有数值传播测试，因此本矩阵
只写模型说明，不做十周期数值积分。变质量结论只适用于 7D 低推力路径，不能
外推到 6D 主路径。

四、阴影模型
------------

阴影使用圆锥本影、半影与环形食模型。多遮挡体合成规则为：一体或三体以上
取 min，两体不重叠用 ``f1 + f2 - 1``，两体重叠取 min。min 是光照份额的
上界，会高估光照份额、低估遮挡深度。内置天体使用默认半径，本矩阵不覆盖半径。
阴影未含光行时、地球扁率与临边昏暗，太阳半径固定为 696000 km。地球与
月球同时遮挡需要轨迹确实进入两者阴影，矩阵用密集采样统计事件，不对
未发生的重叠做外推。6D 编译传播的步长上限由 ``initial_step`` 设为
1800 s，没有阴影边界事件检测，跨边界轨迹按固定步长估计。

五、未建模项
------------

- 航天器姿态与面元。没有四元数、帆板转角、面元法向、吸收率、镜面反射率
  与漫反射率。Y 不是帆板轴，平板、N 板与 box-wing 不进入本矩阵。
- 热再辐射与 Yarkovsky 类效应。
- 地球反照、地球红外与月球自身辐射。
- TSI 变化、光谱差异与太阳有限圆盘的临边昏暗。
- 光行时、地球扁率与相对论修正。

六、参考轨迹与结果判读
----------------------

参考轨迹取 CR3BP 拟 DRO 种子在地心 J2000 全模型下的开环轨迹，不要求
一周期闭合（#954 决定 A）。种子为 33 点、0.0255 法向振幅、截面相位
1.5 pi 的拟 DRO 成员。力模型为 DE440s 的地球、月球、太阳质点引力，
EGM96 地球 10 阶，GRGM900C 月球 360 阶，月球与地球固体潮，金星与木星
第三体，SRP 按算例开启。一周期用上述全阶模型。十周期用月球 10 阶，
结果表与 JSON 都记录实际阶次，不静默降阶。月球 10 阶在 DRO 距离上与
20、60 阶的差异远低于光压项，#951 记录的 10、20、60 阶差异小于
2.6e-25 m/s^2。

每个算例输出相对光压关基准的一周期与 N 周期绝对轨迹差，位置单位 km，
速度单位 m/s，N 由 ``--periods`` 给出。``t0`` 处给出算例相对光压关基准算例的
加速度差，单位 m/s^2。任务相对距离取目标与追踪器在给定初始间隔下
的 N 周期 J2000 相对距离。目标面质比由 ``--target-area-to-mass`` 给出，
追踪器面质比按该算例实际目标面质比乘 ``--tracker-area-to-mass`` 与
``--target-area-to-mass`` 的比值构造，二者使用同一模型形式与阴影设置。
初始间隔由 ``--mission-separation-km`` 给出，沿目标相对月球的径向，相对
速度为零。阴影开关作为控制变量，阴影算例额外给出相对全光照算例的轨迹差与
任务相对距离差。

阴影事件统计不使用各算例的受扰轨迹，而用独立的 SRP 关参考轨迹在
``--shadow-step`` 采样下单独传播。入影与出影时刻按光照份额阈值跨越的线性
插值给出，时长是入影到出影的差，等效时长是 ``(1 - flux)`` 对时间的积分，
两者都不按采样点数乘步长计算。所有算例的目标传播与追踪器传播都只请求
终端时刻，共用同一个初始步长与 rtol。

6D 编译传播只有 rtol 单容差，``ForceModel.atol`` 不参与误差控制。脚本不
提供 ``--atol`` 选项，模型说明与 JSON 都写明这一点。

一周期按高保真频闪周期计，即种子周期乘当前频闪周期的地月距长度尺度，本历元为
1160099.072 s，约 13.427 d。#948 与 #976 预算表的一周期按 CR3BP 周期
14.752 d 计，两者的绝对轨迹差不能逐项对照，本矩阵只比较同一基准下的
相对差异。

单历元结果，默认 2026-01-01T00:00:00 UTC，不外推到其他季节。

用法
----

    .venv/bin/python scripts/research/srp_model_matrix.py --output /tmp/srp.md \\
        --json /tmp/srp.json

``--quick`` 用 2 阶地球与月球、一个周期、少量算例做冒烟。全矩阵默认并行
运行，``--jobs`` 控制进程数。
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

# 矩阵按算例并行，进程内部的 BLAS 与 Rayon 线程固定为单线程，避免超订。
# 显式设置的环境变量优先，便于调试单个算例时放开并行。
for _variable in (
    "RAYON_NUM_THREADS",
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ.setdefault(_variable, "1")

import numpy as np  # noqa: E402
import numpy.typing as npt  # noqa: E402

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System  # noqa: E402
from e2m2e.algorithm.design.design_orbit import load_design_kernels  # noqa: E402
from e2m2e.algorithm.dynamics import CR3BPDynamics  # noqa: E402
from e2m2e.algorithm.family.orbits.walk import earth_moon_system  # noqa: E402
from e2m2e.algorithm.forces import (  # noqa: E402
    ConicalShadowModel,
    EcomSolarRadiationPressure,
    ForceModel,
    SolarRadiationPressure,
)
from e2m2e.data.constants import AU_KM, SOLAR_PRESSURE_1AU  # noqa: E402
from e2m2e.data.kernels.manager import SPICEManager  # noqa: E402
from scripts.research.high_fidelity_reference import (  # noqa: E402
    _period_scaling,
    _synodic_frame,
    build_quasi_dro_seed,
    build_reference_model,
)

__all__ = [
    "CaseSpec",
    "DEFAULT_EPOCH",
    "PERIODIC_DYB",
    "build_cases",
    "cannonball_acceleration_si",
    "fold_frozen_dyb",
    "main",
]
FloatArray = npt.NDArray[np.floating]

#: 默认历元，单位 UTC。
DEFAULT_EPOCH = "2026-01-01T00:00:00"

#: 炮弹光压的参考质量，只用于把面质比换算成面积。
DEFAULT_REFERENCE_MASS_KG = 500.0

#: 阴影事件采样的默认时间步长，单位 s。
DEFAULT_SHADOW_STEP_S = 600.0

#: 默认传播周期数。
DEFAULT_PERIODS = 10

#: 一周期全模型阶次。
DEFAULT_EARTH_DEGREE_1P = 10
DEFAULT_MOON_DEGREE_1P = 360

#: 十周期降阶模型。月球 10 阶在 DRO 距离上与更高阶的差异远低于光压项，
#: 但结果表与 JSON 都记录实际阶次。
DEFAULT_EARTH_DEGREE_10P = 10
DEFAULT_MOON_DEGREE_10P = 10

#: 任务相对距离的初始间隔，单位 km。
DEFAULT_MISSION_SEPARATION_KM = 1.0

#: 目标面质比与追踪器面质比，单位 m^2/kg。
DEFAULT_TARGET_AREA_TO_MASS = 0.01
DEFAULT_TRACKER_AREA_TO_MASS = 0.02

#: 时变 u 周期项算例的 DYB 系数。dyb0 等于 Cr 乘目标面质比，dyb5 与 dyb6
#: 取零，使冻结算例可以精确折叠到包内实现的 9 参数布局。
PERIODIC_DYB: tuple[float, ...] = (0.015, 0.2, 0.15, 0.1, 0.08, 0.0, 0.0, 0.05, 0.04)

#: 阴影事件统计使用的遮挡体组合。
_SHADOW_CONFIGS: tuple[tuple[str, ...], ...] = (("EARTH",), ("MOON",), ("EARTH", "MOON"))

_FLUX_EPS = 1e-12


@dataclass(frozen=True)
class CaseSpec:
    """光压模型矩阵的一个算例。

    Attributes:
        key: 结果表与 JSON 使用的稳定标识。
        label: 中文标签。
        family: 分组，取 baseline、shadow、ecom、area_to_mass、cr。
        kind: 模型类型，取 off、cannonball、ecom。
        area_to_mass: 炮弹面质比，单位 m^2/kg。ECOM 算例只作说明字段。
        cr: 炮弹反射系数。ECOM 算例只作说明字段。
        shadow_bodies: 遮挡体列表。空元组表示全光照。
        dyb: ECOM 的 9 个 DYB 系数。炮弹光压模型的算例为 None。
    """

    key: str
    label: str
    family: str
    kind: str
    area_to_mass: float
    cr: float
    shadow_bodies: tuple[str, ...]
    dyb: tuple[float, ...] | None = None


def fold_frozen_dyb(dyb: npt.ArrayLike) -> tuple[float, ...]:
    """把 u 冻结为 0 的 ECOM 系数折叠成包内实现的 9 参数布局。

    冻结 u 等于 0 时，D 分量是 ``1 + dyb1 + dyb3`` 倍，B 分量是
    ``dyb7 + dyb8`` 倍，Y 分量是常量 ``dyb5``。包内实现的布局没有常量 Y 项，
    因此只接受 ``dyb5`` 与 ``dyb6`` 为零的输入。返回的系数在新的 ``dyb0``
    下给出同一加速度。

    Args:
        dyb: 长度 9 的原始 DYB 系数。

    Returns:
        折叠后的长度 9 系数。

    Raises:
        ValueError: 长度不是 9，Y 周期系数非零，或 D 折叠因子非正。
    """
    coefficients = np.asarray(dyb, dtype=np.float64)
    if coefficients.shape != (9,):
        raise ValueError(f"dyb 必须是长度 9 的序列，实际形状为 {coefficients.shape}")
    if coefficients[5] != 0.0 or coefficients[6] != 0.0:
        raise ValueError("包内实现的 ECOM 布局没有常量 Y 项，冻结折叠要求 dyb5 与 dyb6 为零")
    d_factor = 1.0 + float(coefficients[1]) + float(coefficients[3])
    if d_factor <= 0.0:
        raise ValueError(f"D 方向折叠因子须为正，当前 {d_factor}")
    b_constant = float(coefficients[7]) + float(coefficients[8])
    folded = np.zeros(9, dtype=np.float64)
    folded[0] = float(coefficients[0]) * d_factor
    folded[7] = b_constant / d_factor
    return tuple(float(value) for value in folded)


def cannonball_acceleration_si(
    direction: npt.ArrayLike,
    r_sun_km: float,
    area_to_mass: float,
    cr: float,
    *,
    flux: float = 1.0,
    reference_irradiance_w_m2: float | None = None,
) -> FloatArray:
    """按炮弹公式计算光压加速度，单位 m/s^2。

    这是矩阵与测试使用的 Python 参考式，不参与包内实现的传播。包内实现的加速度由
    Rust 路径计算。

    Args:
        direction: 太阳到航天器的单位向量。
        r_sun_km: 航天器到太阳的距离，单位 km。
        area_to_mass: 面质比，单位 m^2/kg。
        cr: 反射系数。
        flux: 阴影光照份额，全光照为 1。
        reference_irradiance_w_m2: 可选参考辐照度。``None`` 使用项目常量。

    Returns:
        惯性系加速度，形状 ``(3,)``，单位 m/s^2。

    Raises:
        ValueError: 方向不是单位向量，或日心距非正。
    """
    unit = np.asarray(direction, dtype=np.float64)
    if unit.shape != (3,):
        raise ValueError(f"direction 形状须为 (3,), 得到 {unit.shape}")
    if not math.isfinite(r_sun_km) or r_sun_km <= 0.0:
        raise ValueError(f"r_sun_km 须为正有限值，当前 {r_sun_km}")
    length = float(np.linalg.norm(unit))
    if abs(length - 1.0) > 1e-9:
        raise ValueError(f"direction 须为单位向量，当前模长 {length}")
    pressure = SOLAR_PRESSURE_1AU
    if reference_irradiance_w_m2 is not None:
        pressure = float(reference_irradiance_w_m2) / (299792.458 * 1000.0)
    scaled = flux * pressure * (AU_KM / float(r_sun_km)) ** 2
    return scaled * float(cr) * float(area_to_mass) * unit


def build_cases(
    target_area_to_mass: float = DEFAULT_TARGET_AREA_TO_MASS,
) -> tuple[CaseSpec, ...]:
    """返回模型形式矩阵、面质比扫描与反射系数扫描的算例。

    Args:
        target_area_to_mass: 模型形式各算例与 Cr 扫描各算例的目标面质比，单位
            m2/kg。A/m 扫描的各算例保留固定的 0.005、0.01 与 0.02 m2/kg。

    Returns:
        算例元组，顺序即结果表顺序。

    Raises:
        ValueError: 目标面质比非正或非有限。
    """
    target = float(target_area_to_mass)
    if not math.isfinite(target) or target <= 0.0:
        raise ValueError(f"target_area_to_mass 须为正有限值，当前 {target}")
    periodic = (
        1.5 * target,
        0.2,
        0.15,
        0.1,
        0.08,
        0.0,
        0.0,
        0.05,
        0.04,
    )
    frozen = fold_frozen_dyb(periodic)
    cases = [
        CaseSpec("off", "光压关", "baseline", "off", 0.0, 0.0, ()),
        CaseSpec(
            "cannonball_full_sun",
            "炮弹光压模型，全光照",
            "shadow",
            "cannonball",
            target,
            1.5,
            (),
        ),
        CaseSpec(
            "cannonball_earth",
            "炮弹光压模型，地球圆锥阴影",
            "shadow",
            "cannonball",
            target,
            1.5,
            ("EARTH",),
        ),
        CaseSpec(
            "cannonball_moon",
            "炮弹光压模型，月球圆锥阴影",
            "shadow",
            "cannonball",
            target,
            1.5,
            ("MOON",),
        ),
        CaseSpec(
            "cannonball_earth_moon",
            "炮弹光压模型，地球与月球圆锥阴影",
            "shadow",
            "cannonball",
            target,
            1.5,
            ("EARTH", "MOON"),
        ),
        CaseSpec(
            "ecom_u0_frozen",
            "ECOM，u 冻结为 0",
            "ecom",
            "ecom",
            target,
            1.5,
            ("EARTH", "MOON"),
            frozen,
        ),
        CaseSpec(
            "ecom_periodic",
            "ECOM，时变 u 周期项",
            "ecom",
            "ecom",
            target,
            1.5,
            ("EARTH", "MOON"),
            periodic,
        ),
        CaseSpec(
            "area_to_mass_0005",
            "面质比 0.005 m2/kg",
            "area_to_mass",
            "cannonball",
            0.005,
            1.5,
            ("EARTH", "MOON"),
        ),
        CaseSpec(
            "area_to_mass_0020",
            "面质比 0.020 m2/kg",
            "area_to_mass",
            "cannonball",
            0.02,
            1.5,
            ("EARTH", "MOON"),
        ),
        CaseSpec(
            "cr_1p0",
            "Cr 1.0",
            "cr",
            "cannonball",
            target,
            1.0,
            ("EARTH", "MOON"),
        ),
        CaseSpec(
            "cr_1p3",
            "Cr 1.3",
            "cr",
            "cannonball",
            target,
            1.3,
            ("EARTH", "MOON"),
        ),
        CaseSpec(
            "cr_2p0",
            "Cr 2.0",
            "cr",
            "cannonball",
            target,
            2.0,
            ("EARTH", "MOON"),
        ),
    ]
    return tuple(cases)


def build_case_force(case: CaseSpec, *, area_to_mass: float | None = None) -> Any:
    """按算例构造光压对象。

    Args:
        case: 算例。
        area_to_mass: 目标或追踪器的物理面质比，单位 m2/kg。``None`` 使用
            算例自身的目标面质比。ECOM 算例只缩放与等效面质比对应的整体幅值
            ``dyb[0]``，``dyb[1..8]`` 的相对系数保持不变。

    Returns:
        ``SolarRadiationPressure``、``EcomSolarRadiationPressure`` 或 ``None``。

    Raises:
        ValueError: 面质比非正或非有限，算例类型未知，或 ECOM 缺少 dyb。
    """
    if case.kind == "off":
        return None
    physical = float(case.area_to_mass if area_to_mass is None else area_to_mass)
    if not math.isfinite(physical) or physical <= 0.0:
        raise ValueError(f"area_to_mass 须为正有限值，当前 {physical}")
    shadow = ConicalShadowModel(list(case.shadow_bodies)) if case.shadow_bodies else None
    if case.kind == "cannonball":
        return SolarRadiationPressure(
            area=physical * DEFAULT_REFERENCE_MASS_KG,
            mass=DEFAULT_REFERENCE_MASS_KG,
            cr=float(case.cr),
            shadow=shadow,
        )
    if case.kind == "ecom":
        if case.dyb is None:
            raise ValueError(f"ECOM 算例 {case.key!r} 缺少 dyb")
        if case.area_to_mass <= 0.0:
            raise ValueError(f"ECOM 算例 {case.key!r} 的目标面质比须为正")
        scale = physical / float(case.area_to_mass)
        coefficients = list(case.dyb)
        coefficients[0] = float(coefficients[0]) * scale
        return EcomSolarRadiationPressure(coefficients, shadow=shadow)
    raise ValueError(f"未知算例类型 {case.kind!r}")


def _build_model(
    spice: SPICEManager,
    earth_degree: int,
    moon_degree: int,
    case: CaseSpec,
    *,
    area_to_mass: float | None = None,
    rtol: float,
    max_step: float,
) -> tuple[ForceModel, Any]:
    """构造含指定光压算例的力模型。

    ``build_reference_model`` 的 ``atol`` 只写入 ``ForceModel.atol``，6D
    编译路径不使用。这里不传，避免把无效容差写进复现记录。

    Returns:
        ``(model, force)``，光压关时 force 为 ``None``。
    """
    model = build_reference_model(
        spice,
        earth_degree=earth_degree,
        moon_degree=moon_degree,
        srp_area=None,
        rtol=rtol,
        max_step=max_step,
    )
    force = build_case_force(case, area_to_mass=area_to_mass)
    if force is not None:
        model.add_force(force, name="MissionSrp")
    return model, force


def _seed_j2000(frame: Any, seed_synodic: npt.ArrayLike, et0: float) -> FloatArray:
    """把会合系种子状态映射到地心 J2000。"""
    return np.asarray(frame.to_j2000(np.asarray(seed_synodic, dtype=float), et0), dtype=float)


def _period_seconds(frame: Any, dynamics: CR3BPDynamics, period_tu: float) -> float:
    """按瞬时地月距换算频闪周期，单位 s。"""
    length_scale = _period_scaling(frame, dynamics)
    return float(period_tu) * float(length_scale) * float(frame.time_unit)


def _terminal_t_eval(et0: float, periods: int, period_s: float) -> FloatArray:
    """返回所有算例共用的终端评估时刻。

    Args:
        et0: 初始 SPICE et 秒。
        periods: 周期数，须为正整数。
        period_s: 一个周期的时长，单位 s。

    Returns:
        形状 ``(1,)`` 的终端时刻数组。

    Raises:
        ValueError: 周期数非正，或周期时长非正。
    """
    if int(periods) < 1:
        raise ValueError(f"periods 须为正整数，当前 {periods}")
    if not math.isfinite(period_s) or period_s <= 0.0:
        raise ValueError(f"period_s 须为正有限值，当前 {period_s}")
    return np.array([float(et0) + int(periods) * float(period_s)], dtype=float)


def _tracker_area_to_mass(case: CaseSpec, ratio: float) -> float:
    """按算例实际目标面质比与追踪器倍率返回追踪器面质比。

    Args:
        case: 算例。
        ratio: 追踪器面质比与目标面质比的比值，须为正有限值。

    Returns:
        追踪器面质比，单位 m2/kg。光压关算例返回 0。

    Raises:
        ValueError: 倍率非正或非有限。
    """
    if not math.isfinite(ratio) or ratio <= 0.0:
        raise ValueError(f"tracker_area_to_mass_ratio 须为正有限值，当前 {ratio}")
    return float(case.area_to_mass) * float(ratio)


def _tracker_state(
    spice: SPICEManager,
    target_j2000: npt.ArrayLike,
    et0: float,
    separation_km: float,
) -> FloatArray:
    """沿目标相对月球的径向放置追踪器，相对速度为零。"""
    target = np.asarray(target_j2000, dtype=float)
    moon = np.asarray(spice.get_body_state("MOON", et0, "J2000", "EARTH"), dtype=float)[:3]
    radial = target[:3] - moon
    length = float(np.linalg.norm(radial))
    if length == 0.0:
        raise ValueError("目标与月球位置重合，无法定义初始间隔方向")
    tracker = target.copy()
    tracker[:3] = tracker[:3] + float(separation_km) * radial / length
    return tracker


def _flux_at_initial(
    model: ForceModel,
    case: CaseSpec,
    et0: float,
    state: npt.ArrayLike,
) -> float:
    """返回初始状态的阴影光照份额。"""
    if not case.shadow_bodies:
        return 1.0
    shadow = ConicalShadowModel(list(case.shadow_bodies))
    return float(shadow.flux_factor(et0, np.asarray(state, dtype=float), model.system))


def _shadow_curve(
    model: ForceModel,
    bodies: tuple[str, ...],
    et: npt.ArrayLike,
    states: npt.ArrayLike,
) -> FloatArray:
    """沿轨迹采样一个遮挡体组合的光照份额。"""
    shadow = ConicalShadowModel(list(bodies))
    times = np.asarray(et, dtype=float)
    state_array = np.asarray(states, dtype=float)
    values = np.empty(times.shape, dtype=float)
    for index, (epoch, state) in enumerate(zip(times, state_array, strict=True)):
        values[index] = shadow.flux_factor(float(epoch), state, model.system)
    return values


@dataclass(frozen=True)
class ShadowInterval:
    """一次入影到出影的窗口。

    Attributes:
        ingress_s: 入影时刻，SPICE et 秒。
        egress_s: 出影时刻，SPICE et 秒。
        duration_s: 出影减入影，单位 s。
        equivalent_s: ``1 - flux`` 在窗口上的积分，单位 s。
        min_flux: 窗口内的最小光照份额。
        truncated_start: 窗口在采样区间起点被截断。
        truncated_end: 窗口在采样区间终点被截断。
    """

    ingress_s: float
    egress_s: float
    duration_s: float
    equivalent_s: float
    min_flux: float
    truncated_start: bool
    truncated_end: bool


def _crossing_time(t0: float, f0: float, t1: float, f1: float, level: float) -> float:
    """在相邻采样之间按光照份额阈值线性插值入影或出影时刻。"""
    alpha = 0.5 if f1 == f0 else (float(level) - float(f0)) / (float(f1) - float(f0))
    alpha = min(1.0, max(0.0, alpha))
    return float(t0) + alpha * (float(t1) - float(t0))


def _shadow_intervals(
    times: npt.ArrayLike,
    flux: npt.ArrayLike,
    *,
    umbra: bool = False,
) -> list[ShadowInterval]:
    """按阈值跨越给出阴影或本影窗口，不按采样点数乘步长。

    Args:
        times: 采样时刻，SPICE et 秒，形状 ``(n,)``。
        flux: 光照份额，形状 ``(n,)``。
        umbra: 为真时统计 ``flux <= _FLUX_EPS`` 的本影窗口，否则统计
            ``flux < 1 - _FLUX_EPS`` 的阴影窗口。

    Returns:
        窗口列表，入影与出影时刻由相邻采样之间的线性插值给出。

    Raises:
        ValueError: 输入不是同形状一维数组。
    """
    t = np.asarray(times, dtype=float)
    f = np.asarray(flux, dtype=float)
    if t.shape != f.shape or t.ndim != 1:
        raise ValueError("times 与 flux 须为同形状一维数组")
    if t.size < 2:
        return []
    level = _FLUX_EPS if umbra else 1.0 - _FLUX_EPS
    mask = (f <= level) if umbra else (f < level)
    intervals: list[ShadowInterval] = []
    index = 0
    while index < t.size:
        if not mask[index]:
            index += 1
            continue
        end = index
        while end + 1 < t.size and mask[end + 1]:
            end += 1
        truncated_start = index == 0
        if truncated_start:
            ingress = float(t[0])
        else:
            ingress = _crossing_time(t[index - 1], f[index - 1], t[index], f[index], level)
        truncated_end = end == t.size - 1
        if truncated_end:
            egress = float(t[-1])
        else:
            egress = _crossing_time(t[end], f[end], t[end + 1], f[end + 1], level)
        local_t = np.concatenate(([ingress], t[index : end + 1], [egress]))
        start_flux = float(f[index]) if truncated_start else level
        end_flux = float(f[end]) if truncated_end else level
        local_f = np.concatenate(([start_flux], f[index : end + 1], [end_flux]))
        equivalent = float(np.trapezoid(1.0 - local_f, local_t))
        intervals.append(
            ShadowInterval(
                ingress_s=float(ingress),
                egress_s=float(egress),
                duration_s=float(egress - ingress),
                equivalent_s=max(0.0, equivalent),
                min_flux=float(f[index : end + 1].min()),
                truncated_start=truncated_start,
                truncated_end=truncated_end,
            )
        )
        index = end + 1
    return intervals


def _shadow_summary(times: npt.ArrayLike, flux: npt.ArrayLike) -> dict[str, Any]:
    """汇总一个窗口的阴影与本影事件。"""
    t = np.asarray(times, dtype=float)
    f = np.asarray(flux, dtype=float)
    shadow = _shadow_intervals(t, f)
    umbra = _shadow_intervals(t, f, umbra=True)
    return {
        "samples": int(t.size),
        "intervals": len(shadow),
        "duration_s": float(sum(item.duration_s for item in shadow)),
        "equivalent_s": float(sum(item.equivalent_s for item in shadow)),
        "min_flux": float(min((item.min_flux for item in shadow), default=1.0)),
        "windows": [asdict(item) for item in shadow],
        "umbra_intervals": len(umbra),
        "umbra_duration_s": float(sum(item.duration_s for item in umbra)),
        "umbra_equivalent_s": float(sum(item.equivalent_s for item in umbra)),
        "umbra_windows": [asdict(item) for item in umbra],
    }


def _interp_flux(times: np.ndarray, flux: np.ndarray, epoch: float) -> float:
    """对采样的光照份额做线性插值，越界时取最近端点值。"""
    return float(np.interp(float(epoch), times, flux))


def _overlap_intervals(
    left: list[ShadowInterval],
    right: list[ShadowInterval],
    times: npt.ArrayLike,
    combined_flux: npt.ArrayLike,
) -> list[ShadowInterval]:
    """返回两组阴影窗口的交集，并取交集内组合后的最小光照份额。"""
    t = np.asarray(times, dtype=float)
    f = np.asarray(combined_flux, dtype=float)
    overlaps: list[ShadowInterval] = []
    i = 0
    j = 0
    while i < len(left) and j < len(right):
        ingress = max(left[i].ingress_s, right[j].ingress_s)
        egress = min(left[i].egress_s, right[j].egress_s)
        if egress > ingress:
            mask = (t >= ingress) & (t <= egress)
            interior = f[mask] if np.any(mask) else np.empty(0)
            start_flux = _interp_flux(t, f, ingress)
            end_flux = _interp_flux(t, f, egress)
            local_t = np.concatenate(([ingress], t[mask], [egress]))
            local_f = np.concatenate(([start_flux], interior, [end_flux]))
            equivalent = float(np.trapezoid(1.0 - local_f, local_t))
            candidates = [start_flux, end_flux]
            if interior.size:
                candidates.append(float(interior.min()))
            min_flux = min(candidates)
            overlaps.append(
                ShadowInterval(
                    ingress_s=float(ingress),
                    egress_s=float(egress),
                    duration_s=float(egress - ingress),
                    equivalent_s=max(0.0, equivalent),
                    min_flux=min_flux,
                    truncated_start=left[i].truncated_start or right[j].truncated_start,
                    truncated_end=left[i].truncated_end or right[j].truncated_end,
                )
            )
        if left[i].egress_s <= right[j].egress_s:
            i += 1
        else:
            j += 1
    return overlaps


def _summarize_overlaps(intervals: list[ShadowInterval]) -> dict[str, Any]:
    """汇总同时遮挡窗口。"""
    return {
        "intervals": len(intervals),
        "duration_s": float(sum(item.duration_s for item in intervals)),
        "equivalent_s": float(sum(item.equivalent_s for item in intervals)),
        "min_flux": float(min((item.min_flux for item in intervals), default=1.0)),
        "windows": [asdict(item) for item in intervals],
    }


def _shadow_stats(
    model: ForceModel,
    et: npt.ArrayLike,
    states: npt.ArrayLike,
    et0: float,
    period_s: float,
    periods: int,
) -> dict[str, Any]:
    """计算一周期与全窗口的阴影事件统计。

    统计对象是独立的 SRP 关参考轨迹。入影与出影时刻由光照份额阈值跨越的
    线性插值给出，时长不按采样点数乘步长计算。
    """
    times = np.asarray(et, dtype=float)
    state_array = np.asarray(states, dtype=float)
    step_s = 0.0 if times.size < 2 else float(np.median(np.diff(times)))
    one_period_mask = times <= float(et0) + float(period_s) + 1e-9
    one_period_times = times[one_period_mask]
    curves = {
        "earth": _shadow_curve(model, ("EARTH",), times, state_array),
        "moon": _shadow_curve(model, ("MOON",), times, state_array),
        "earth_moon": _shadow_curve(model, ("EARTH", "MOON"), times, state_array),
    }
    result: dict[str, Any] = {
        "step_s": step_s,
        "one_period_s": float(period_s),
        "full_window_s": float(int(periods) * float(period_s)),
    }
    for name, curve in curves.items():
        result[name] = {
            "one_period": _shadow_summary(one_period_times, curve[one_period_mask]),
            "full_window": _shadow_summary(times, curve),
        }
    one_earth = _shadow_intervals(one_period_times, curves["earth"][one_period_mask])
    one_moon = _shadow_intervals(one_period_times, curves["moon"][one_period_mask])
    full_earth = _shadow_intervals(times, curves["earth"])
    full_moon = _shadow_intervals(times, curves["moon"])
    result["simultaneous"] = {
        "one_period": _summarize_overlaps(
            _overlap_intervals(
                one_earth,
                one_moon,
                one_period_times,
                curves["earth_moon"][one_period_mask],
            )
        ),
        "full_window": _summarize_overlaps(
            _overlap_intervals(full_earth, full_moon, times, curves["earth_moon"])
        ),
    }
    return result


def _propagate(
    model: ForceModel,
    state: npt.ArrayLike,
    et0: float,
    end: float,
    *,
    t_eval: npt.ArrayLike,
    initial_step: float,
    max_steps: int,
) -> dict[str, Any]:
    """传播到区间终点，统一返回最后状态。

    6D 编译路径没有 ``max_step`` 参数，步长上限由 ``initial_step`` 决定。
    这里显式传入，避免自适应步长在长弧上失控。
    """
    result = model.propagate(
        np.asarray(state, dtype=float),
        (float(et0), float(end)),
        t_eval=np.asarray(t_eval, dtype=float),
        initial_step=float(initial_step),
        max_steps=int(max_steps),
    )
    return result


def _case_result(
    *,
    case: CaseSpec,
    payload: dict[str, Any],
    et0: float,
    period_s: float,
    terminal_t_s: float,
    degrees_1p: tuple[int, int],
    degrees_10p: tuple[int, int],
    state_1p: FloatArray,
    state_terminal: FloatArray,
    acceleration_t0: FloatArray,
    flux_t0: float,
    tracker_area_to_mass: float | None,
    mission_relative_km: float | None,
    mission_tracker_state: FloatArray | None,
    elapsed: dict[str, float],
) -> dict[str, Any]:
    """组装单个算例的结果字段。"""
    return {
        "mode": "case",
        "key": case.key,
        "label": case.label,
        "family": case.family,
        "kind": case.kind,
        "area_to_mass": float(case.area_to_mass),
        "target_area_to_mass": float(case.area_to_mass),
        "tracker_area_to_mass": tracker_area_to_mass,
        "tracker_area_to_mass_ratio": float(payload["tracker_area_to_mass_ratio"]),
        "cr": float(case.cr),
        "shadow_bodies": list(case.shadow_bodies),
        "dyb": list(case.dyb) if case.dyb is not None else None,
        "epoch": str(payload["epoch"]),
        "et0": et0,
        "period_s": period_s,
        "periods": int(payload["periods"]),
        "terminal_t_s": terminal_t_s,
        "degrees_1p": [int(degrees_1p[0]), int(degrees_1p[1])],
        "degrees_10p": [int(degrees_10p[0]), int(degrees_10p[1])],
        "t_eval_mode": "terminal_only",
        "rtol": float(payload["rtol"]),
        "atol_applied": False,
        "state_1p": state_1p.tolist(),
        "state_terminal": state_terminal.tolist(),
        "acceleration_t0_m_s2": acceleration_t0.tolist(),
        "acceleration_t0_norm_m_s2": float(np.linalg.norm(acceleration_t0)),
        "flux_t0": float(flux_t0),
        "mission_relative_km": mission_relative_km,
        "mission_tracker_state_terminal": mission_tracker_state.tolist()
        if mission_tracker_state is not None
        else None,
        "mission_separation_km": float(payload["mission_separation_km"]),
        "elapsed_s": elapsed,
    }


def _run_case(payload: dict[str, Any]) -> dict[str, Any]:
    """子进程入口：构造模型，传播目标与追踪器，汇总一个算例。"""
    for variable in (
        "RAYON_NUM_THREADS",
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
    ):
        os.environ.setdefault(variable, "1")
    started = time.perf_counter()
    case = CaseSpec(**payload["case"])
    spice = SPICEManager()
    load_design_kernels(spice)
    et0 = float(spice.utc_to_et(str(payload["epoch"])))
    dynamics = CR3BPDynamics(earth_moon_system())
    synodic = SynodicJ2000System(dynamics.system, spice)
    frame = _synodic_frame(synodic, et0)
    period_s = _period_seconds(frame, dynamics, float(payload["period_tu"]))
    periods = int(payload["periods"])
    seed_j2000 = _seed_j2000(frame, payload["seed_synodic"], et0)
    end_1p = et0 + period_s
    terminal_t_eval = _terminal_t_eval(et0, periods, period_s)
    end_terminal = float(terminal_t_eval[0])
    rtol = float(payload["rtol"])
    max_step = float(payload["max_step"])
    max_steps = int(payload["max_steps"])
    earth_1p, moon_1p = payload["degrees_1p"]
    earth_10p, moon_10p = payload["degrees_10p"]

    model_1p, force_1p = _build_model(
        spice,
        int(earth_1p),
        int(moon_1p),
        case,
        rtol=rtol,
        max_step=max_step,
    )
    started_1p = time.perf_counter()
    result_1p = _propagate(
        model_1p,
        seed_j2000,
        et0,
        end_1p,
        t_eval=[end_1p],
        initial_step=max_step,
        max_steps=max_steps,
    )
    elapsed_1p = time.perf_counter() - started_1p
    state_1p = np.asarray(result_1p["states"], dtype=float)[-1]

    if force_1p is None:
        acceleration_t0 = np.zeros(3)
    else:
        acceleration_t0 = (
            np.asarray(force_1p.compute_acceleration(et0, seed_j2000), dtype=float) * 1000.0
        )
    flux_t0 = _flux_at_initial(model_1p, case, et0, seed_j2000)

    model_terminal, _ = _build_model(
        spice,
        int(earth_10p),
        int(moon_10p),
        case,
        rtol=rtol,
        max_step=max_step,
    )
    started_terminal = time.perf_counter()
    result_terminal = _propagate(
        model_terminal,
        seed_j2000,
        et0,
        end_terminal,
        t_eval=terminal_t_eval,
        initial_step=max_step,
        max_steps=max_steps,
    )
    elapsed_terminal = time.perf_counter() - started_terminal
    state_terminal = np.asarray(result_terminal["states"], dtype=float)[-1]

    mission_relative_km: float | None = None
    mission_tracker_state: FloatArray | None = None
    tracker_area_to_mass: float | None = None
    elapsed_mission = 0.0
    if payload["mission"]:
        ratio = float(payload["tracker_area_to_mass_ratio"])
        tracker_area_to_mass = _tracker_area_to_mass(case, ratio)
        tracker_j2000 = _tracker_state(
            spice,
            seed_j2000,
            et0,
            float(payload["mission_separation_km"]),
        )
        if case.kind != "off":
            model_terminal.remove_force("MissionSrp")
            tracker_force = build_case_force(case, area_to_mass=tracker_area_to_mass)
            if tracker_force is not None:
                model_terminal.add_force(tracker_force, name="MissionSrp")
        started_mission = time.perf_counter()
        tracker_result = _propagate(
            model_terminal,
            tracker_j2000,
            et0,
            end_terminal,
            t_eval=terminal_t_eval,
            initial_step=max_step,
            max_steps=max_steps,
        )
        elapsed_mission = time.perf_counter() - started_mission
        mission_tracker_state = np.asarray(tracker_result["states"], dtype=float)[-1]
        mission_relative_km = float(np.linalg.norm(mission_tracker_state - state_terminal))

    return _case_result(
        case=case,
        payload=payload,
        et0=et0,
        period_s=period_s,
        terminal_t_s=end_terminal,
        degrees_1p=(int(earth_1p), int(moon_1p)),
        degrees_10p=(int(earth_10p), int(moon_10p)),
        state_1p=state_1p,
        state_terminal=state_terminal,
        acceleration_t0=acceleration_t0,
        flux_t0=flux_t0,
        tracker_area_to_mass=tracker_area_to_mass,
        mission_relative_km=mission_relative_km,
        mission_tracker_state=mission_tracker_state,
        elapsed={
            "one_period": elapsed_1p,
            "terminal": elapsed_terminal,
            "mission": elapsed_mission,
            "total": time.perf_counter() - started,
        },
    )


def _shadow_reference_t_eval(
    et0: float,
    periods: int,
    period_s: float,
    step_s: float,
) -> FloatArray:
    """构造阴影参考轨迹的采样时刻，包含一周期与全窗口端点。"""
    if int(periods) < 1:
        raise ValueError(f"periods 须为正整数，当前 {periods}")
    if not math.isfinite(period_s) or period_s <= 0.0:
        raise ValueError(f"period_s 须为正有限值，当前 {period_s}")
    if not math.isfinite(step_s) or step_s <= 0.0:
        raise ValueError(f"shadow_step_s 须为正有限值，当前 {step_s}")
    duration = int(periods) * float(period_s)
    count = max(2, int(math.ceil(duration / float(step_s))) + 1)
    base = np.linspace(float(et0), float(et0) + duration, count)
    return np.unique(
        np.concatenate(
            [
                base,
                [float(et0) + float(period_s), float(et0) + duration],
            ]
        )
    )


def _run_shadow_reference(payload: dict[str, Any]) -> dict[str, Any]:
    """子进程入口：独立传播 SRP 关参考轨迹并统计阴影窗口。"""
    for variable in (
        "RAYON_NUM_THREADS",
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
    ):
        os.environ.setdefault(variable, "1")
    started = time.perf_counter()
    spice = SPICEManager()
    load_design_kernels(spice)
    et0 = float(spice.utc_to_et(str(payload["epoch"])))
    dynamics = CR3BPDynamics(earth_moon_system())
    synodic = SynodicJ2000System(dynamics.system, spice)
    frame = _synodic_frame(synodic, et0)
    period_s = _period_seconds(frame, dynamics, float(payload["period_tu"]))
    periods = int(payload["periods"])
    seed_j2000 = _seed_j2000(frame, payload["seed_synodic"], et0)
    end = et0 + periods * period_s
    rtol = float(payload["rtol"])
    max_step = float(payload["max_step"])
    max_steps = int(payload["max_steps"])
    earth_10p, moon_10p = payload["degrees_10p"]
    model = build_reference_model(
        spice,
        earth_degree=int(earth_10p),
        moon_degree=int(moon_10p),
        srp_area=None,
        rtol=rtol,
        max_step=max_step,
    )
    dense_t_eval = _shadow_reference_t_eval(
        et0,
        periods,
        period_s,
        float(payload["shadow_step_s"]),
    )
    result = _propagate(
        model,
        seed_j2000,
        et0,
        end,
        t_eval=dense_t_eval,
        initial_step=max_step,
        max_steps=max_steps,
    )
    times = np.asarray(result["time"], dtype=float)
    states = np.asarray(result["states"], dtype=float)
    stats = _shadow_stats(model, times, states, et0, period_s, periods)
    return {
        "mode": "shadow_reference",
        "epoch": str(payload["epoch"]),
        "et0": et0,
        "periods": periods,
        "degrees_10p": [int(earth_10p), int(moon_10p)],
        "shadow_step_s": float(payload["shadow_step_s"]),
        "samples": int(times.size),
        "shadow_stats": stats,
        "elapsed_s": time.perf_counter() - started,
    }


def _payloads(
    args: argparse.Namespace,
    seed_synodic: npt.ArrayLike,
    period_tu: float,
) -> list[dict[str, Any]]:
    """构造每个算例的子进程载荷。

    所有算例都计算任务相对距离，目标面质比取算例自身值，追踪器倍率取
    ``tracker_area_to_mass / target_area_to_mass``。所有算例的目标传播只
    请求终端时刻，不携带阴影采样配置。
    """
    cases = build_cases(args.target_area_to_mass)
    if args.quick:
        keep = {"off", "cannonball_full_sun", "cannonball_earth_moon", "ecom_periodic"}
        cases = tuple(case for case in cases if case.key in keep)
    ratio = float(args.tracker_area_to_mass) / float(args.target_area_to_mass)
    payloads = []
    for case in cases:
        payloads.append(
            {
                "mode": "case",
                "case": asdict(case),
                "epoch": args.epoch,
                "seed_synodic": np.asarray(seed_synodic, dtype=float).tolist(),
                "period_tu": float(period_tu),
                "periods": int(args.periods),
                "degrees_1p": (args.earth_degree, args.moon_degree),
                "degrees_10p": (args.ten_earth_degree, args.ten_moon_degree),
                "rtol": float(args.rtol),
                "max_step": float(args.max_step),
                "max_steps": int(args.max_steps),
                "mission": True,
                "mission_separation_km": float(args.mission_separation_km),
                "tracker_area_to_mass_ratio": ratio,
                "t_eval_mode": "terminal_only",
            }
        )
    return payloads


def _shadow_payload(
    args: argparse.Namespace,
    seed_synodic: npt.ArrayLike,
    period_tu: float,
) -> dict[str, Any]:
    """构造独立阴影参考轨迹的子进程载荷。"""
    return {
        "mode": "shadow_reference",
        "epoch": args.epoch,
        "seed_synodic": np.asarray(seed_synodic, dtype=float).tolist(),
        "period_tu": float(period_tu),
        "periods": int(args.periods),
        "degrees_10p": (args.ten_earth_degree, args.ten_moon_degree),
        "rtol": float(args.rtol),
        "max_step": float(args.max_step),
        "max_steps": int(args.max_steps),
        "shadow_step_s": float(args.shadow_step),
    }


def _worker(payload: dict[str, Any]) -> dict[str, Any]:
    """子进程入口分发：算例或阴影参考轨迹。"""
    if payload.get("mode") == "shadow_reference":
        return _run_shadow_reference(payload)
    return _run_case(payload)


def _case_map(results: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """按 key 索引算例结果。"""
    return {result["key"]: result for result in results}


def _state_difference(
    left: dict[str, Any],
    right: dict[str, Any],
    suffix: str,
) -> tuple[float, float]:
    """返回两个算例某时刻的位置差 km 与速度差 m/s。"""
    left_state = np.asarray(left[f"state_{suffix}"], dtype=float)
    right_state = np.asarray(right[f"state_{suffix}"], dtype=float)
    position = float(np.linalg.norm(left_state[:3] - right_state[:3]))
    velocity = float(np.linalg.norm(left_state[3:] - right_state[3:])) * 1000.0
    return position, velocity


def _mission_difference(left: dict[str, Any], right: dict[str, Any]) -> float | None:
    """返回两个算例任务相对距离的绝对差，单位 km。"""
    if left["mission_relative_km"] is None or right["mission_relative_km"] is None:
        return None
    return abs(float(left["mission_relative_km"]) - float(right["mission_relative_km"]))


def _fmt(value: float | None, digits: int = 6) -> str:
    """格式化表格数值。"""
    if value is None:
        return "-"
    if value == 0.0:
        return "0"
    return f"{float(value):.{digits}e}"


def _fmt_fixed(value: float | None, digits: int = 3) -> str:
    """格式化普通浮点数。"""
    if value is None:
        return "-"
    return f"{float(value):.{digits}f}"


def _table_line(cells: list[str]) -> str:
    """输出一行 Markdown 表格。"""
    return "| " + " | ".join(cells) + " |"


def _model_notes_markdown() -> list[str]:
    """返回结果表中的紧凑模型说明。"""
    return [
        "## 模型说明",
        "",
        f"- P_ref 为 {SOLAR_PRESSURE_1AU:.6e} N/m2，由 1367 W/m2 参考辐照度除以光速派生。",
        "- D 从太阳指向航天器。标准 ECOM 的 e_D 从航天器指向太阳，D 系数反号。",
        (
            "- Y 是轨道法向 unit(r x v)，不是帆板轴。B 等于 D x Y 且不归一化，"
            "标准 ECOM 的 B 方向相反，系数换算含 |D x Y|。"
        ),
        "- u 取 atan2(r 点乘 B, r 点乘 D)。标准 ECOM 的 u 相位零点不同。",
        "- dyb[0] 是等效面质比，dyb[1..8] 是相对 dyb[0] 的比值，不是 1 AU 绝对加速度。",
        "- 冻结算例的 dyb[0] 含 (1+dyb1+dyb3) 折叠因子，与目标 A/m 不成简单 Cr 倍关系。",
        "- u 冻结为 0 时 dyb2、dyb4、dyb6 无效，其余周期项退化为常值偏置。",
        "- 变质量光压只在 7D 低推力路径可用，6D 主路径不适用，本矩阵不做数值积分。",
        "- 未含航天器姿态与面元、热再辐射、地球反照与红外、TSI 变化。",
        "- 阴影未含光行时、地球扁率与临边昏暗。多遮挡体合成取 min 时是光照份额上界。",
        "- 6D 编译传播只有 rtol 单容差，ForceModel.atol 不参与误差控制，脚本不提供 --atol。",
        "- 阴影事件统计用独立的 SRP 关参考轨迹，入影与出影按光照份额阈值跨越插值。",
        "",
    ]


def format_markdown(payload: dict[str, Any]) -> str:
    """生成 Markdown 结果表。"""
    config = payload["config"]
    results = payload["results"]
    cases = _case_map(results)
    baseline = cases["off"]
    periods = int(config["periods"])
    period_word = f"{periods} 周期"
    ratio = float(config["tracker_area_to_mass_ratio"])
    lines = ["# 光压模型矩阵（#959）", ""]
    lines.extend(
        [
            "## 运行配置",
            "",
            f"- 历元：{config['epoch']}，SPICE et {config['et0']:.3f} s",
            (
                f"- 拟 DRO 种子：{config['grid']} 点，振幅 {config['amplitude']:.6f}，"
                f"周期 {config['period_s']:.3f} s"
            ),
            (f"- 周期数：{periods}，{period_word}时长 {config['period_s'] * periods:.3f} s"),
            (f"- 一周期力模型阶次：地球 {config['degrees_1p'][0]}，月球 {config['degrees_1p'][1]}"),
            (
                f"- {period_word}力模型阶次：地球 {config['degrees_10p'][0]}，"
                f"月球 {config['degrees_10p'][1]}"
            ),
            (
                f"- 目标面质比：{config['target_area_to_mass']:.4f} m2/kg，"
                f"追踪器面质比：{config['tracker_area_to_mass']:.4f} m2/kg，"
                f"比率：{ratio:.4f}"
            ),
            f"- 任务相对距离初始间隔：{config['mission_separation_km']:.3f} km",
            (f"- 阴影参考：独立传播的 SRP 关基准轨迹，采样步长 {config['shadow_step_s']:.1f} s"),
            (f"- 传播容差：rtol {config['rtol']:.1e}，6D 编译路径为单容差，atol 不参与误差控制"),
            f"- 传播步长上限：{config['max_step']:.1f} s",
            "",
        ]
    )
    if periods == 1:
        lines.extend(["周期数为 1，表中 N 周期列与一周期列是同一段弧。", ""])
    lines.extend(_model_notes_markdown())

    lines.extend(
        [
            "## 模型形式矩阵",
            "",
            (
                "绝对轨迹差相对光压关基准。任务相对距离为目标与追踪器在给定初始"
                f"间隔下的 {period_word} J2000 相对距离。追踪器面质比按该行"
                f"目标面质比乘比率 {ratio:.4f} 构造。ECOM 冻结算例的 dyb0 含 "
                "D 方向折叠因子，与目标 A/m 不成简单 Cr 倍关系。"
            ),
            "",
        ]
    )
    header = [
        "模型",
        "遮挡体",
        "目标 A/m m2/kg",
        "追踪器 A/m m2/kg",
        "Cr",
        "dyb0 或 Cr*A/m",
        "t0 差分加速度 m/s2",
        "t0 光照份额",
        "一周期 dr km",
        "一周期 dv m/s",
        f"{period_word} dr km",
        f"{period_word} dv m/s",
        f"{period_word}任务相对距离 km",
    ]
    lines.append(_table_line(header))
    lines.append(_table_line(["---"] * len(header)))
    model_keys = [
        key
        for key in (
            "off",
            "cannonball_full_sun",
            "cannonball_earth",
            "cannonball_moon",
            "cannonball_earth_moon",
            "ecom_u0_frozen",
            "ecom_periodic",
        )
        if key in cases
    ]
    for key in model_keys:
        result = cases[key]
        dr_1p, dv_1p = _state_difference(result, baseline, "1p")
        dr_terminal, dv_terminal = _state_difference(result, baseline, "terminal")
        if result["kind"] == "ecom":
            effective_dyb0 = f"{result['dyb'][0]:.5f}"
        elif result["kind"] == "off":
            effective_dyb0 = "-"
        else:
            effective_dyb0 = f"{result['cr'] * result['target_area_to_mass']:.5f}"
        lines.append(
            _table_line(
                [
                    result["label"],
                    "、".join(result["shadow_bodies"]) if result["shadow_bodies"] else "无",
                    _fmt_fixed(result["target_area_to_mass"], 4)
                    if result["kind"] != "off"
                    else "-",
                    _fmt_fixed(result["tracker_area_to_mass"], 4)
                    if result["kind"] != "off" and result["tracker_area_to_mass"] is not None
                    else "-",
                    _fmt_fixed(result["cr"], 2) if result["kind"] != "off" else "-",
                    effective_dyb0,
                    _fmt(result["acceleration_t0_norm_m_s2"]),
                    _fmt_fixed(result["flux_t0"], 6),
                    _fmt_fixed(dr_1p, 3),
                    _fmt(dv_1p),
                    _fmt_fixed(dr_terminal, 3),
                    _fmt(dv_terminal),
                    _fmt_fixed(result["mission_relative_km"], 3),
                ]
            )
        )
    lines.append("")

    full_sun = cases.get("cannonball_full_sun")
    shadow_keys = [
        key
        for key in ("cannonball_earth", "cannonball_moon", "cannonball_earth_moon")
        if key in cases
    ]
    if full_sun is not None and shadow_keys:
        lines.extend(
            [
                "## 阴影开关控制差",
                "",
                (
                    "每个阴影算例与全光照算例在同一力模型下的差。任务相对距离差取两者 "
                    f"{period_word}相对距离之差的绝对值。"
                ),
                "",
            ]
        )
        header = [
            "模型",
            "一周期 dr km",
            "一周期 dv m/s",
            f"{period_word} dr km",
            f"{period_word} dv m/s",
            f"{period_word}任务相对距离差 km",
        ]
        lines.append(_table_line(header))
        lines.append(_table_line(["---"] * len(header)))
        for key in shadow_keys:
            result = cases[key]
            dr_1p, dv_1p = _state_difference(result, full_sun, "1p")
            dr_terminal, dv_terminal = _state_difference(result, full_sun, "terminal")
            lines.append(
                _table_line(
                    [
                        result["label"],
                        _fmt_fixed(dr_1p, 3),
                        _fmt(dv_1p),
                        _fmt_fixed(dr_terminal, 3),
                        _fmt(dv_terminal),
                        _fmt_fixed(_mission_difference(result, full_sun), 3),
                    ]
                )
            )
        lines.append("")

    nominal = cases.get("cannonball_earth_moon")
    area_to_mass_rows = [
        (key, value)
        for key, value in (
            ("area_to_mass_0005", 0.005),
            ("cannonball_earth_moon", float(config["target_area_to_mass"])),
            ("area_to_mass_0020", 0.02),
        )
        if key in cases
    ]
    if nominal is not None and area_to_mass_rows:
        lines.extend(
            [
                "## 面质比扫描",
                "",
                (
                    "相对光压关的绝对差，以及相对基准算例 "
                    f"{config['target_area_to_mass']:.4f} m2/kg 的增量差。"
                    f"Cr 固定 1.5，遮挡体为地球与月球，追踪器面质比为该行"
                    f"目标值乘比率 {ratio:.4f}。"
                ),
                "",
            ]
        )
        header = [
            "A/m m2/kg",
            "追踪器 A/m m2/kg",
            "t0 差分加速度 m/s2",
            "一周期 dr km",
            "一周期 dv m/s",
            f"{period_word} dr km",
            f"{period_word} dv m/s",
            f"{period_word}任务相对距离 km",
            "相对基准算例一周期 dr km",
            f"相对基准算例 {period_word} dr km",
        ]
        lines.append(_table_line(header))
        lines.append(_table_line(["---"] * len(header)))
        for key, value in area_to_mass_rows:
            result = cases[key]
            dr_1p, dv_1p = _state_difference(result, baseline, "1p")
            dr_terminal, dv_terminal = _state_difference(result, baseline, "terminal")
            rel_1p, _ = _state_difference(result, nominal, "1p")
            rel_terminal, _ = _state_difference(result, nominal, "terminal")
            lines.append(
                _table_line(
                    [
                        f"{value:.4f}",
                        _fmt_fixed(result["tracker_area_to_mass"], 4),
                        _fmt(result["acceleration_t0_norm_m_s2"]),
                        _fmt_fixed(dr_1p, 3),
                        _fmt(dv_1p),
                        _fmt_fixed(dr_terminal, 3),
                        _fmt(dv_terminal),
                        _fmt_fixed(result["mission_relative_km"], 3),
                        _fmt_fixed(rel_1p, 3),
                        _fmt_fixed(rel_terminal, 3),
                    ]
                )
            )
        lines.append("")

    cr_rows = [
        (key, value)
        for key, value in (
            ("cr_1p0", 1.0),
            ("cr_1p3", 1.3),
            ("cannonball_earth_moon", 1.5),
            ("cr_2p0", 2.0),
        )
        if key in cases
    ]
    if nominal is not None and cr_rows:
        lines.extend(
            [
                "## 反射系数扫描",
                "",
                (
                    "相对光压关的绝对差，以及相对基准算例 Cr 1.5 的增量差。"
                    f"面质比固定 {config['target_area_to_mass']:.4f} m2/kg，"
                    f"遮挡体为地球与月球，追踪器面质比为该行目标值乘比率 "
                    f"{ratio:.4f}。"
                ),
                "",
            ]
        )
        header = [
            "Cr",
            "目标 A/m m2/kg",
            "追踪器 A/m m2/kg",
            "t0 差分加速度 m/s2",
            "一周期 dr km",
            "一周期 dv m/s",
            f"{period_word} dr km",
            f"{period_word} dv m/s",
            f"{period_word}任务相对距离 km",
            "相对基准算例一周期 dr km",
            f"相对基准算例 {period_word} dr km",
        ]
        lines.append(_table_line(header))
        lines.append(_table_line(["---"] * len(header)))
        for key, value in cr_rows:
            result = cases[key]
            dr_1p, dv_1p = _state_difference(result, baseline, "1p")
            dr_terminal, dv_terminal = _state_difference(result, baseline, "terminal")
            rel_1p, _ = _state_difference(result, nominal, "1p")
            rel_terminal, _ = _state_difference(result, nominal, "terminal")
            lines.append(
                _table_line(
                    [
                        f"{value:.1f}",
                        _fmt_fixed(result["target_area_to_mass"], 4),
                        _fmt_fixed(result["tracker_area_to_mass"], 4),
                        _fmt(result["acceleration_t0_norm_m_s2"]),
                        _fmt_fixed(dr_1p, 3),
                        _fmt(dv_1p),
                        _fmt_fixed(dr_terminal, 3),
                        _fmt(dv_terminal),
                        _fmt_fixed(result["mission_relative_km"], 3),
                        _fmt_fixed(rel_1p, 3),
                        _fmt_fixed(rel_terminal, 3),
                    ]
                )
            )
        lines.append("")

    shadow_result = payload.get("shadow")
    shadow_stats = shadow_result.get("shadow_stats") if shadow_result else None
    if shadow_stats:
        lines.extend(
            [
                "## 阴影事件统计",
                "",
                (
                    "阴影参考轨迹为独立传播的 SRP 关基准，按 "
                    f"{shadow_stats['step_s']:.3f} s 采样。入影与出影按光照份额"
                    "阈值跨越线性插值给出，时长是出影减入影，不按采样点数乘"
                    "步长计算。等效时长是 (1 - flux) 对时间的积分。表中入影"
                    "与出影列是相对初始历元的秒数，JSON 保存绝对 SPICE et 秒。"
                ),
                "",
            ]
        )
        header = [
            "遮挡体",
            "窗口",
            "类型",
            "入影 s",
            "出影 s",
            "时长 s",
            "等效时长 s",
            "最小光照份额",
            "截断",
        ]
        lines.append(_table_line(header))
        lines.append(_table_line(["---"] * len(header)))
        shadow_windows = ("full_window",) if periods == 1 else ("one_period", "full_window")
        for name in ("earth", "moon", "earth_moon"):
            for window in shadow_windows:
                summary = shadow_stats[name][window]
                window_label = "一周期" if periods == 1 or window == "one_period" else period_word
                rows = [
                    ("阴影", summary["windows"]),
                    ("本影", summary["umbra_windows"]),
                ]
                for kind, windows in rows:
                    if not windows:
                        lines.append(
                            _table_line(
                                [
                                    name,
                                    window_label,
                                    kind,
                                    "-",
                                    "-",
                                    _fmt_fixed(summary["duration_s"], 1)
                                    if kind == "阴影"
                                    else _fmt_fixed(summary["umbra_duration_s"], 1),
                                    _fmt_fixed(summary["equivalent_s"], 1)
                                    if kind == "阴影"
                                    else _fmt_fixed(summary["umbra_equivalent_s"], 1),
                                    "1.000000",
                                    "无事件",
                                ]
                            )
                        )
                        continue
                    for item in windows:
                        truncated = (
                            "是" if (item["truncated_start"] or item["truncated_end"]) else "否"
                        )
                        lines.append(
                            _table_line(
                                [
                                    name,
                                    window_label,
                                    kind,
                                    _fmt_fixed(item["ingress_s"] - config["et0"], 3),
                                    _fmt_fixed(item["egress_s"] - config["et0"], 3),
                                    _fmt_fixed(item["duration_s"], 3),
                                    _fmt_fixed(item["equivalent_s"], 3),
                                    _fmt_fixed(item["min_flux"], 6),
                                    truncated,
                                ]
                            )
                        )
        lines.append("")
        lines.extend(
            [
                "### 同时遮挡",
                "",
                (
                    "同时遮挡窗口取地球与月球阴影窗口的交集。交集为空时表示"
                    "该窗口内没有同时被两者遮挡的时段。"
                ),
                "",
            ]
        )
        header = [
            "窗口",
            "入影 s",
            "出影 s",
            "时长 s",
            "等效时长 s",
            "最小光照份额",
            "截断",
        ]
        lines.append(_table_line(header))
        lines.append(_table_line(["---"] * len(header)))
        for window in shadow_windows:
            summary = shadow_stats["simultaneous"][window]
            window_label = "一周期" if periods == 1 or window == "one_period" else period_word
            if not summary["windows"]:
                lines.append(
                    _table_line(
                        [
                            window_label,
                            "-",
                            "-",
                            "0.000",
                            "0.000",
                            "1.000000",
                            "无事件",
                        ]
                    )
                )
                continue
            for item in summary["windows"]:
                truncated = "是" if (item["truncated_start"] or item["truncated_end"]) else "否"
                lines.append(
                    _table_line(
                        [
                            window_label,
                            _fmt_fixed(item["ingress_s"] - config["et0"], 3),
                            _fmt_fixed(item["egress_s"] - config["et0"], 3),
                            _fmt_fixed(item["duration_s"], 3),
                            _fmt_fixed(item["equivalent_s"], 3),
                            _fmt_fixed(item["min_flux"], 6),
                            truncated,
                        ]
                    )
                )
        lines.append("")

    lines.extend(["## 排序", ""])
    ranked = [key for key in model_keys if key != "off"]
    ranked.sort(
        key=lambda key: _state_difference(cases[key], baseline, "terminal")[0],
        reverse=True,
    )
    lines.append(f"按 {period_word}绝对位置差从大到小排序。")
    lines.append("")
    for index, key in enumerate(ranked, start=1):
        dr_terminal, dv_terminal = _state_difference(cases[key], baseline, "terminal")
        lines.append(
            f"{index}. {cases[key]['label']}，{dr_terminal:.3f} km，"
            f"{dv_terminal:.6e} m/s，"
            f"任务相对距离 {_fmt_fixed(cases[key]['mission_relative_km'], 3)} km"
        )
    lines.append("")
    return "\n".join(lines)


def _json_safe(value: Any) -> Any:
    """把 numpy 与路径等对象转成 JSON 可序列化类型。"""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    return value


def run_matrix(args: argparse.Namespace) -> dict[str, Any]:
    """运行矩阵并返回配置、算例结果与独立阴影参考结果。"""
    started = time.perf_counter()
    seed = build_quasi_dro_seed()
    payloads = _payloads(args, seed.section_synodic, seed.period_tu)
    payloads.append(_shadow_payload(args, seed.section_synodic, seed.period_tu))
    jobs = max(1, int(args.jobs))
    if jobs == 1 or len(payloads) == 1:
        results = [_worker(payload) for payload in payloads]
    else:
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            results = list(executor.map(_worker, payloads))
    case_results = [result for result in results if result["mode"] == "case"]
    shadow_results = [result for result in results if result["mode"] == "shadow_reference"]
    if not case_results or len(shadow_results) != 1:
        raise RuntimeError("矩阵结果缺少算例或独立阴影参考轨迹")
    elapsed = time.perf_counter() - started
    first = case_results[0]
    return {
        "config": {
            "epoch": args.epoch,
            "et0": first["et0"],
            "period_s": first["period_s"],
            "periods": int(args.periods),
            "grid": int(seed.grid),
            "amplitude": float(seed.amplitude),
            "rotation_number": float(seed.rotation_number),
            "period_tu": float(seed.period_tu),
            "degrees_1p": [int(args.earth_degree), int(args.moon_degree)],
            "degrees_10p": [int(args.ten_earth_degree), int(args.ten_moon_degree)],
            "rtol": float(args.rtol),
            "atol": None,
            "tolerance": "rtol only",
            "max_step": float(args.max_step),
            "max_steps": int(args.max_steps),
            "mission_separation_km": float(args.mission_separation_km),
            "target_area_to_mass": float(args.target_area_to_mass),
            "tracker_area_to_mass": float(args.tracker_area_to_mass),
            "tracker_area_to_mass_ratio": float(args.tracker_area_to_mass)
            / float(args.target_area_to_mass),
            "shadow_step_s": float(args.shadow_step),
            "jobs": jobs,
            "quick": bool(args.quick),
            "wall_elapsed_s": elapsed,
        },
        "model_notes": "\n".join(_model_notes_markdown()),
        "results": case_results,
        "shadow": shadow_results[0],
    }


def _require_positive_finite(
    parser: argparse.ArgumentParser,
    name: str,
    value: float,
) -> None:
    """校验参数为正有限值，失败时由 argparse 报错退出。"""
    if not math.isfinite(float(value)) or float(value) <= 0.0:
        parser.error(f"{name} 须为正有限值，当前 {value}")


def _validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    """统一校验进入计算与报告的参数。"""
    _require_positive_finite(parser, "--target-area-to-mass", args.target_area_to_mass)
    _require_positive_finite(parser, "--tracker-area-to-mass", args.tracker_area_to_mass)
    _require_positive_finite(parser, "--mission-separation-km", args.mission_separation_km)
    _require_positive_finite(parser, "--shadow-step", args.shadow_step)
    _require_positive_finite(parser, "--rtol", args.rtol)
    _require_positive_finite(parser, "--max-step", args.max_step)
    if int(args.periods) < 1:
        parser.error(f"--periods 须为正整数，当前 {args.periods}")
    if int(args.max_steps) < 1:
        parser.error(f"--max-steps 须为正整数，当前 {args.max_steps}")
    if int(args.jobs) < 1:
        parser.error(f"--jobs 须为正整数，当前 {args.jobs}")
    for name in ("earth_degree", "moon_degree", "ten_earth_degree", "ten_moon_degree"):
        if int(getattr(args, name)) < 2:
            parser.error(f"--{name.replace('_', '-')} 须不小于 2")


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """解析命令行参数。

    6D 编译传播只有 rtol 单容差，脚本不提供 ``--atol``。传入 ``--atol``
    会由 argparse 按未知参数拒绝。
    """
    parser = argparse.ArgumentParser(description="光压模型矩阵（#959）")
    parser.add_argument("--epoch", default=DEFAULT_EPOCH, help="UTC 历元，缺省 2026-01-01T00:00:00")
    parser.add_argument("--periods", type=int, default=DEFAULT_PERIODS, help="绝对轨迹差的周期数")
    parser.add_argument("--earth-degree", type=int, default=DEFAULT_EARTH_DEGREE_1P)
    parser.add_argument("--moon-degree", type=int, default=DEFAULT_MOON_DEGREE_1P)
    parser.add_argument("--ten-earth-degree", type=int, default=DEFAULT_EARTH_DEGREE_10P)
    parser.add_argument("--ten-moon-degree", type=int, default=DEFAULT_MOON_DEGREE_10P)
    parser.add_argument("--rtol", type=float, default=1e-12)
    parser.add_argument("--max-step", type=float, default=1800.0)
    parser.add_argument("--max-steps", type=int, default=400_000)
    parser.add_argument(
        "--mission-separation-km",
        type=float,
        default=DEFAULT_MISSION_SEPARATION_KM,
    )
    parser.add_argument(
        "--target-area-to-mass",
        type=float,
        default=DEFAULT_TARGET_AREA_TO_MASS,
    )
    parser.add_argument(
        "--tracker-area-to-mass",
        type=float,
        default=DEFAULT_TRACKER_AREA_TO_MASS,
    )
    parser.add_argument("--shadow-step", type=float, default=DEFAULT_SHADOW_STEP_S)
    parser.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--quick", action="store_true", help="低阶单周期冒烟")
    parser.add_argument("--output", default=None, help="Markdown 输出路径，缺省打印到标准输出")
    parser.add_argument("--json", default=None, help="JSON 输出路径")
    args = parser.parse_args(argv)
    _validate_args(parser, args)
    if args.quick:
        args.periods = 1
        args.earth_degree = min(args.earth_degree, 2)
        args.moon_degree = min(args.moon_degree, 2)
        args.ten_earth_degree = min(args.ten_earth_degree, 2)
        args.ten_moon_degree = min(args.ten_moon_degree, 2)
        args.max_step = max(args.max_step, 3600.0)
        args.shadow_step = max(args.shadow_step, 1800.0)
    return args


def main(argv: list[str] | None = None) -> int:
    """脚本入口。"""
    args = _parse_args(argv)
    payload = run_matrix(args)
    markdown = format_markdown(payload)
    if args.output:
        Path(args.output).write_text(markdown + "\n", encoding="utf-8")
    else:
        print(markdown)
    if args.json:
        Path(args.json).write_text(
            json.dumps(_json_safe(payload), ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
