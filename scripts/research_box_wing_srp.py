"""平板、N 板与 box-wing 太阳光压研究模型卡（#979）。

背景与结论
----------

生产光压只有 cannonball 与 ECOM，``ForceModel`` 没有姿态与面元输入，Rust 编译
力只有 ``CompiledForce::SRP`` 与 ``EcomSrp``。本脚本是研究层实现，只被本目录与
对应物理测试使用，不进入 Facade、MCP、CLI 或 catalog，也不修改 ``e2m2e/`` 与
``crates/``。

脚本核对平板力公式的符号与系数，推导球面与平板的等效 Cr，按 N 板叠加实现
box-wing 与单板面元求和，并对两类代表航天器给出逐点加速度、一周期与十周期
轨迹差、最优单 Cr 残差与 1 度姿态误差敏感性。结论是本轮不纳入生产。原因有
四点。没有具体任务给出姿态时间线、帆板转角与逐面光学系数。公开力契约、Rust
力元组、配置序列化与 ABI 都要新增姿态依赖。box-wing 本身不含自遮挡与互反射，
复杂构型上它不是真值。站保误差模型只按 Cr 或 ``dyb[0]`` 缩放，直接接入会静默
绕过误差传播。复议条件与复跑命令见文末。

符号与平板公式
--------------

取 ``e_S`` 为从面元指向太阳的单位向量，即入射光传播方向 ``s_light = -e_S`` 的
反方向。取 ``e_N`` 为受照面的外法向，且 ``cos(theta) = e_N . e_S > 0``。``theta``
是入射光与面元法向的夹角，范围 ``0 <= theta < 90 deg``。``alpha`` 为吸收率，
``rho`` 为镜面反射率，``delta`` 为漫反射率，满足 ``alpha + rho + delta = 1``。
``P`` 为当地太阳辐射压力，``P = P1AU * (AU / r)^2``，``P1AU`` 取仓库常量
``SOLAR_PRESSURE_1AU = 1367 / c = 4.559821e-6 N/m^2``，已经除过光速，直接当
压力使用。

平板力为

    F = -P A cos(theta) [(alpha + delta) e_S + (2 rho cos(theta) + 2 delta / 3) e_N]

把 ``e_S`` 分解为 ``e_S = cos(theta) e_N + sin(theta) t``，``t`` 为面内单位向量，
得到

    F = -P A cos(theta) [((1 + rho) cos(theta) + 2 delta / 3) e_N
                        + (1 - rho) sin(theta) t]

法向系数是 ``(1 + rho) cos(theta) + 2 delta / 3``，切向系数是
``(1 - rho) sin(theta)``。三个极限锁定符号。纯吸收 ``alpha = 1`` 时
``F = P A cos(theta) s_light``，法向入射为 ``P A s_light``。纯镜面 ``rho = 1``
时 ``F = -2 P A cos(theta)^2 e_N``，法向入射为 ``2 P A s_light``。纯漫反射
``delta = 1`` 时 ``F = P A cos(theta) [s_light - (2 / 3) e_N]``，法向入射为
``(5 / 3) P A s_light``。符号容易出错的地方是 ``e_S`` 与 ``s_light`` 差一个
负号，以及 ``e_N`` 取受照面外法向，实现与测试只采用这一种约定。

球面与平板 Cr
-------------

对半径 ``R`` 的球面积分受照半球，``dA = R^2 dOmega``，投影面积
``A_cb = pi R^2``，得到

    F_sphere = P pi R^2 (1 + 4 delta / 9) s_light
    Cr_sphere = 1 + 4 delta / 9

球面 Cr 与 ``rho`` 无关。纯吸收与纯镜面都给出 ``Cr = 1``，因为球面镜面反射的
横向动量相互抵消。纯漫反射给出 ``13 / 9 = 1.444``。脚本用受照半球的数值积分
复核这条闭式公式，积分直接对每个面元调用平板公式，不引用闭式结果。

对平板定义沿太阳方向的等效 Cr

    Cr_plate(theta) = F . s_light / (P A cos(theta))
                    = 1 - rho + 2 rho cos(theta)^2 + (2 delta / 3) cos(theta)

法向入射 ``Cr_plate(0) = 1 + rho + 2 delta / 3``。``theta`` 趋近 90 度时投影面积
趋零。仓库默认 ``Cr = 1.5`` 若解释成球面材料系数，需要 ``delta = 1.125``，超出
物理范围，因此它只能当经验参数，不能由 ``alpha``、``rho``、``delta`` 反推。

逐点表里的 ``Cr_eq`` 是另一个口径。它把整块 box-wing 的沿太阳方向加速度折算
到固定基准面积 ``A_base`` 的 cannonball，``Cr_eq = F . s_light / (P A_base)``，
不除 ``cos(theta)``。它用于和同面积的 cannonball 基线比较，不是单块平板的
材料等效 ``Cr_plate(theta)``。

N 板与 box-wing 叠加
--------------------

N 块平板第 ``i`` 块面积 ``A_i``、受照面外法向 ``n_i``、光学系数
``(alpha_i, rho_i, delta_i)``、可见因子 ``v_i`` 在 0 到 1 之间。总力为

    F = sum_i v_i P A_i max(n_i . e_S, 0)
        [(alpha_i + delta_i) s_light - (2 rho_i (n_i . e_S) + 2 delta_i / 3) n_i]

box-wing 是 N 板的特例。本体取 6 个面，两块帆板各取正面与反面，共 10 块板。
零厚度帆板的正反两面法向为 ``n`` 与 ``-n``，光学系数分别给出，任一面只在
``n . e_S > 0`` 时受力。有限厚度帆板还要加 4 个侧面，侧面面积小，但掠射角下
投影面积不可忽略。脚本只实现零厚度帆板与常值可见因子，不给力矩。

自遮挡与互反射边界
------------------

凸本体不需要自遮挡，6 个面里只有 ``n_i . e_S > 0`` 的面受照，
``sum_i A_i max(n_i . e_S, 0)`` 等于投影面积，这是精确的几何 oracle。box-wing
的帆板与本体、帆板与帆板可能互相遮挡，凸性不成立。精确自遮挡要沿 ``e_S`` 把
遮挡体投影到受照面所在平面，做多边形裁剪求交叠面积，``v_i = 1 - A_shadow / A_i``。
脚本不实现自遮挡，因此对帆板进入本体阴影的构型会高估受照面积，结果只在帆板
位于本体阴影之外的 Sun 角范围内成立。Zapevalin 2026 对 Galileo FOC 的结果是
box-wing 平均高估光压力约 9.1%，其中自遮挡约 8.9%，说明复杂构型不能把
box-wing 当真值。

互反射方面，镜面一次反射方向为 ``s_r = s_light - 2 (n . s_light) n``，反射能量
份额为 ``rho_i``。Galileo FOC 的 box-wing 互反射平均约 0.3%，首次反射约 0.1%，
二次反射约 0.007%，漫反射互反射低于 0.01%。脚本默认忽略互反射。高精度定轨或
紧凑多板构型可加一次镜面反射，二次反射只在需要亚 0.01% 精度时加入。热再辐射
不属于直接太阳光压，归 #978。脚本也不含地球反照、红外、光行时、地球扁率与
临边昏暗。

本脚本不实现阴影，所有算例默认全光照。生产接入时应逐板乘以仓库
``ConicalShadowModel`` 的同一通量因子。地月距离处太阳角半径约 0.00465 rad，
十米尺度航天器在日面上的张角远小于此，逐板分别算阴影没有必要。

两类代表航天器几何
------------------

航天器 A 是 2 m x 2 m x 2 m 本体加两块 2 m x 4 m 帆板，质量 1000 kg。本体 6 个
面各 4 m^2。每块帆板 8 m^2，两块合计 16 m^2。本体光学系数
``alpha = 0.3``、``rho = 0.1``、``delta = 0.6``。帆板正面 ``0.8``、``0.1``、
``0.1``，背面 ``0.3``、``0.1``、``0.6``。cannonball 基线取投影面积 20 m^2 与
``Cr = 1.5``。帆板沿本体 Y 轴伸出，正反面法向在本体 XZ 平面内绕 Y 轴转
``beta`` 角，两块帆板共享同一法向。

航天器 B 是单块 100 m^2 平板，质量 200 kg，面质比 0.5 m^2/kg，光学系数
``alpha = 0.2``、``rho = 0.6``、``delta = 0.2``。cannonball 基线取面积 100 m^2
与 ``Cr = 1.5``。平板法向与太阳方向夹角为 ``theta``，轨迹算例中平板法向随太阳
转动并保持固定偏角 ``theta``。

两组光学系数是代表性假设，不是实测值。仓库常量取 DE440 月球引力参数
``4902.800118 km^3/s^2``。

数值实验
--------

轨道取月心二体加光压，近月点 3500 km、远月点 70000 km、半长轴 36750 km、
偏心率 0.90476、周期 632184.4 s 即 7.3169 d，近月点速度 1.63346 km/s。太阳方向
在轨道面内以 0.986 度每天转动，速率 ``2 pi / (365.25 * 86400) rad/s``。积分只含
月心点质量引力与光压，不含地球、太阳引力、阴影、自遮挡与互反射。比较的是
box-wing 与 cannonball 两条光压轨迹之差，不是绝对轨道预报。积分器为 DOP853，
``rtol = 1e-10``，位置 ``atol = 1e-8 km``，速度 ``atol = 1e-11 km/s``，
``max_step = T / 300``。

航天器 A 的逐点加速度，太阳沿本体 +X，``beta = 0``、45、90 度时 box-wing 加速度
约 ``1.125e-7``、``8.173e-8``、``2.736e-8 m/s^2``，与 ``Cr = 1.5`` 的 cannonball
差约 ``2.432e-8``、``5.593e-8``、``1.094e-7 m/s^2``，等效 Cr 约 1.233、0.892、
0.300。``beta = 45`` 度的离太阳方向分量约 ``7.591e-9 m/s^2``。

航天器 A 在 Sun 相位 ``phi0 = 0`` 时，一周期与十周期位置差，``beta = 0`` 约
51.4 km 与 435.2 km，``beta = 45`` 度约 117.1 km 与 1002.8 km，``beta = 90`` 度
约 231.2 km 与 2008.7 km。``phi0 = 90`` 度时分别约 1.65 km 与 113.8 km、
3.75 km 与 260.1 km、7.42 km 与 516.0 km。按 ``beta = 0`` 的等效 ``Cr = 1.233``
替换 cannonball 后，``phi0 = 0`` 时 ``beta = 0`` 降到数值底噪，``beta = 45`` 度
与 90 度仍留约 65.6 km 与 179.8 km 每周期、567.6 km 与 1576.2 km 十周期。
``beta = 44``、45、46 度三点相对同一 ``Cr = 1.5`` 基线的一周期差为 114.6、117.1、
119.5 km，十周期差为 981.4、1002.8、1024.3 km。这是 box-wing 与 cannonball 的
模型差，不是姿态灵敏度。相邻角度 box-wing 之间的直接差为 44-45 度 2.452 km 与
21.422 km，45-46 度 2.472 km 与 21.612 km，即每度约 2.5 km 每周期、21.5 km
十周期。模型形式而非姿态精度是主要矛盾。

航天器 B 的逐点加速度，``theta = 0``、45、75、85 度时 box-wing 加速度约
``3.952e-6``、``2.089e-6``、``3.954e-7``、``9.596e-8 m/s^2``，与 cannonball 差约
``5.320e-7``、``1.999e-6``、``3.126e-6``、``3.337e-6 m/s^2``，等效 Cr 约 1.733、
0.774、0.133、0.037。``theta = 45`` 度时离太阳方向分量约 ``1.119e-6 m/s^2``，
为沿太阳分量的 63.4%。轨迹差在 ``phi0 = 0`` 时，``theta = 0``、45、75 度约
846.4 km 与 2736.9 km、2907.1 km 与 10421.3 km、5766.1 km 与 24772.3 km。
``phi0 = 90`` 度时约 30.7 km 与 1123.2 km、101.5 km 与 4267.4 km、195.0 km 与
9481.3 km。十周期后 B 的差达到轨道尺度，线性微扰假设失效，这些数只作量级对照。

最优单 Cr 的定义是在姿态扫描点上把加速度模长折算成 cannonball 的 Cr，取等权
最小二乘常数，等效面积残差为 ``|Cr_i - Cr_fit| A_base``。航天器 A 在
``beta`` 从 -90 到 90 度扫描得 ``Cr = 0.855``，残差 RMS 5.92 m^2，最大 11.10 m^2，
相对 20 m^2 基线为 29.6% 与 55.5%。航天器 B 在 ``theta`` 从 0 到 90 度扫描得
``Cr = 0.902``，残差 RMS 59.6 m^2，最大 90.2 m^2，相对 100 m^2 为 59.6% 与
90.2%。调研记录的 B 最优 Cr 为 0.831，该值与同一记录给出的残差 RMS 60.1 m^2、
最大 90.3 m^2 不相容，本文按可复现残差的模长定义取 0.902。

误差与未建模项
--------------

光学系数是代表性假设，不是实测。Li 与 Ziebart 2020 表明反射率偏导约为镜面率
偏导的 10 倍，帆板面积大，光学系数不确定性可能主导误差预算。box-wing 不含
自遮挡与互反射，复杂构型可能高估力约 9%，与 cannonball 的差异同量级，换成
box-wing 不能宣称精度提高。脚本不输出力矩，因此不能替代 ``srp_torque`` 或
逐板压心。平面 HJB 不能表示离面力，box-wing 的离面分量在本算例中占沿太阳
分量的 8% 到 63%，生产化时必须在平面路径显式拒绝，不能静默投影。站保蒙特卡
洛的 ``_forces_py`` 只识别 ``srp`` 与 ``ecom_srp``，新增力类型若不加分支会被静默
跳过。轨迹差对 Sun 相位与轨道偏心率敏感，``phi0 = 0`` 与 90 度的一周期差可差
一个量级以上，预算应取任务实际 Sun 几何的最坏情况。

若后续生产化，姿态接口建议固定为标量在后的四元数 ``(qx, qy, qz, qw)``，表示
本体到惯性，采样表默认不外推，越界报错。帆板转角作为独立标量，与四元数一起
进入力元组。

退化到 cannonball 的路径
------------------------

调用方必须显式给出面积与 Cr，不从面元模型自动推导。球面材料可用
``Cr = 1 + 4 delta / 9``。平板只在法向入射时可用 ``Cr = 1 + rho + 2 delta / 3``，
单一 Cr 只能拟合一个姿态。仓库默认 ``Cr = 1.5`` 只能当经验参数。等价面质比
``Cr A / m`` 与 cannonball 的 ``a = P Cr A / m`` 是退化入口，脚本的
``cannonball_acceleration`` 与 ``fit_single_cr`` 给出这条路径。

复议触发条件与复跑命令
----------------------

满足以下任一条时复议生产纳入。出现具体地月任务，给出姿态时间线、帆板转角与
逐面 ``alpha``、``rho``、``delta``，且十周期或定轨精度要求超过 cannonball 的
能力。站保或定轨预算显示 cannonball 误差超过阈值，例如 NRHO 十周期位置差在
十 km 量级或等效速度增量超过预算。需要光压力矩或角动量管理，逐板压心比现有
``srp_offset_m`` 更有物理依据。调用方明确要求公开的姿态与面元接口。仓库新增
三维 HJB 或姿态耦合传播，接口可以共享。

复跑命令，不需要 Rust 扩展与 SPICE 内核：

    PYTHONPATH=$PWD .venv/bin/python scripts/research_box_wing_srp.py

脚本把逐点表、轨迹差表、最优单 Cr 残差表与 1 度敏感性表打印到标准输出。
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt
from scipy.integrate import solve_ivp

from e2m2e.data.constants import (
    DAYS_PER_JULIAN_YEAR,
    SECONDS_PER_DAY,
    SOLAR_PRESSURE_1AU,
    Datum,
)

__all__ = [
    "BoxWingSpacecraft",
    "CrFit",
    "FlatPlateSpacecraft",
    "MoonTwoBodyOrbit",
    "Plate",
    "PointwiseMetrics",
    "box_wing_force",
    "cannonball_acceleration",
    "convex_box_plates",
    "fit_single_cr",
    "plate_equivalent_cr",
    "plate_force",
    "pointwise_metrics",
    "projected_area",
    "projected_area_analytic",
    "spherical_cr",
    "spherical_cr_quadrature",
    "sun_direction",
    "trajectory_difference",
    "validate_optical_coefficients",
]

FloatArray = npt.NDArray[np.float64]

P1AU = SOLAR_PRESSURE_1AU
SUN_RATE_RAD_S = 2.0 * np.pi / (DAYS_PER_JULIAN_YEAR * SECONDS_PER_DAY)


def _as_vector(value: npt.ArrayLike, name: str) -> FloatArray:
    vector = np.asarray(value, dtype=float)
    if vector.shape != (3,):
        raise ValueError(f"{name} must have shape (3,), got {vector.shape}")
    return vector


def validate_optical_coefficients(
    alpha: float,
    rho: float,
    delta: float,
    *,
    tolerance: float = 1e-9,
) -> None:
    """校验 ``alpha + rho + delta = 1`` 且三者非负。"""
    for name, value in (("alpha", alpha), ("rho", rho), ("delta", delta)):
        if value < 0.0:
            raise ValueError(f"{name} must be non-negative, got {value}")
    total = alpha + rho + delta
    if abs(total - 1.0) > tolerance:
        raise ValueError(f"alpha + rho + delta must equal 1, got {total}")


def plate_force(
    area_m2: float,
    normal: npt.ArrayLike,
    sun_dir: npt.ArrayLike,
    alpha: float,
    rho: float,
    delta: float,
    *,
    pressure: float = P1AU,
    visible_factor: float = 1.0,
) -> FloatArray:
    """单块受照平板的太阳光压力，单位 N。

    ``sun_dir`` 为从面元指向太阳的单位向量，``normal`` 为受照面外法向。只有
    ``normal . sun_dir > 0`` 时受力，返回零矢量。光学系数必须满足
    ``alpha + rho + delta = 1``。
    """
    if area_m2 <= 0.0:
        raise ValueError("area_m2 must be positive")
    if not 0.0 <= visible_factor <= 1.0:
        raise ValueError("visible_factor must lie in [0, 1]")
    validate_optical_coefficients(alpha, rho, delta)
    n = _as_vector(normal, "normal")
    e_s = _as_vector(sun_dir, "sun_dir")
    n_norm = np.linalg.norm(n)
    e_norm = np.linalg.norm(e_s)
    if abs(n_norm - 1.0) > 1e-9 or abs(e_norm - 1.0) > 1e-9:
        raise ValueError("normal and sun_dir must be unit vectors")
    cosine = float(np.dot(n, e_s))
    if cosine <= 0.0:
        return np.zeros(3)
    bracket = (alpha + delta) * e_s + (2.0 * rho * cosine + 2.0 * delta / 3.0) * n
    return -visible_factor * pressure * area_m2 * cosine * bracket


def plate_equivalent_cr(
    theta_rad: float,
    alpha: float,
    rho: float,
    delta: float,
) -> float:
    """平板沿太阳方向的等效 ``Cr_plate(theta)``。"""
    validate_optical_coefficients(alpha, rho, delta)
    cosine = float(np.cos(theta_rad))
    if cosine <= 0.0:
        return 0.0
    return 1.0 - rho + 2.0 * rho * cosine * cosine + 2.0 * delta / 3.0 * cosine


def spherical_cr(delta: float) -> float:
    """球面 cannonball 的材料等效 ``Cr = 1 + 4 delta / 9``。"""
    if not 0.0 <= delta <= 1.0:
        raise ValueError("delta must lie in [0, 1]")
    return 1.0 + 4.0 * delta / 9.0


def spherical_cr_quadrature(
    delta: float,
    *,
    rho: float = 0.0,
    n_theta: int = 200,
    n_phi: int = 400,
    pressure: float = P1AU,
    radius_m: float = 1.0,
) -> float:
    """对受照半球直接积分平板力，数值复核球面 Cr。

    每个面元按外法向与太阳方向调用平板力公式，``alpha = 1 - rho - delta``，
    面积权重取 ``R^2 sin(theta) dtheta dphi``。返回
    ``F . s_light / (P pi R^2)``。
    """
    if radius_m <= 0.0:
        raise ValueError("radius_m must be positive")
    alpha = 1.0 - rho - delta
    validate_optical_coefficients(alpha, rho, delta)
    theta = (np.arange(n_theta) + 0.5) * (np.pi / 2.0) / n_theta
    phi = (np.arange(n_phi) + 0.5) * (2.0 * np.pi) / n_phi
    sin_theta = np.sin(theta)
    cos_theta = np.cos(theta)
    normals = np.stack(
        [
            np.outer(sin_theta, np.cos(phi)),
            np.outer(sin_theta, np.sin(phi)),
            np.tile(cos_theta[:, None], (1, n_phi)),
        ],
        axis=-1,
    )
    cosine = normals[..., 2]
    d_theta = (np.pi / 2.0) / n_theta
    d_phi = (2.0 * np.pi) / n_phi
    weights = radius_m**2 * sin_theta[:, None] * d_theta * d_phi
    e_s = np.array([0.0, 0.0, 1.0])
    bracket = (alpha + delta) * e_s + (2.0 * rho * cosine + 2.0 * delta / 3.0)[..., None] * normals
    force = np.sum(-pressure * cosine[..., None] * bracket * weights[..., None], axis=(0, 1))
    projected_area = np.pi * radius_m**2
    return float(np.dot(force, -e_s) / (pressure * projected_area))


@dataclass(frozen=True)
class Plate:
    """一块平板面元。

    Args:
        area_m2: 面积，单位 m^2。
        normal: 受照面外法向，单位向量。
        alpha: 吸收率。
        rho: 镜面反射率。
        delta: 漫反射率。
        visible_factor: 可见因子，0 到 1。
    """

    area_m2: float
    normal: tuple[float, float, float]
    alpha: float
    rho: float
    delta: float
    visible_factor: float = 1.0

    def __post_init__(self) -> None:
        if self.area_m2 <= 0.0:
            raise ValueError("area_m2 must be positive")
        if not 0.0 <= self.visible_factor <= 1.0:
            raise ValueError("visible_factor must lie in [0, 1]")
        validate_optical_coefficients(self.alpha, self.rho, self.delta)
        normal = _as_vector(self.normal, "normal")
        if abs(np.linalg.norm(normal) - 1.0) > 1e-9:
            raise ValueError("normal must be a unit vector")
        object.__setattr__(self, "normal", tuple(float(value) for value in normal))


def box_wing_force(
    plates: Sequence[Plate],
    sun_dir: npt.ArrayLike,
    *,
    pressure: float = P1AU,
) -> FloatArray:
    """按 N 板叠加计算面元组的总光压力，单位 N。"""
    e_s = _as_vector(sun_dir, "sun_dir")
    total = np.zeros(3)
    for plate in plates:
        total += plate_force(
            plate.area_m2,
            plate.normal,
            e_s,
            plate.alpha,
            plate.rho,
            plate.delta,
            pressure=pressure,
            visible_factor=plate.visible_factor,
        )
    return total


def projected_area(plates: Sequence[Plate], sun_dir: npt.ArrayLike) -> float:
    """面元组沿太阳方向的投影面积 ``sum A_i max(n_i . e_S, 0)``。"""
    e_s = _as_vector(sun_dir, "sun_dir")
    total = 0.0
    for plate in plates:
        total += plate.visible_factor * plate.area_m2 * max(float(np.dot(plate.normal, e_s)), 0.0)
    return total


def projected_area_analytic(size_m: Sequence[float], sun_dir: npt.ArrayLike) -> float:
    """长方体的解析投影面积 ``Ly Lz |ex| + Lx Lz |ey| + Lx Ly |ez|``。"""
    if len(size_m) != 3:
        raise ValueError("size_m must have three components")
    lx, ly, lz = (float(value) for value in size_m)
    if min(lx, ly, lz) <= 0.0:
        raise ValueError("box dimensions must be positive")
    e_s = _as_vector(sun_dir, "sun_dir")
    return float(ly * lz * abs(e_s[0]) + lx * lz * abs(e_s[1]) + lx * ly * abs(e_s[2]))


def convex_box_plates(
    size_m: Sequence[float],
    optics: tuple[float, float, float],
) -> list[Plate]:
    """长方体的 6 个外表面，光学系数统一。"""
    if len(size_m) != 3:
        raise ValueError("size_m must have three components")
    lx, ly, lz = (float(value) for value in size_m)
    if min(lx, ly, lz) <= 0.0:
        raise ValueError("box dimensions must be positive")
    return [
        Plate(ly * lz, (1.0, 0.0, 0.0), *optics),
        Plate(ly * lz, (-1.0, 0.0, 0.0), *optics),
        Plate(lx * lz, (0.0, 1.0, 0.0), *optics),
        Plate(lx * lz, (0.0, -1.0, 0.0), *optics),
        Plate(lx * ly, (0.0, 0.0, 1.0), *optics),
        Plate(lx * ly, (0.0, 0.0, -1.0), *optics),
    ]


def _orthonormal_body_axes(
    body_x: npt.ArrayLike,
    body_z: npt.ArrayLike,
) -> tuple[FloatArray, FloatArray, FloatArray]:
    x_axis = _as_vector(body_x, "body_x")
    x_axis = x_axis / np.linalg.norm(x_axis)
    z_hint = _as_vector(body_z, "body_z")
    z_axis = z_hint - np.dot(z_hint, x_axis) * x_axis
    z_norm = np.linalg.norm(z_axis)
    if z_norm < 1e-12:
        fallback = np.array([0.0, 1.0, 0.0])
        if abs(np.dot(fallback, x_axis)) > 0.9:
            fallback = np.array([1.0, 0.0, 0.0])
        z_axis = fallback - np.dot(fallback, x_axis) * x_axis
        z_norm = np.linalg.norm(z_axis)
    z_axis = z_axis / z_norm
    y_axis = np.cross(z_axis, x_axis)
    return x_axis, y_axis, z_axis


@dataclass(frozen=True)
class BoxWingSpacecraft:
    """本体 6 面加两块零厚度帆板的研究用 box-wing 几何。

    Args:
        mass_kg: 质量，单位 kg。
        body_size_m: 本体三边长，单位 m。
        body_optics: 本体 ``(alpha, rho, delta)``。
        panel_area_m2: 单块帆板面积，单位 m^2。
        panel_count: 帆板数量。
        panel_front_optics: 帆板正面 ``(alpha, rho, delta)``。
        panel_back_optics: 帆板背面 ``(alpha, rho, delta)``。
    """

    mass_kg: float
    body_size_m: tuple[float, float, float]
    body_optics: tuple[float, float, float]
    panel_area_m2: float = 8.0
    panel_count: int = 2
    panel_front_optics: tuple[float, float, float] = (0.8, 0.1, 0.1)
    panel_back_optics: tuple[float, float, float] = (0.3, 0.1, 0.6)

    def __post_init__(self) -> None:
        if self.mass_kg <= 0.0:
            raise ValueError("mass_kg must be positive")
        if self.panel_count < 0:
            raise ValueError("panel_count must be non-negative")
        if self.panel_count > 0 and self.panel_area_m2 <= 0.0:
            raise ValueError("panel_area_m2 must be positive when panels are present")
        validate_optical_coefficients(*self.body_optics)
        validate_optical_coefficients(*self.panel_front_optics)
        validate_optical_coefficients(*self.panel_back_optics)

    def plates(
        self,
        body_x: npt.ArrayLike,
        panel_angle_rad: float,
        body_z: npt.ArrayLike = (0.0, 0.0, 1.0),
    ) -> list[Plate]:
        """按本体姿态与帆板转角生成 6 个本体面加正反帆板面。"""
        x_axis, y_axis, z_axis = _orthonormal_body_axes(body_x, body_z)
        lx, ly, lz = self.body_size_m
        body = [
            Plate(ly * lz, tuple(x_axis), *self.body_optics),
            Plate(ly * lz, tuple(-x_axis), *self.body_optics),
            Plate(lx * lz, tuple(y_axis), *self.body_optics),
            Plate(lx * lz, tuple(-y_axis), *self.body_optics),
            Plate(lx * ly, tuple(z_axis), *self.body_optics),
            Plate(lx * ly, tuple(-z_axis), *self.body_optics),
        ]
        panel_normal = np.cos(panel_angle_rad) * x_axis + np.sin(panel_angle_rad) * z_axis
        panels: list[Plate] = []
        for _ in range(self.panel_count):
            panels.append(Plate(self.panel_area_m2, tuple(panel_normal), *self.panel_front_optics))
            panels.append(Plate(self.panel_area_m2, tuple(-panel_normal), *self.panel_back_optics))
        return body + panels

    def force(
        self,
        sun_dir: npt.ArrayLike,
        body_x: npt.ArrayLike,
        panel_angle_rad: float,
        body_z: npt.ArrayLike = (0.0, 0.0, 1.0),
        *,
        pressure: float = P1AU,
    ) -> FloatArray:
        """总光压力，单位 N。"""
        return box_wing_force(
            self.plates(body_x, panel_angle_rad, body_z),
            sun_dir,
            pressure=pressure,
        )


@dataclass(frozen=True)
class FlatPlateSpacecraft:
    """单块平板航天器。"""

    mass_kg: float
    area_m2: float
    optics: tuple[float, float, float]

    def __post_init__(self) -> None:
        if self.mass_kg <= 0.0:
            raise ValueError("mass_kg must be positive")
        if self.area_m2 <= 0.0:
            raise ValueError("area_m2 must be positive")
        validate_optical_coefficients(*self.optics)

    def plate(
        self,
        sun_dir: npt.ArrayLike,
        angle_rad: float,
        body_z: npt.ArrayLike = (0.0, 0.0, 1.0),
    ) -> Plate:
        """法向随太阳转动并保持偏角 ``angle_rad`` 的平板。"""
        e_s = _as_vector(sun_dir, "sun_dir")
        e_s = e_s / np.linalg.norm(e_s)
        z_hint = _as_vector(body_z, "body_z")
        z_axis = z_hint - np.dot(z_hint, e_s) * e_s
        z_norm = np.linalg.norm(z_axis)
        if z_norm < 1e-12:
            fallback = np.array([1.0, 0.0, 0.0])
            if abs(np.dot(fallback, e_s)) > 0.9:
                fallback = np.array([0.0, 1.0, 0.0])
            z_axis = fallback - np.dot(fallback, e_s) * e_s
            z_norm = np.linalg.norm(z_axis)
        z_axis = z_axis / z_norm
        normal = np.cos(angle_rad) * e_s + np.sin(angle_rad) * z_axis
        return Plate(self.area_m2, tuple(normal), *self.optics)

    def force(
        self,
        sun_dir: npt.ArrayLike,
        angle_rad: float,
        *,
        pressure: float = P1AU,
    ) -> FloatArray:
        """总光压力，单位 N。"""
        return box_wing_force([self.plate(sun_dir, angle_rad)], sun_dir, pressure=pressure)


def sun_direction(
    time_s: float,
    phase0_rad: float,
    *,
    rate_rad_s: float = SUN_RATE_RAD_S,
) -> FloatArray:
    """轨道面内旋转的太阳方向，``e_S`` 指向太阳。"""
    angle = phase0_rad + rate_rad_s * float(time_s)
    return np.array([np.cos(angle), np.sin(angle), 0.0])


def cannonball_acceleration(
    sun_dir: npt.ArrayLike,
    *,
    pressure: float = P1AU,
    cr: float = 1.5,
    area_m2: float,
    mass_kg: float,
) -> FloatArray:
    """cannonball 光压加速度，单位 km/s^2，指向远离太阳。"""
    e_s = _as_vector(sun_dir, "sun_dir")
    e_s = e_s / np.linalg.norm(e_s)
    return pressure * cr * area_m2 / mass_kg * (-e_s) / 1000.0


@dataclass(frozen=True)
class MoonTwoBodyOrbit:
    """月心二体 NRHO 型研究轨道。"""

    rp_km: float = 3500.0
    ra_km: float = 70000.0
    mu_km3_s2: float = Datum.DE440.moon_gm

    @property
    def semi_major_axis_km(self) -> float:
        return 0.5 * (self.rp_km + self.ra_km)

    @property
    def eccentricity(self) -> float:
        return (self.ra_km - self.rp_km) / (self.ra_km + self.rp_km)

    @property
    def period_s(self) -> float:
        return 2.0 * np.pi * np.sqrt(self.semi_major_axis_km**3 / self.mu_km3_s2)

    @property
    def periapsis_speed_km_s(self) -> float:
        return float(np.sqrt(self.mu_km3_s2 * (2.0 / self.rp_km - 1.0 / self.semi_major_axis_km)))

    def initial_state(self) -> FloatArray:
        """近月点状态，位置沿 +X，速度沿 +Y。"""
        return np.array([self.rp_km, 0.0, 0.0, 0.0, self.periapsis_speed_km_s, 0.0])


def _propagate_two_body_srp(
    orbit: MoonTwoBodyOrbit,
    srp_acceleration: Callable[[float], FloatArray],
    times_s: npt.ArrayLike,
    *,
    rtol: float = 1e-10,
    max_step_fraction: float = 1.0 / 300.0,
) -> FloatArray:
    evaluation_times = np.asarray(times_s, dtype=float)
    if evaluation_times.ndim != 1 or evaluation_times.size == 0:
        raise ValueError("times_s must be a non-empty 1-D array")
    if evaluation_times[0] <= 0.0:
        raise ValueError("times_s must be positive")

    def rhs(time: float, state: FloatArray) -> FloatArray:
        position = state[:3]
        radius = np.linalg.norm(position)
        gravity = -orbit.mu_km3_s2 * position / radius**3
        return np.concatenate([state[3:], gravity + srp_acceleration(time)])

    solution = solve_ivp(
        rhs,
        (0.0, float(evaluation_times[-1])),
        orbit.initial_state(),
        method="DOP853",
        t_eval=evaluation_times,
        rtol=rtol,
        atol=np.array([1e-8, 1e-8, 1e-8, 1e-11, 1e-11, 1e-11]),
        max_step=orbit.period_s * max_step_fraction,
    )
    if not solution.success:
        raise RuntimeError(f"trajectory integration failed: {solution.message}")
    return np.asarray(solution.y[:3].T, dtype=float)


def trajectory_difference(
    orbit: MoonTwoBodyOrbit,
    box_acceleration: Callable[[float], FloatArray],
    cannonball: Callable[[float], FloatArray],
    periods: Sequence[float],
) -> FloatArray:
    """同一初值下两条光压轨迹在各周期末的位置差，单位 km。"""
    times = np.asarray(periods, dtype=float) * orbit.period_s
    box_positions = _propagate_two_body_srp(orbit, box_acceleration, times)
    cannonball_positions = _propagate_two_body_srp(orbit, cannonball, times)
    return np.linalg.norm(box_positions - cannonball_positions, axis=1)


@dataclass(frozen=True)
class PointwiseMetrics:
    """逐点加速度对照，单位 m/s^2。"""

    box_wing_acceleration_m_s2: float
    difference_acceleration_m_s2: float
    equivalent_cr: float
    off_sun_acceleration_m_s2: float


def pointwise_metrics(
    force_n: npt.ArrayLike,
    sun_dir: npt.ArrayLike,
    *,
    mass_kg: float,
    pressure: float = P1AU,
    cannonball_area_m2: float,
    cannonball_cr: float = 1.5,
) -> PointwiseMetrics:
    """把面元总力折算成加速度、与 cannonball 的差、等效 Cr 与离太阳分量。"""
    force = _as_vector(force_n, "force_n")
    e_s = _as_vector(sun_dir, "sun_dir")
    e_s = e_s / np.linalg.norm(e_s)
    s_light = -e_s
    box_acceleration = force / mass_kg
    cannonball_acceleration_value = (
        pressure * cannonball_cr * cannonball_area_m2 / mass_kg * s_light
    )
    along = float(np.dot(box_acceleration, s_light))
    off_sun = box_acceleration - along * s_light
    return PointwiseMetrics(
        box_wing_acceleration_m_s2=float(np.linalg.norm(box_acceleration)),
        difference_acceleration_m_s2=float(
            np.linalg.norm(box_acceleration - cannonball_acceleration_value)
        ),
        # 固定基准面积的 cannonball 等效，不除 cos(theta)。
        equivalent_cr=along / (pressure * cannonball_area_m2 / mass_kg),
        off_sun_acceleration_m_s2=float(np.linalg.norm(off_sun)),
    )


@dataclass(frozen=True)
class CrFit:
    """最优单 Cr 拟合结果。"""

    cr: float
    residual_rms_m2: float
    residual_max_m2: float
    relative_rms: float
    relative_max: float


def fit_single_cr(samples: npt.ArrayLike, base_area_m2: float) -> CrFit:
    """对等效 Cr 样本做等权最小二乘常数拟合。

    残差按等效面积 ``|Cr_i - Cr_fit| A_base`` 统计。
    """
    values = np.asarray(samples, dtype=float)
    if values.ndim != 1 or values.size == 0:
        raise ValueError("samples must be a non-empty 1-D array")
    if base_area_m2 <= 0.0:
        raise ValueError("base_area_m2 must be positive")
    cr = float(np.mean(values))
    residuals = np.abs(values - cr) * base_area_m2
    rms = float(np.sqrt(np.mean(residuals**2)))
    maximum = float(np.max(residuals))
    return CrFit(
        cr=cr,
        residual_rms_m2=rms,
        residual_max_m2=maximum,
        relative_rms=rms / base_area_m2,
        relative_max=maximum / base_area_m2,
    )


def _spacecraft_a() -> BoxWingSpacecraft:
    return BoxWingSpacecraft(
        mass_kg=1000.0,
        body_size_m=(2.0, 2.0, 2.0),
        body_optics=(0.3, 0.1, 0.6),
        panel_area_m2=8.0,
        panel_count=2,
        panel_front_optics=(0.8, 0.1, 0.1),
        panel_back_optics=(0.3, 0.1, 0.6),
    )


def _spacecraft_b() -> FlatPlateSpacecraft:
    return FlatPlateSpacecraft(
        mass_kg=200.0,
        area_m2=100.0,
        optics=(0.2, 0.6, 0.2),
    )


def _print_header(title: str) -> None:
    print()
    print(title)
    print("-" * len(title))


def _print_a_pointwise(spacecraft: BoxWingSpacecraft) -> None:
    _print_header("航天器 A 逐点加速度（太阳沿本体 +X）")
    print("beta_deg  a_bw_m_s2    delta_a_m_s2  cr_eq    off_sun_m_s2")
    e_s = np.array([1.0, 0.0, 0.0])
    for beta_deg in (0.0, 45.0, 90.0):
        beta = np.radians(beta_deg)
        force = spacecraft.force(e_s, e_s, beta)
        metrics = pointwise_metrics(
            force,
            e_s,
            mass_kg=spacecraft.mass_kg,
            cannonball_area_m2=20.0,
            cannonball_cr=1.5,
        )
        print(
            f"{beta_deg:8.1f}  {metrics.box_wing_acceleration_m_s2:.4e}  "
            f"{metrics.difference_acceleration_m_s2:.4e}  "
            f"{metrics.equivalent_cr:.4f}  {metrics.off_sun_acceleration_m_s2:.4e}"
        )


def _print_a_sun_scan(spacecraft: BoxWingSpacecraft) -> None:
    _print_header("航天器 A 逐点加速度（帆板 beta = 0，太阳离开本体 +X）")
    print("psi_deg   a_bw_m_s2    delta_a_m_s2  cr_eq    off_sun_m_s2")
    body_x = np.array([1.0, 0.0, 0.0])
    for psi_deg in (0.0, 30.0, 45.0, 60.0, 90.0):
        psi = np.radians(psi_deg)
        e_s = np.array([np.cos(psi), 0.0, np.sin(psi)])
        force = spacecraft.force(e_s, body_x, 0.0)
        metrics = pointwise_metrics(
            force,
            e_s,
            mass_kg=spacecraft.mass_kg,
            cannonball_area_m2=20.0,
            cannonball_cr=1.5,
        )
        print(
            f"{psi_deg:8.1f}  {metrics.box_wing_acceleration_m_s2:.4e}  "
            f"{metrics.difference_acceleration_m_s2:.4e}  "
            f"{metrics.equivalent_cr:.4f}  {metrics.off_sun_acceleration_m_s2:.4e}"
        )


def _print_a_trajectory(spacecraft: BoxWingSpacecraft, orbit: MoonTwoBodyOrbit) -> None:
    _print_header("航天器 A 轨迹差（Cr = 1.5 cannonball，1T 与 10T）")
    print("phi0_deg  beta_deg  diff_1T_km  diff_10T_km")
    for phi0_deg in (0.0, 90.0):
        phi0 = np.radians(phi0_deg)
        for beta_deg in (0.0, 45.0, 90.0):

            def box_acceleration(
                time: float,
                beta: float = np.radians(beta_deg),
                phase0: float = phi0,
            ) -> FloatArray:
                e_s = sun_direction(time, phase0)
                return spacecraft.force(e_s, e_s, beta) / spacecraft.mass_kg / 1000.0

            def cannonball(time: float, phase0: float = phi0) -> FloatArray:
                return cannonball_acceleration(
                    sun_direction(time, phase0),
                    cr=1.5,
                    area_m2=20.0,
                    mass_kg=spacecraft.mass_kg,
                )

            differences = trajectory_difference(
                orbit,
                box_acceleration,
                cannonball,
                periods=(1.0, 10.0),
            )
            print(f"{phi0_deg:8.1f}  {beta_deg:8.1f}  {differences[0]:.3f}  {differences[1]:.3f}")


def _print_a_fitted_trajectory(
    spacecraft: BoxWingSpacecraft,
    orbit: MoonTwoBodyOrbit,
) -> None:
    _print_header("航天器 A 轨迹差（cannonball 用 beta = 0 等效 Cr = 1.233）")
    print("phi0_deg  beta_deg  diff_1T_km  diff_10T_km")
    phi0 = 0.0
    for beta_deg in (0.0, 45.0, 90.0):

        def box_acceleration(time: float, beta: float = np.radians(beta_deg)) -> FloatArray:
            e_s = sun_direction(time, phi0)
            return spacecraft.force(e_s, e_s, beta) / spacecraft.mass_kg / 1000.0

        def fitted_cannonball(time: float) -> FloatArray:
            return cannonball_acceleration(
                sun_direction(time, phi0),
                cr=1.233,
                area_m2=20.0,
                mass_kg=spacecraft.mass_kg,
            )

        differences = trajectory_difference(
            orbit,
            box_acceleration,
            fitted_cannonball,
            periods=(1.0, 10.0),
        )
        print(
            f"{np.degrees(phi0):8.1f}  {beta_deg:8.1f}  {differences[0]:.3f}  {differences[1]:.3f}"
        )


def _print_a_attitude_sensitivity(
    spacecraft: BoxWingSpacecraft,
    orbit: MoonTwoBodyOrbit,
) -> None:
    _print_header("航天器 A 姿态敏感性（beta = 45 度附近，phi0 = 0）")
    print("beta_deg  diff_vs_cb_1T_km  diff_vs_cb_10T_km")
    phi0 = 0.0

    def make_box(beta_deg: float):
        def box_acceleration(time: float) -> FloatArray:
            e_s = sun_direction(time, phi0)
            return spacecraft.force(e_s, e_s, np.radians(beta_deg)) / spacecraft.mass_kg / 1000.0

        return box_acceleration

    def cannonball(time: float) -> FloatArray:
        return cannonball_acceleration(
            sun_direction(time, phi0),
            cr=1.5,
            area_m2=20.0,
            mass_kg=spacecraft.mass_kg,
        )

    boxes = {beta: make_box(beta) for beta in (44.0, 45.0, 46.0)}
    for beta_deg in (44.0, 45.0, 46.0):
        differences = trajectory_difference(
            orbit,
            boxes[beta_deg],
            cannonball,
            periods=(1.0, 10.0),
        )
        print(f"{beta_deg:8.1f}  {differences[0]:.3f}  {differences[1]:.3f}")
    print("相邻角度 box-wing 之间的直接差")
    print("pair  diff_1T_km  diff_10T_km")
    for lower, upper in ((44.0, 45.0), (45.0, 46.0)):
        differences = trajectory_difference(
            orbit,
            boxes[upper],
            boxes[lower],
            periods=(1.0, 10.0),
        )
        print(f"{lower:.0f}-{upper:.0f}  {differences[0]:.3f}  {differences[1]:.3f}")


def _print_b_pointwise(spacecraft: FlatPlateSpacecraft) -> None:
    _print_header("航天器 B 逐点加速度")
    print("theta_deg  a_bw_m_s2    delta_a_m_s2  cr_eq    off_sun_m_s2")
    e_s = np.array([1.0, 0.0, 0.0])
    for theta_deg in (0.0, 45.0, 75.0, 85.0):
        theta = np.radians(theta_deg)
        force = spacecraft.force(e_s, theta)
        metrics = pointwise_metrics(
            force,
            e_s,
            mass_kg=spacecraft.mass_kg,
            cannonball_area_m2=100.0,
            cannonball_cr=1.5,
        )
        print(
            f"{theta_deg:9.1f}  {metrics.box_wing_acceleration_m_s2:.4e}  "
            f"{metrics.difference_acceleration_m_s2:.4e}  "
            f"{metrics.equivalent_cr:.4f}  {metrics.off_sun_acceleration_m_s2:.4e}"
        )


def _print_b_trajectory(spacecraft: FlatPlateSpacecraft, orbit: MoonTwoBodyOrbit) -> None:
    _print_header("航天器 B 轨迹差（Cr = 1.5 cannonball，1T 与 10T）")
    print("phi0_deg  theta_deg  diff_1T_km  diff_10T_km")
    for phi0_deg in (0.0, 90.0):
        phi0 = np.radians(phi0_deg)
        for theta_deg in (0.0, 45.0, 75.0):

            def box_acceleration(
                time: float,
                theta: float = np.radians(theta_deg),
                phase0: float = phi0,
            ) -> FloatArray:
                e_s = sun_direction(time, phase0)
                return spacecraft.force(e_s, theta) / spacecraft.mass_kg / 1000.0

            def cannonball(time: float, phase0: float = phi0) -> FloatArray:
                return cannonball_acceleration(
                    sun_direction(time, phase0),
                    cr=1.5,
                    area_m2=100.0,
                    mass_kg=spacecraft.mass_kg,
                )

            differences = trajectory_difference(
                orbit,
                box_acceleration,
                cannonball,
                periods=(1.0, 10.0),
            )
            print(f"{phi0_deg:8.1f}  {theta_deg:9.1f}  {differences[0]:.3f}  {differences[1]:.3f}")


def _a_cr_samples(spacecraft: BoxWingSpacecraft, count: int = 3601) -> FloatArray:
    half_step = 0.5 * np.pi / count
    betas = np.linspace(-0.5 * np.pi, 0.5 * np.pi, count, endpoint=False) + half_step
    e_s = np.array([1.0, 0.0, 0.0])
    samples = np.empty(count)
    reference = P1AU * 20.0 / spacecraft.mass_kg
    for index, beta in enumerate(betas):
        force = spacecraft.force(e_s, e_s, beta)
        samples[index] = np.linalg.norm(force) / spacecraft.mass_kg / reference
    return samples


def _b_cr_samples(spacecraft: FlatPlateSpacecraft, count: int = 3601) -> FloatArray:
    half_step = 0.5 * np.pi / count
    thetas = np.linspace(0.0, 0.5 * np.pi, count, endpoint=False) + half_step
    e_s = np.array([1.0, 0.0, 0.0])
    samples = np.empty(count)
    reference = P1AU * 100.0 / spacecraft.mass_kg
    for index, theta in enumerate(thetas):
        force = spacecraft.force(e_s, theta)
        samples[index] = np.linalg.norm(force) / spacecraft.mass_kg / reference
    return samples


def _print_cr_fits(
    spacecraft_a: BoxWingSpacecraft,
    spacecraft_b: FlatPlateSpacecraft,
) -> None:
    _print_header("最优单 Cr 残差（加速度模长，等权最小二乘）")
    print("case  cr_fit  rms_m2  max_m2  rms_ratio  max_ratio")
    fit_a = fit_single_cr(_a_cr_samples(spacecraft_a), 20.0)
    fit_b = fit_single_cr(_b_cr_samples(spacecraft_b), 100.0)
    print(
        f"A     {fit_a.cr:.4f}  {fit_a.residual_rms_m2:.2f}  "
        f"{fit_a.residual_max_m2:.2f}  {fit_a.relative_rms:.4f}  {fit_a.relative_max:.4f}"
    )
    print(
        f"B     {fit_b.cr:.4f}  {fit_b.residual_rms_m2:.2f}  "
        f"{fit_b.residual_max_m2:.2f}  {fit_b.relative_rms:.4f}  {fit_b.relative_max:.4f}"
    )


def main() -> None:
    """运行全部数值实验并打印 Markdown 风格文本表。"""
    orbit = MoonTwoBodyOrbit()
    spacecraft_a = _spacecraft_a()
    spacecraft_b = _spacecraft_b()
    print("P1AU =", P1AU, "N/m^2")
    print("Moon mu =", orbit.mu_km3_s2, "km^3/s^2")
    print("Orbit period =", orbit.period_s, "s =", orbit.period_s / SECONDS_PER_DAY, "d")
    _print_a_pointwise(spacecraft_a)
    _print_a_sun_scan(spacecraft_a)
    _print_a_trajectory(spacecraft_a, orbit)
    _print_a_fitted_trajectory(spacecraft_a, orbit)
    _print_a_attitude_sensitivity(spacecraft_a, orbit)
    _print_b_pointwise(spacecraft_b)
    _print_b_trajectory(spacecraft_b, orbit)
    _print_cr_fits(spacecraft_a, spacecraft_b)


if __name__ == "__main__":
    main()
