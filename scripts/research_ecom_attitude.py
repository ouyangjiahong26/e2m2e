"""ECOM 姿态模式研究变体（#958）。

模型说明
======

一、背景与本模块的内容
--------------

master 的 #982 已经把包内 ECOM 实现的幅角改为按状态计算的几何量
``u = atan2(r 点乘 b, r 点乘 d)``，Y 取轨道法向 ``normalize(r 叉乘 v)``，
B 取 ``D 叉乘 Y`` 且不归一化，Rust 扩展 ABI 升到 41。包内 ECOM 实现不接收
姿态输入，因此它的 Y 是轨道法向，不表示实际太阳帆板轴。

本模块在研究脚本内实现姿态模式，不修改 ``e2m2e/`` 下的包内实现，也不新增
公开 API。研究变体给出帆板轴 Y 与对应的 D、Y、B 时间线，覆盖太阳指向、
LVLH、自旋三类确定性姿态。u 沿用包内 ECOM 实现的几何定义，所以三类姿态与
production 模式共用同一组 dyb 周期项相位，差别只在帆板轴 Y 与 B。

加速度公式沿用包内 ECOM 实现的 9 系数 DYB 参数化：

    a = a0 [ (1 + dyb1 cos u + dyb2 sin u + dyb3 cos 2u + dyb4 sin 2u) D
             + (dyb5 cos u + dyb6 sin u) Y
             + (dyb7 + dyb8 cos u) B ]

    a0 = flux * P_1AU * (AU / r_sun)^2 * dyb0

其中 a0 的单位是 m/s^2，dyb0 的单位是 m^2/kg，r_sun 是航天器到太阳的距离。

二、坐标约定
------------

- D 是太阳到航天器的单位向量，即 unit(sc_pos - sun_pos)。它同时是光压
  加速度的物理方向，背离太阳。多数 DFH 文献把 D 写成航天器到太阳的单位
  向量并在 D0 上带负号，本模块取仓库符号。
- Y 是帆板轴。production 模式取轨道法向，三类研究姿态模式取各自的帆板轴。
- B 等于 D 叉乘 Y。包内 ECOM 实现不归一化 B，模长为 D 与 Y 夹角的正弦。

三、幅角 u 的定义
-------------------

包内 ECOM 实现的 u 取

    u = atan2(r 点乘 b, r 点乘 d)

r 是传播原点到航天器的位置，d 与 b 是 D 与 B 向量。B 为零时 u 取 0，加速度
保持有限。u 是 D 的面内投影到 r 的有符号夹角，覆盖负 pi 到 pi。由于 D 背离
太阳，u 在航天器位于轨道面内的太阳投影方向时取 pi，在相反方向取 0，即
u 等于 pi 为当地正午，u 等于 0 为当地午夜。u 只由轨道几何与太阳方向决定，
姿态模式不改变 u。

与 DFH 原文的差异：

- DFH 的 ECOM1 把 u 取为相对升交点的纬度幅角，ECOM2 才用相对太阳投影的
  差值。包内 ECOM 实现与外部系数的相位零点需要按 D 的符号与 u 的零点单独核对。
- 文献中的周期项布局与仓库的 9 系数布局不同。仓库是 1 个常数项加 4 个 D
  项、2 个 Y 项、2 个 B 项。经典 ECOM1 是每个方向 3 项，ECOM2 是 D 方向
  偶数阶、B 方向奇数阶。
- D 与 Y 的符号在不同文献中不一致。本模块固定为仓库与包内 ECOM 实现的约定。

四、确定性姿态模式
----------------

每个姿态模式只改变帆板轴 Y。D 与 u 取包内 ECOM 实现的结果，B 由 D 叉乘 Y
闭合。姿态模式先把候选轴对 D 做正交化，正交化后模长不足阈值时按各自的固定
顺序改用备用轴，保证确定性。

1. production：复刻 ABI 41 包内 ECOM 实现的帧。Y 取轨道法向 unit(r 叉乘 v)，
   B 取 D 叉乘 Y 且不归一化，用于数值比对。
2. 太阳指向（sun_pointing）：星体太阳轴指向太阳，帆板轴取轨道法向在
   垂直于太阳方向平面内的投影。这是常见的偏航导引太阳指向姿态。候选轴
   退化时依次改用惯性 x、y、z 轴。
3. 局部轨道系（lvlh）：星体轴与局部轨道系对齐，帆板轴取沿迹轴，再对
   D 正交化。局部轨道系取 R 等于 unit(r)，N 等于 unit(r 叉乘 v)，T 等于
   N 叉乘 R。候选轴退化时先改用轨道径向 R，再改用轨道法向 N，最后按 x、y、z
   的顺序改用惯性轴。
4. 自旋（spin）：帆板轴绕固定自旋轴 k 按给定相位旋转，再对 D 正交化。
   自旋轴缺省取轨道法向，相位由调用方显式给出，因此时间线确定。候选轴
   退化时依次改用惯性 x、y、z 轴。

五、与包内 ECOM 实现的数值比对
----------------------

数值比对直接调用 ABI 41 的 ``ecom_acceleration``，传入同一时刻的位置、速度与
dyb 系数。研究脚本的 production 模式按同样的 D、Y、B 与 u 计算 Python 参考
加速度。逐项与整组 dyb 的残差应小于 1e-12 m/s^2。Python 参考公式的 B 项
使用未归一化的 B，与包内 ECOM 实现一致。

运行方式（在仓库根执行，先 make dev 构建 Rust 扩展）：

    PYTHONPATH=$PWD .venv/bin/python scripts/research_ecom_attitude.py

可选参数 ``--output PATH`` 把 D、Y、B、u 与加速度时间线写成 Markdown。
"""

from __future__ import annotations

import argparse
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import numpy as np
import numpy.typing as npt

from e2m2e.data.constants import AU_KM, KM_TO_M, SOLAR_PRESSURE_1AU, Datum

FloatArray = npt.NDArray[np.float64]
ProfileName = Literal["production", "sun_pointing", "lvlh", "spin"]

#: 演示圆轨道使用的地球 GM（km^3/s^2），取仓库 WGS84 基准。
EARTH_MU_KM3_S2 = Datum.WGS84.earth_gm

#: 位置、速度与轴投影的退化阈值，与 Rust 帧构造保持一致。
FRAME_TOL = 1e-12
#: Rust ECOM 中 D 与 r 平行时判定退化的阈值。
AXIS_TOL = 1e-10

_INERTIAL_AXES: tuple[FloatArray, ...] = (
    np.array([1.0, 0.0, 0.0], dtype=np.float64),
    np.array([0.0, 1.0, 0.0], dtype=np.float64),
    np.array([0.0, 0.0, 1.0], dtype=np.float64),
)

#: dyb 下标对应的分量轴。0 是整体幅值，其余按 Rust 公式分组。
_DYB_AXES: tuple[str, ...] = ("D", "D", "D", "D", "D", "Y", "Y", "B", "B")


def _as_vector(value: npt.ArrayLike, *, name: str) -> FloatArray:
    """把输入转换成形状 (3,) 的 float64 向量。"""
    array = np.asarray(value, dtype=np.float64)
    if array.shape != (3,):
        raise ValueError(f"{name} 必须是长度 3 的向量，实际形状为 {array.shape}")
    return array


def _norm(value: npt.ArrayLike) -> float:
    """返回向量的欧氏长度。"""
    return float(np.linalg.norm(np.asarray(value, dtype=np.float64)))


def _unit(value: npt.ArrayLike, *, name: str) -> FloatArray:
    """归一化向量，零向量或非有限值时报错。"""
    array = np.asarray(value, dtype=np.float64)
    length = float(np.linalg.norm(array))
    if not math.isfinite(length) or length <= 0.0:
        raise ValueError(f"{name} 必须是有限非零向量")
    return array / length


def _cross(left: npt.ArrayLike, right: npt.ArrayLike) -> FloatArray:
    """三维叉乘，返回 float64 数组。"""
    return np.cross(np.asarray(left, dtype=np.float64), np.asarray(right, dtype=np.float64))


def _orbit_normal(sc_pos: FloatArray, sc_vel: FloatArray) -> FloatArray:
    """返回轨道法向单位向量。"""
    angular_momentum = _cross(sc_pos, sc_vel)
    momentum_norm = _norm(angular_momentum)
    if momentum_norm < FRAME_TOL:
        raise ValueError("轨道角动量退化，无法构造局部轨道系")
    return angular_momentum / momentum_norm


def _lvlh_axes(sc_pos: FloatArray, sc_vel: FloatArray) -> tuple[FloatArray, FloatArray, FloatArray]:
    """返回局部轨道系的径向、沿迹、法向单位轴 (R, T, N)。"""
    r_hat = _unit(sc_pos, name="sc_pos")
    n_hat = _orbit_normal(sc_pos, sc_vel)
    t_hat = _unit(_cross(n_hat, r_hat), name="沿迹轴")
    return r_hat, t_hat, n_hat


def _project_perpendicular(vector: FloatArray, axis: FloatArray) -> FloatArray:
    """把向量投影到与 axis 垂直的平面。"""
    return vector - float(np.dot(vector, axis)) * axis


def _orthogonalized_axis(
    candidate: FloatArray,
    axis: FloatArray,
    fallbacks: tuple[FloatArray, ...],
    *,
    label: str,
) -> FloatArray:
    """取 candidate 对 axis 正交化后的单位轴，退化时按顺序改用 fallbacks 里的轴。"""
    for item in (candidate, *fallbacks):
        projected = _project_perpendicular(item, axis)
        length = _norm(projected)
        if length > AXIS_TOL:
            return projected / length
    raise ValueError(f"{label} 的所有候选轴都与参考轴平行，无法正交化")


def _spin_basis(spin_axis: FloatArray) -> tuple[FloatArray, FloatArray]:
    """为自旋轴构造一对确定性正交基。"""
    axis = _unit(spin_axis, name="spin_axis")
    reference = min(_INERTIAL_AXES, key=lambda item: abs(float(np.dot(item, axis))))
    e1 = _unit(_project_perpendicular(reference, axis), name="自旋基向量")
    e2 = _unit(_cross(axis, e1), name="自旋基向量")
    return e1, e2


def production_frame(
    sc_pos: npt.ArrayLike,
    sc_vel: npt.ArrayLike,
    sun_pos: npt.ArrayLike,
) -> tuple[FloatArray, FloatArray, FloatArray, float, float]:
    """复刻 ABI 41 包内 ECOM 实现的 D、Y、B 与几何角 u。

    D 为太阳到航天器的单位向量。Y 取轨道法向 unit(r 叉乘 v)。角动量退化
    时依次改用 z 轴与 x 轴构造。B 等于 D 叉乘 Y，不归一化。u 取
    ``atan2(r 点乘 b, r 点乘 d)``，B 退化时取 0。

    Args:
        sc_pos: 航天器位置（km）。
        sc_vel: 航天器速度（km/s）。
        sun_pos: 太阳位置（km）。

    Returns:
        (D, Y, B, u, r_sun_km)。D 与 Y 是单位向量，B 的模长为 D 与 Y 夹角
        的正弦。
    """
    position = _as_vector(sc_pos, name="sc_pos")
    velocity = _as_vector(sc_vel, name="sc_vel")
    sun = _as_vector(sun_pos, name="sun_pos")
    sun_to_sc = position - sun
    distance = _norm(sun_to_sc)
    if distance == 0.0:
        raise ValueError("航天器与太阳位置重合，D 无定义")
    d_hat = sun_to_sc / distance

    y_raw = _cross(position, velocity)
    y_norm = _norm(y_raw)
    y_scale = _norm(position) * _norm(velocity)
    if y_scale > 0.0 and y_norm > FRAME_TOL * y_scale:
        y_hat = y_raw / y_norm
    else:
        z_axis = np.array([0.0, 0.0, 1.0], dtype=np.float64)
        y_from_z = _cross(z_axis, d_hat)
        y_from_z_norm = _norm(y_from_z)
        if y_from_z_norm > AXIS_TOL:
            y_hat = y_from_z / y_from_z_norm
        else:
            x_axis = np.array([1.0, 0.0, 0.0], dtype=np.float64)
            y_from_x = _cross(x_axis, d_hat)
            y_hat = y_from_x / _norm(y_from_x)

    b_vec = _cross(d_hat, y_hat)
    b_norm = _norm(b_vec)
    if b_norm > AXIS_TOL:
        u = math.atan2(float(np.dot(position, b_vec)), float(np.dot(position, d_hat)))
    else:
        u = 0.0
    return d_hat, y_hat, b_vec, u, distance


@dataclass(frozen=True)
class EcomAttitudeFrame:
    """某一时刻的 ECOM 姿态帧与幅角 u。

    Attributes:
        profile: 姿态模式名称。
        d: D 轴单位向量。
        y: Y 轴单位向量。
        b: B 轴。production 模式不归一化，姿态模式的 B 为单位向量。
        u: 包内 ECOM 实现的几何角（rad）。
        r_sun_km: 航天器到太阳的距离（km）。
    """

    profile: str
    d: FloatArray
    y: FloatArray
    b: FloatArray
    u: float
    r_sun_km: float


def build_frame(
    profile: ProfileName,
    sc_pos: npt.ArrayLike,
    sc_vel: npt.ArrayLike,
    sun_pos: npt.ArrayLike,
    *,
    u_override: float | None = None,
    spin_axis: npt.ArrayLike | None = None,
    spin_phase: float = 0.0,
) -> EcomAttitudeFrame:
    """按姿态模式构造某一时刻的 ECOM 帧。

    D 与 u 取 production 模式的结果，姿态模式只替换帆板轴 Y 与 B。

    Args:
        profile: 姿态模式名称，取 production、sun_pointing、lvlh、spin。
        sc_pos: 航天器位置（km）。
        sc_vel: 航天器速度（km/s）。
        sun_pos: 太阳位置（km）。
        u_override: 非 None 时覆盖包内 ECOM 实现的几何角，供公式测试使用。
        spin_axis: 自旋轴，缺省取轨道法向。
        spin_phase: 自旋相位（rad）。

    Returns:
        该时刻的姿态帧。

    Raises:
        ValueError: 姿态模式未知，或所需几何量退化。
    """
    position = _as_vector(sc_pos, name="sc_pos")
    velocity = _as_vector(sc_vel, name="sc_vel")
    d_hat, y_hat, b_hat, u, r_sun_km = production_frame(position, velocity, sun_pos)

    if profile == "production":
        pass
    elif profile == "sun_pointing":
        n_hat = _orbit_normal(position, velocity)
        y_hat = _orthogonalized_axis(n_hat, d_hat, _INERTIAL_AXES, label="太阳指向模式 Y 轴")
        b_hat = _cross(d_hat, y_hat)
    elif profile == "lvlh":
        r_hat, t_hat, n_hat = _lvlh_axes(position, velocity)
        y_hat = _orthogonalized_axis(
            t_hat, d_hat, (r_hat, n_hat, *_INERTIAL_AXES), label="局部轨道系模式 Y 轴"
        )
        b_hat = _cross(d_hat, y_hat)
    elif profile == "spin":
        axis = (
            _orbit_normal(position, velocity)
            if spin_axis is None
            else _unit(_as_vector(spin_axis, name="spin_axis"), name="spin_axis")
        )
        e1, e2 = _spin_basis(axis)
        y_raw = math.cos(spin_phase) * e1 + math.sin(spin_phase) * e2
        y_hat = _orthogonalized_axis(y_raw, d_hat, _INERTIAL_AXES, label="自旋模式 Y 轴")
        b_hat = _cross(d_hat, y_hat)
    else:
        raise ValueError(f"未知姿态模式 {profile!r}")

    if u_override is not None:
        u = float(u_override)
    return EcomAttitudeFrame(
        profile=profile,
        d=d_hat,
        y=y_hat,
        b=b_hat,
        u=u,
        r_sun_km=r_sun_km,
    )


def dyb_term_axis(index: int) -> str:
    """返回 dyb 分量对应的轴名称。"""
    if index < 0 or index > 8:
        raise ValueError(f"dyb 下标必须在 0 到 8 之间，实际为 {index}")
    return _DYB_AXES[index]


def dyb_term_factor(index: int, u: float) -> float:
    """返回 dyb 分量在幅角 u 处的三角函数因子。

    下标 0 是整体幅值，因子记作 1。其余下标按 Rust ECOM 布局取值。
    """
    if index < 0 or index > 8:
        raise ValueError(f"dyb 下标必须在 0 到 8 之间，实际为 {index}")
    if index == 0:
        return 1.0
    if index in (1, 5, 8):
        return math.cos(u)
    if index in (2, 6):
        return math.sin(u)
    if index == 3:
        return math.cos(2.0 * u)
    if index == 4:
        return math.sin(2.0 * u)
    return 1.0


def ecom_acceleration_si(
    dyb: npt.ArrayLike,
    frame: EcomAttitudeFrame,
    *,
    flux: float = 1.0,
) -> FloatArray:
    """按研究变体计算 ECOM 光压加速度，单位 m/s^2。

    Args:
        dyb: 长度 9 的 DYB 系数。
        frame: 姿态帧与幅角 u。
        flux: 阴影光照份额，全光照为 1。

    Returns:
        惯性系加速度（m/s^2），形状 (3,)。

    Raises:
        ValueError: dyb 长度不是 9，或太阳距离非正。
    """
    coefficients = np.asarray(dyb, dtype=np.float64)
    if coefficients.shape != (9,):
        raise ValueError(f"dyb 必须是长度 9 的序列，实际形状为 {coefficients.shape}")
    if frame.r_sun_km <= 0.0:
        raise ValueError("航天器到太阳的距离必须为正")
    pressure = flux * SOLAR_PRESSURE_1AU * (AU_KM / frame.r_sun_km) ** 2
    a0 = pressure * float(coefficients[0])
    u = frame.u
    d_comp = (
        1.0
        + coefficients[1] * math.cos(u)
        + coefficients[2] * math.sin(u)
        + coefficients[3] * math.cos(2.0 * u)
        + coefficients[4] * math.sin(2.0 * u)
    )
    y_comp = coefficients[5] * math.cos(u) + coefficients[6] * math.sin(u)
    b_comp = coefficients[7] + coefficients[8] * math.cos(u)
    return a0 * (d_comp * frame.d + y_comp * frame.y + b_comp * frame.b)


def dyb_term_acceleration_si(
    index: int,
    frame: EcomAttitudeFrame,
    *,
    dyb0: float = 1.0,
    flux: float = 1.0,
) -> FloatArray:
    """返回单个 dyb 分量贡献的加速度，单位 m/s^2。

    整体幅值取 dyb0，分量 index 取 1，其余分量为零。下标 0 表示只保留
    幅值项。该函数用于逐项检查和报告。

    Args:
        index: dyb 下标，0 到 8。
        frame: 姿态帧与幅角 u。
        dyb0: 整体幅值系数。
        flux: 阴影光照份额。

    Returns:
        该分量的加速度（m/s^2），形状 (3,)。
    """
    coefficients = np.zeros(9, dtype=np.float64)
    coefficients[0] = dyb0
    if index != 0:
        coefficients[index] = 1.0
    return ecom_acceleration_si(coefficients, frame, flux=flux)


@dataclass(frozen=True)
class EcomTimeline:
    """一条姿态模式时间线。

    Attributes:
        profile: 姿态模式名称。
        time_s: 采样时刻（s）。
        u: 幅角 u（rad）。
        d: D 轴时间线，形状 (N, 3)。
        y: Y 轴时间线，形状 (N, 3)。
        b: B 轴时间线，形状 (N, 3)。
        acceleration: 惯性系加速度（m/s^2），形状 (N, 3)。
    """

    profile: str
    time_s: FloatArray
    u: FloatArray
    d: FloatArray
    y: FloatArray
    b: FloatArray
    acceleration: FloatArray


def build_timeline(
    profile: ProfileName,
    time_s: npt.ArrayLike,
    states: npt.ArrayLike,
    sun_positions: npt.ArrayLike,
    dyb: npt.ArrayLike,
    *,
    spin_axis: npt.ArrayLike | None = None,
    spin_rate: float = 0.0,
    spin_phase0: float = 0.0,
) -> EcomTimeline:
    """沿给定状态与太阳位置时间线构造姿态帧和加速度。

    Args:
        profile: 姿态模式名称。
        time_s: 采样时刻（s），形状 (N,)。
        states: 航天器状态（km, km/s），形状 (N, 6)。
        sun_positions: 太阳位置（km），形状 (N, 3)。
        dyb: 长度 9 的 DYB 系数。
        spin_axis: 自旋轴，缺省取各时刻轨道法向。
        spin_rate: 自旋角速度（rad/s）。
        spin_phase0: 初始自旋相位（rad）。

    Returns:
        时间线对象。
    """
    times = np.asarray(time_s, dtype=np.float64)
    state_array = np.asarray(states, dtype=np.float64)
    sun_array = np.asarray(sun_positions, dtype=np.float64)
    if state_array.ndim != 2 or state_array.shape[1] != 6:
        raise ValueError(f"states 形状必须是 (N, 6)，实际为 {state_array.shape}")
    if sun_array.shape != (state_array.shape[0], 3):
        raise ValueError(f"sun_positions 形状必须是 (N, 3)，实际为 {sun_array.shape}")
    if times.shape != (state_array.shape[0],):
        raise ValueError(f"time_s 形状必须是 (N,)，实际为 {times.shape}")

    u_values = np.empty(times.shape, dtype=np.float64)
    d_values = np.empty((times.shape[0], 3), dtype=np.float64)
    y_values = np.empty_like(d_values)
    b_values = np.empty_like(d_values)
    acceleration = np.empty_like(d_values)
    for row in range(times.shape[0]):
        phase = spin_phase0 + spin_rate * float(times[row])
        frame = build_frame(
            profile,
            state_array[row, :3],
            state_array[row, 3:],
            sun_array[row],
            spin_axis=spin_axis,
            spin_phase=phase,
        )
        u_values[row] = frame.u
        d_values[row] = frame.d
        y_values[row] = frame.y
        b_values[row] = frame.b
        acceleration[row] = ecom_acceleration_si(dyb, frame)
    return EcomTimeline(
        profile=profile,
        time_s=times,
        u=u_values,
        d=d_values,
        y=y_values,
        b=b_values,
        acceleration=acceleration,
    )


def circular_orbit_state(
    angle_rad: float,
    *,
    radius_km: float = 42164.0,
    mu_km3_s2: float = EARTH_MU_KM3_S2,
) -> tuple[FloatArray, FloatArray]:
    """返回赤道圆轨道在给定真近点角处的状态。"""
    mean_motion = math.sqrt(mu_km3_s2 / radius_km**3)
    cosine = math.cos(angle_rad)
    sine = math.sin(angle_rad)
    position = radius_km * np.array([cosine, sine, 0.0], dtype=np.float64)
    velocity = radius_km * mean_motion * np.array([-sine, cosine, 0.0], dtype=np.float64)
    return position, velocity


def _iter_profiles() -> tuple[ProfileName, ...]:
    """返回报告使用的姿态模式顺序。"""
    return ("production", "sun_pointing", "lvlh", "spin")


def _format_vector(vector: FloatArray) -> str:
    """把三分量向量格式化成表格单元。"""
    return ", ".join(f"{component:.6e}" for component in vector)


def write_timeline_markdown(timelines: list[EcomTimeline], path: Path) -> None:
    """把各姿态模式的 D、Y、B 与 u 时间线写成 Markdown 表格。"""
    lines = ["# ECOM 姿态模式时间线（#958）", ""]
    for timeline in timelines:
        lines.append(f"## {timeline.profile}")
        lines.append("")
        lines.append("| t (s) | u (rad) | D | Y | B | a (m/s^2) |")
        lines.append("|---|---|---|---|---|---|")
        for row in range(timeline.time_s.shape[0]):
            lines.append(
                f"| {timeline.time_s[row]:.3f} "
                f"| {timeline.u[row]:.9f} "
                f"| {_format_vector(timeline.d[row])} "
                f"| {_format_vector(timeline.y[row])} "
                f"| {_format_vector(timeline.b[row])} "
                f"| {_format_vector(timeline.acceleration[row])} |"
            )
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def _is_spk_file(path: Path) -> bool:
    """判断文件是否为 SPK 内核，排除 Git LFS 指针文件。"""
    if not path.is_file():
        return False
    with path.open("rb") as handle:
        return handle.read(7) == b"DAF/SPK"


def _find_kernel(explicit: str | None) -> Path:
    """定位一个可用的行星历内核。"""
    if explicit is not None:
        candidate = Path(explicit)
        if not candidate.is_file():
            raise FileNotFoundError(f"指定的内核不存在：{candidate}")
        if not _is_spk_file(candidate):
            raise FileNotFoundError(f"指定的文件不是 SPK 内核，可能是 Git LFS 指针：{candidate}")
        return candidate

    search_dirs: list[Path] = []
    env_dir = os.environ.get("SPICE_KERNEL_DIR")
    if env_dir:
        search_dirs.append(Path(env_dir))
    search_dirs.append(Path(__file__).resolve().parent.parent / "kernels")
    names = ("de440s.bsp", "de440.bsp", "de421.bsp", "de430.bsp")
    for directory in search_dirs:
        for name in names:
            candidate = directory / name
            if _is_spk_file(candidate):
                return candidate
    raise FileNotFoundError(
        "未找到可用的行星历内核。用 --kernel 指定，或设置 SPICE_KERNEL_DIR，"
        "或在仓库 kernels/ 下准备 de440s.bsp。Git LFS 指针文件不可用。"
    )


#: 本脚本直接使用的 Rust 扩展符号，构造前交给 require_rust_extension 校验。
_REQUIRED_RUST_SYMBOLS: tuple[str, ...] = (
    "ecom_acceleration",
    "spice_furnsh",
    "spice_spkezr",
    "spice_unload",
)


class _RustApi:
    """已构建 Rust 扩展中本脚本用到的符号集合。"""

    def __init__(self) -> None:
        from e2m2e.integrators import require_rust_extension

        require_rust_extension(*_REQUIRED_RUST_SYMBOLS)
        from e2m2e.integrators import (
            ecom_acceleration,
            spice_furnsh,
            spice_spkezr,
            spice_unload,
        )

        self.ecom_acceleration = ecom_acceleration
        self.spice_furnsh = spice_furnsh
        self.spice_spkezr = spice_spkezr
        self.spice_unload = spice_unload


def _rust_ecom_acceleration_si(
    api: _RustApi,
    et: float,
    state: FloatArray,
    dyb: FloatArray,
) -> FloatArray:
    """调用 ABI 41 包内 ECOM 实现的单点加速度，返回 m/s^2。"""
    acceleration_km_s2 = api.ecom_acceleration(
        et,
        [float(value) for value in state[:3]],
        [float(value) for value in state[3:]],
        [float(value) for value in dyb],
        [],
        "EARTH",
    )
    return np.asarray(acceleration_km_s2, dtype=np.float64) * KM_TO_M


def compare_rust_ecom_production(
    api: _RustApi,
    et: float,
    sun_pos: FloatArray,
    states: list[FloatArray],
    dyb_cases: list[FloatArray],
) -> tuple[float, list[tuple[int, int, float]]]:
    """逐点比较 ABI 41 包内 ECOM 实现与研究脚本 production 模式的加速度。

    Args:
        api: Rust 扩展符号集合。
        et: SPICE et 秒。
        sun_pos: 太阳位置（km）。
        states: 每个待测状态的六维状态（km, km/s）。
        dyb_cases: 每个待测的 9 元 DYB 系数。

    Returns:
        (最大绝对残差, 逐项残差明细)。残差单位 m/s^2，明细元素为
        (状态下标, dyb 组下标, 残差)。
    """
    residuals: list[tuple[int, int, float]] = []
    for state_index, state in enumerate(states):
        frame = build_frame("production", state[:3], state[3:], sun_pos)
        for dyb_index, dyb in enumerate(dyb_cases):
            rust = _rust_ecom_acceleration_si(api, et, state, dyb)
            python = ecom_acceleration_si(dyb, frame)
            residuals.append((state_index, dyb_index, _norm(rust - python)))
    worst = max(residual for _, _, residual in residuals)
    return worst, residuals


def _term_acceleration_at_phase(index: int, frame: EcomAttitudeFrame, u: float) -> FloatArray:
    """返回单个 dyb 分量在给定幅角 u 处的加速度（m/s^2）。"""
    pressure = SOLAR_PRESSURE_1AU * (AU_KM / frame.r_sun_km) ** 2
    axes = {"D": frame.d, "Y": frame.y, "B": frame.b}
    return pressure * dyb_term_factor(index, u) * axes[dyb_term_axis(index)]


def _term_profile_rows(
    profiles: tuple[ProfileName, ...],
    positions: FloatArray,
    velocities: FloatArray,
    sun_positions: FloatArray,
) -> list[tuple[int, str, list[float]]]:
    """返回每个 dyb 分量在各姿态模式下的加速度均方根。

    每行是 (dyb 下标, 轴, 各姿态模式的均方根列表)，单位 m/s^2。D 方向的
    分量只依赖 D 与 u，各姿态模式应相同。Y 与 B 方向的分量随帆板轴变化。
    """
    frames_by_profile = {
        profile: [
            build_frame(profile, positions[row], velocities[row], sun_positions[row])
            for row in range(positions.shape[0])
        ]
        for profile in profiles
    }
    rows: list[tuple[int, str, list[float]]] = []
    for term in range(9):
        rms_values: list[float] = []
        for profile in profiles:
            accelerations = np.array(
                [
                    _term_acceleration_at_phase(term, frame, frame.u)
                    for frame in frames_by_profile[profile]
                ]
            )
            rms_values.append(float(np.sqrt(np.mean(np.sum(accelerations**2, axis=1)))))
        rows.append((term, dyb_term_axis(term), rms_values))
    return rows


def _run(args: argparse.Namespace) -> int:
    """执行时间线生成，并与 ABI 41 包内 ECOM 实现做数值比对。"""
    api = _RustApi()
    kernel = _find_kernel(args.kernel)
    api.spice_furnsh(str(kernel))
    try:
        et = float(args.et)
        sun_state, _ = api.spice_spkezr("SUN", et, "J2000", "NONE", "EARTH")
        sun_pos = np.asarray(sun_state[:3], dtype=np.float64)

        radius_km = float(args.radius)
        mean_motion = math.sqrt(EARTH_MU_KM3_S2 / radius_km**3)
        period_s = 2.0 * math.pi / mean_motion
        times = np.linspace(0.0, period_s, int(args.samples))
        states = np.empty((times.shape[0], 6), dtype=np.float64)
        sun_positions = np.empty((times.shape[0], 3), dtype=np.float64)
        for row, time_s in enumerate(times):
            position, velocity = circular_orbit_state(
                mean_motion * float(time_s), radius_km=radius_km
            )
            states[row, :3] = position
            states[row, 3:] = velocity
            sun_positions[row] = sun_pos

        dyb = np.asarray(args.dyb, dtype=np.float64)
        timelines = [
            build_timeline(
                profile,
                times,
                states,
                sun_positions,
                dyb,
                spin_rate=2.0 * math.pi / float(args.spin_period),
            )
            for profile in _iter_profiles()
        ]

        print(f"内核: {kernel}")
        print(f"et: {et:.1f} s, 轨道半径: {radius_km:.1f} km, 周期: {period_s:.1f} s")
        print(f"采样点: {times.shape[0]}, dyb: {[float(value) for value in dyb]}")
        production = timelines[0]
        print("")
        print("姿态模式时间线概要")
        for timeline in timelines:
            acceleration_rms = float(np.sqrt(np.mean(np.sum(timeline.acceleration**2, axis=1))))
            unwrapped = np.unwrap(timeline.u)
            advance = abs(unwrapped[-1] - unwrapped[0])
            cosines = np.clip(np.sum(timeline.y * production.y, axis=1), -1.0, 1.0)
            panel_angle_deg = float(np.degrees(np.arccos(cosines)).mean())
            print(
                f"  {timeline.profile:12s} u 范围 "
                f"[{timeline.u.min(): .6f}, {timeline.u.max(): .6f}] rad, "
                f"采样区间累计推进 {advance: .6f} rad, "
                f"帆板轴与轨道法向的平均夹角 {panel_angle_deg: .3f} deg, "
                f"加速度均方根 {acceleration_rms:.6e} m/s^2"
            )
        print("")

        profiles = _iter_profiles()
        print("dyb 逐项作用（各姿态模式的均方根加速度，单位 m/s^2）")
        print("  下标  轴  " + "  ".join(f"{profile:>12s}" for profile in profiles))
        rows = _term_profile_rows(profiles, states[:, :3], states[:, 3:], sun_positions)
        for term, axis, rms_values in rows:
            values = "  ".join(f"{value:.6e}" for value in rms_values)
            print(f"  {term:>2d}  {axis}  {values}")
        print("")

        if args.output is not None:
            output = Path(args.output)
            write_timeline_markdown(timelines, output)
            print(f"时间线已写入: {output}")
            print("")

        comparison_states = [
            np.array(
                [radius_km, 0.0, 0.0, 0.0, mean_motion * radius_km, 0.0],
                dtype=np.float64,
            ),
            np.array([7000.0, 0.0, 0.0, 0.0, 7.546, 0.0], dtype=np.float64),
            np.array(
                [200000.0, 50000.0, 10000.0, 0.0, 1.0, 0.0],
                dtype=np.float64,
            ),
        ]
        dyb_cases: list[FloatArray] = []
        for term in range(9):
            coefficients = np.zeros(9, dtype=np.float64)
            coefficients[0] = 1.0
            if term != 0:
                coefficients[term] = 1.0
            dyb_cases.append(coefficients)
        dyb_cases.append(dyb)

        worst, residuals = compare_rust_ecom_production(
            api, et, sun_pos, comparison_states, dyb_cases
        )
        print("与 ABI 41 包内 ECOM 单点加速度的数值比对")
        print(f"  状态数: {len(comparison_states)}, dyb 组数: {len(dyb_cases)}")
        print(f"  最大加速度残差: {worst:.6e} m/s^2")
        for state_index, dyb_index, residual in residuals:
            if state_index != 0 or dyb_index not in (0, 1, 5, 7, 9):
                continue
            if dyb_index == 9:
                label = "整组 dyb"
            else:
                label = f"分量 {dyb_index} ({dyb_term_axis(dyb_index)})"
            print(f"  样例 状态 0 {label}: 残差 {residual:.6e} m/s^2")
        if worst >= 1e-12:
            print("数值比对失败：残差超过 1e-12 m/s^2", flush=True)
            return 1
        print("数值比对通过：残差小于 1e-12 m/s^2")
        return 0
    finally:
        api.spice_unload(str(kernel))


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """解析命令行参数。"""
    parser = argparse.ArgumentParser(
        description="ECOM 姿态模式研究变体（#958）",
    )
    parser.add_argument(
        "--kernel",
        default=None,
        help="行星历内核路径，缺省在 SPICE_KERNEL_DIR 与仓库 kernels/ 下查找",
    )
    parser.add_argument(
        "--et",
        type=float,
        default=0.0,
        help="SPICE et 秒，缺省 0（J2000）",
    )
    parser.add_argument(
        "--radius",
        type=float,
        default=42164.0,
        help="赤道圆轨道半径（km），缺省 42164",
    )
    parser.add_argument(
        "--samples",
        type=int,
        default=48,
        help="一周期采样点数，缺省 48",
    )
    parser.add_argument(
        "--spin-period",
        type=float,
        default=600.0,
        help="自旋周期（s），缺省 600",
    )
    parser.add_argument(
        "--dyb",
        type=float,
        nargs=9,
        default=[0.01, 0.2, 0.15, 0.1, 0.08, 0.12, 0.09, 0.05, 0.04],
        help="9 个 DYB 系数，缺省为演示用非零组合",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="可选的 Markdown 时间线输出路径",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """脚本入口。"""
    args = _parse_args(argv)
    return _run(args)


if __name__ == "__main__":
    raise SystemExit(main())
