"""DRO 近距离相对运动 Floquet 解析几何解的构造路线诊断（issue #867）。

复现研究纪要 docs/plans/dro-relative-floquet-geometry.md 的全部数字，分六段。

1. 构造 2:1 地月 DRO 的 Floquet 模态基础解集，核对周期化模态公式与单值
   矩阵路径一致。
2. 把面内相对椭圆的主轴、半轴、朝向与法向半宽写成模态基的显式函数，
   给出一个周期内四个相位点的数值，并核对半轴在会合系与月心 LVLH 系下
   不变。
3. 核对有界子空间法向与漂移条件，给出单位漂移系数的中心平移量。
4. 用绝对传播的差分测量线性几何解与非线性相对运动的偏差阶数。
5. 构造二阶修正，测量二阶修正后的一周期残差阶数与长时漂移。
6. 测量面内与法向两对中心乘子频率的不可约性。

用法（构建产物齐备的开发环境）：

    .venv/bin/python scripts/diagnose_relative_floquet_geometry.py

脚本只读库内符号与 numpy，不写仓库数据文件。全部检查与纪要口径一致时
退出码为 0，出现偏差时退出码为 1。
"""

from __future__ import annotations

import sys

import numpy as np

from e2m2e.algorithm.coordinate.standard_dynamic_axes import lvlh_basis
from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.proximity import FloquetModeSet, floquet_modes
from e2m2e.algorithm.proximity.relative_dynamics import RelativeDynamics, TargetOrbit
from e2m2e.data.templates.seed import _DRO_SEED_X0
from e2m2e.data.types.orbit import Orbit

#: 1 TU 对应的天数，与仓库其它诊断脚本同源。
DAYS_PER_TU = 4.342479848294297

#: 面内模态的初始相位（rad），固定一个非特殊值。
PHASE = 0.3

#: 轨迹采样的单周期点数。
SAMPLES = 201

#: 振幅阶梯（无量纲 DU）。
AMPLITUDE_LADDER = (1e-2, 3e-3, 1e-3, 3e-4, 1e-4)

#: 长时漂移测量的周期数。
LONG_PERIODS = 20


def build_case() -> tuple[CR3BPDynamics, Orbit, FloquetModeSet]:
    """构造 2:1 地月 DRO（月心近侧穿越 -0.192 DU）与 Floquet 模态。"""
    dynamics = CR3BPDynamics(earth_moon_system())
    seed = _correct_dro(dynamics, _DRO_SEED_X0, None)
    orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, seed)
    times = np.linspace(orbit.times[0], orbit.times[0] + orbit.period, SAMPLES)
    modes = floquet_modes(orbit, dynamics, times=times)
    return dynamics, orbit, modes


def modal_trajectory(modes: FloquetModeSet, coefficients: np.ndarray, t0: float) -> np.ndarray:
    """周期化模态的解析重构，形状 ``(n, 6)``。

    面内与法向两对按 ``x = c1(cos theta u - sin theta v) + c2(sin theta u + cos theta v)``
    复原，theta = alpha(t - t0)/T。切向与漂移按常系数线性组合。
    """
    times = np.asarray(modes.times)
    period = float(modes.period)
    theta_in = modes.in_plane.alpha * (times - t0) / period
    theta_out = modes.out_of_plane.alpha * (times - t0) / period
    basis = np.asarray(modes.basis)
    tangent = coefficients[0] * basis[:, :, 0]
    drift = coefficients[5] * basis[:, :, 5]
    in_plane = coefficients[1] * (
        np.cos(theta_in)[:, None] * basis[:, :, 1] - np.sin(theta_in)[:, None] * basis[:, :, 2]
    ) + coefficients[2] * (
        np.sin(theta_in)[:, None] * basis[:, :, 1] + np.cos(theta_in)[:, None] * basis[:, :, 2]
    )
    out_of_plane = coefficients[3] * (
        np.cos(theta_out)[:, None] * basis[:, :, 3] - np.sin(theta_out)[:, None] * basis[:, :, 4]
    ) + coefficients[4] * (
        np.sin(theta_out)[:, None] * basis[:, :, 3] + np.cos(theta_out)[:, None] * basis[:, :, 4]
    )
    return tangent + in_plane + out_of_plane + drift


def ellipse_geometry(
    in_plane_vector: np.ndarray,
    in_plane_perpendicular: np.ndarray,
    out_u: float,
    out_v: float,
) -> tuple[float, float, float, float]:
    """返回面内半轴、主轴朝向（度）与法向半宽。

    ``in_plane_vector`` 与 ``in_plane_perpendicular`` 为 u(t) 与 -v(t) 的
    面内位置分量（2 维），法向半宽由 u_z(t) 与 v_z(t) 的范数给出。
    """
    matrix = np.column_stack([in_plane_vector, in_plane_perpendicular])
    left, singular, _ = np.linalg.svd(matrix)
    orientation = float(np.degrees(np.arctan2(left[1, 0], left[0, 0])))
    half_width = float(np.hypot(out_u, out_v))
    return float(singular[0]), float(singular[1]), orientation, half_width


def ellipse_stm_residual(modes: FloquetModeSet, stm: np.ndarray, t0: float) -> float:
    """在若干相位上比较解析椭圆点与模态初值的 STM 传播，返回最大偏差。

    初始状态取 cos phi a_in + sin phi b_in，解析解为
    cos(theta - phi) u(t) - sin(theta - phi) v(t)，其中 theta = alpha(t - t0)/T。
    """
    period = float(modes.period)
    phases = np.linspace(0.0, 2.0 * np.pi, 9)[:-1]
    residual = 0.0
    for index in range(0, len(modes.times), 25):
        theta = float(modes.in_plane.alpha * (modes.times[index] - t0) / period)
        u = np.asarray(modes.basis[index, :, 1])
        v = np.asarray(modes.basis[index, :, 2])
        for phase in phases:
            initial = np.cos(phase) * np.asarray(modes.in_plane.a) + np.sin(phase) * np.asarray(
                modes.in_plane.b
            )
            propagated = stm[index] @ initial
            analytic = np.cos(theta - phase) * u - np.sin(theta - phase) * v
            residual = max(residual, float(np.max(np.abs(propagated - analytic))))
    return residual


def lvlh_geometry(
    state: np.ndarray,
    in_plane_vector: np.ndarray,
    in_plane_perpendicular: np.ndarray,
    mu: float,
) -> tuple[float, float, float]:
    """返回月心 LVLH 系下的面内半轴与主轴相对径向的朝向。"""
    rotation = lvlh_basis(state[:3] - np.array([1.0 - mu, 0.0, 0.0]), state[3:])
    planar = np.vstack(
        [np.column_stack([in_plane_vector, in_plane_perpendicular]), np.zeros((1, 2))]
    )
    matrix = rotation.T @ planar
    left, singular, _ = np.linalg.svd(matrix)
    orientation = float(np.degrees(np.arctan2(left[1, 0], left[0, 0])))
    return float(singular[0]), float(singular[1]), orientation


def absolute_relative(
    dynamics: CR3BPDynamics,
    state0: np.ndarray,
    t0: float,
    relative0: np.ndarray,
    times: np.ndarray,
    with_stm: bool = False,
) -> tuple[np.ndarray, np.ndarray | None]:
    """绝对传播两条相邻轨迹，返回相对状态（差分）与可选单值矩阵。"""
    reference = dynamics.propagate(state0, (t0, times[-1]), t_eval=times, with_stm=with_stm)
    perturbed = dynamics.propagate(state0 + relative0, (t0, times[-1]), t_eval=times)
    relative = np.asarray(perturbed["states"]) - np.asarray(reference["states"])
    stm = np.asarray(reference["stm"]) if with_stm else None
    return relative, stm


def drift_coordinates(modes: FloquetModeSet, stms: np.ndarray, relatives: np.ndarray) -> np.ndarray:
    """把相对状态投影到模态坐标，返回每个时刻的漂移坐标。"""
    basis_t = stms @ modes.basis[0]
    coefficients = np.linalg.solve(basis_t, relatives[:, :, None])[:, :, 0]
    return coefficients[:, 5]


def continued_fraction_ratio(value: float, terms: int = 8) -> list[tuple[int, int]]:
    """返回连分数收敛子 (p, q)，p/q 逼近给定值。"""
    coefficients: list[int] = []
    current = value
    for _ in range(terms):
        integer = int(current)
        coefficients.append(integer)
        current = 1.0 / (current - integer)
    p_prev, p_curr = 0, 1
    q_prev, q_curr = 1, 0
    convergents: list[tuple[int, int]] = []
    for integer in coefficients:
        p_prev, p_curr = p_curr, integer * p_curr + p_prev
        q_prev, q_curr = q_curr, integer * q_curr + q_prev
        convergents.append((p_curr, q_curr))
    return convergents


def best_simultaneous_return(
    alpha_in: float, alpha_out: float, limit: int = 1000
) -> tuple[int, float]:
    """返回不超过 limit 个周期的两频率同时近回归与相位残差（周期）。"""
    a = alpha_in / (2.0 * np.pi)
    b = alpha_out / (2.0 * np.pi)
    best = (0, np.inf)
    for count in range(1, limit + 1):
        residual = max(abs(count * a - round(count * a)), abs(count * b - round(count * b)))
        if residual < best[1]:
            best = (count, float(residual))
    return best


def main() -> int:
    dynamics, orbit, modes = build_case()
    t0 = float(orbit.times[0])
    period = float(modes.period)
    state0 = np.asarray(orbit.states[0])
    mu = float(dynamics.system.mu)
    characteristic_length = float(dynamics.system.characteristic_length)
    checks: dict[str, bool] = {}

    print("1. Floquet 模态")
    period_days = period * DAYS_PER_TU
    print(f"   周期 {period:.6f} TU = {period_days:.4f} d，DU = {characteristic_length:.1f} km")
    print(
        f"   alpha_in = {modes.in_plane.alpha:.10f} rad，"
        f"alpha_out = {modes.out_of_plane.alpha:.10f} rad"
    )
    print(
        f"   旋转数 a = {modes.in_plane.alpha / (2 * np.pi):.10f}，"
        f"b = {modes.out_of_plane.alpha / (2 * np.pi):.10f}"
    )
    coefficients = np.zeros(6)
    coefficients[1] = 1e-3 * np.cos(PHASE)
    coefficients[2] = 1e-3 * np.sin(PHASE)
    coefficients[3] = 5e-4 * np.cos(PHASE)
    coefficients[4] = 5e-4 * np.sin(PHASE)
    relative0 = np.asarray(modes.basis[0] @ coefficients)
    modal = modal_trajectory(modes, coefficients, t0)
    stm = dynamics.propagate(state0, (t0, t0 + period), t_eval=modes.times, with_stm=True)["stm"]
    stm_solution = np.einsum("nij,j->ni", np.asarray(stm), relative0)
    modal_error = float(np.max(np.abs(modal - stm_solution)))
    closure = [
        float(np.linalg.norm(modes.basis[-1, :, column] - modes.basis[0, :, column]))
        for column in range(5)
    ]
    drift_growth = float(np.linalg.norm(modes.basis[-1, :, 5] - modes.basis[0, :, 5]))
    print(f"   模态重构与单值矩阵最大偏差 {modal_error:.3e}")
    print(f"   前五列一周期闭合 {max(closure):.3e}，漂移列增长 {drift_growth:.6f}")
    checks["模态重构与单值矩阵一致"] = modal_error < 1e-13
    checks["前五列一周期闭合"] = max(closure) < 1e-9
    checks["漂移列显著增长"] = drift_growth > 1.0

    print("2. 几何量（单位振幅，面内半轴与法向半宽为 DU）")
    print("   t/T    半轴1     半轴2     朝向(会合系)  朝向(LVLH)  法向半宽")
    reference_trajectory = dynamics.propagate(state0, (t0, t0 + period), t_eval=modes.times)
    states = np.asarray(reference_trajectory["states"])
    frame_spread = 0.0
    sigma1_values: list[float] = []
    sigma2_values: list[float] = []
    half_width_values: list[float] = []
    for fraction in (0.0, 0.25, 0.5, 0.75):
        index = int(round(fraction * (SAMPLES - 1)))
        u = np.asarray(modes.basis[index, :3, 1])
        v = np.asarray(modes.basis[index, :3, 2])
        out_u = float(modes.basis[index, 2, 3])
        out_v = float(modes.basis[index, 2, 4])
        semi1, semi2, orientation, half_width = ellipse_geometry(u[:2], -v[:2], out_u, out_v)
        lvlh_semi1, lvlh_semi2, lvlh_orientation = lvlh_geometry(states[index], u[:2], -v[:2], mu)
        frame_spread = max(
            frame_spread,
            abs(semi1 - lvlh_semi1),
            abs(semi2 - lvlh_semi2),
        )
        print(
            f"   {fraction:.2f}  {semi1:.6f}  {semi2:.6f}  {orientation:10.4f}  "
            f"{lvlh_orientation:10.4f}  {half_width:.6f}"
        )
    for index in range(SAMPLES):
        u = np.asarray(modes.basis[index, :3, 1])
        v = np.asarray(modes.basis[index, :3, 2])
        matrix = np.column_stack([u[:2], -v[:2]])
        singular = np.linalg.svd(matrix, compute_uv=False)
        sigma1_values.append(float(singular[0]))
        sigma2_values.append(float(singular[1]))
        half_width_values.append(
            float(np.hypot(modes.basis[index, 2, 3], modes.basis[index, 2, 4]))
        )
    print(
        f"   一周期范围：半轴1 {min(sigma1_values):.6f} 到 {max(sigma1_values):.6f}，"
        f"半轴2 {min(sigma2_values):.6f} 到 {max(sigma2_values):.6f}"
    )
    areas = np.multiply(sigma1_values, sigma2_values)
    print(
        f"   一周期范围：法向半宽 {min(half_width_values):.6f} 到 "
        f"{max(half_width_values):.6f}，面积系数 {min(areas):.6f} 到 {max(areas):.6f}"
    )
    geometry_residual = ellipse_stm_residual(modes, stm, t0)
    print(f"   解析椭圆与 STM 传播最大偏差 {geometry_residual:.3e}")
    checks["解析椭圆与 STM 传播一致"] = geometry_residual < 1e-12
    checks["半轴在会合系与 LVLH 系下不变"] = frame_spread < 1e-12

    print("3. 有界与漂移")
    normal = np.asarray(modes.bounded_normal)
    print(f"   n·v2 = {normal @ modes.drift:.12f}")
    print(f"   |n·(前五列)| 最大 {np.max(np.abs(normal @ modes.basis[0][:, :5])):.3e}")
    print(f"   n·x0（有界初值）= {normal @ relative0:.3e}")
    drift_position = np.asarray(modes.basis[-1, :3, 5] - modes.basis[0, :3, 5])
    drift_period = float(np.linalg.norm(drift_position))
    print(
        f"   单位漂移系数每周期中心平移 {drift_period:.6f} DU = "
        f"{drift_period * characteristic_length:.1f} km"
    )
    print(f"   漂移系数 1e-3 的中心平移 {1e-3 * drift_period * characteristic_length:.1f} km/周期")
    checks["有界法向与漂移对偶"] = abs(float(normal @ modes.drift) - 1.0) < 1e-9
    checks["有界法向与五列正交"] = float(np.max(np.abs(normal @ modes.basis[0][:, :5]))) < 1e-9
    checks["有界初值不含漂移"] = abs(float(normal @ relative0)) < 1e-15

    print("4. 线性几何解与非线性相对运动的偏差")
    order_times = np.linspace(t0, t0 + period, SAMPLES)
    linear_stm = np.asarray(
        dynamics.propagate(state0, (t0, t0 + period), t_eval=order_times, with_stm=True)["stm"]
    )
    unit = np.asarray(modes.basis[0] @ coefficients / 1e-3)
    errors: list[float] = []
    ladder: list[float] = []
    for amplitude in AMPLITUDE_LADDER:
        relative0 = np.asarray(amplitude * unit)
        nonlinear, _ = absolute_relative(dynamics, state0, t0, relative0, order_times)
        linear = np.einsum("nij,j->ni", linear_stm, relative0)
        error = float(np.max(np.abs(nonlinear - linear)))
        errors.append(error)
        ladder.append(amplitude)
        print(
            f"   A = {amplitude:.0e}  max|delta| = {error:.3e}  "
            f"delta/A^2 = {error / amplitude**2:.3f}"
        )
    slopes = [
        float(np.log(errors[index] / errors[index + 1]) / np.log(ladder[index] / ladder[index + 1]))
        for index in range(len(ladder) - 1)
    ]
    print("   相邻斜率 " + " ".join(f"{slope:.4f}" for slope in slopes))
    checks["线性偏差按二阶收敛"] = all(abs(slope - 2.0) < 0.05 for slope in slopes)
    ratios = [errors[index] / ladder[index] ** 2 for index in range(len(ladder))]
    checks["二阶系数稳定"] = (max(ratios) - min(ratios)) / max(ratios) < 0.01

    dense_times = np.linspace(t0, t0 + 1.02 * period, 4001)
    dense_trajectory = dynamics.propagate(state0, (t0, t0 + 1.02 * period), t_eval=dense_times)
    target = TargetOrbit(
        Orbit(
            states=np.asarray(dense_trajectory["states"]),
            times=dense_times,
            system=dynamics.system,
        )
    )
    encke_relative = RelativeDynamics(target, dynamics)
    encke_times, encke_states = encke_relative.propagate_nonlinear(
        np.asarray(1e-3 * unit), (t0, t0 + period), rtol=1e-11, atol=1e-13
    )
    absolute, _ = absolute_relative(dynamics, state0, t0, np.asarray(1e-3 * unit), encke_times)
    encke_gap = float(np.max(np.abs(encke_states - absolute)) / np.max(np.abs(absolute)))
    print(f"   Encke 与非 Encke 差分传播相对偏差 {encke_gap:.3e}")
    checks["Encke 链与绝对传播一致"] = encke_gap < 1e-5

    print("5. 二阶修正与长时漂移")
    reference = np.asarray(1e-4 * unit)
    positive, _ = absolute_relative(dynamics, state0, t0, reference, order_times)
    negative, _ = absolute_relative(dynamics, state0, t0, -reference, order_times)
    second_order = (positive + negative) / (2.0 * 1e-4**2)
    drift_second = float(normal @ second_order[-1])
    beta = -drift_second
    print(f"   二阶项漂移坐标 n·x2(T) = {drift_second:.6f}")
    print(f"   二阶有界修正系数 beta = {beta:.6f}（沿漂移方向）")
    x1 = np.einsum("nij,j->ni", linear_stm, unit)
    drift_solution = np.einsum("nij,j->ni", linear_stm, np.asarray(modes.drift))
    second_errors: list[float] = []
    for amplitude in AMPLITUDE_LADDER:
        initial = np.asarray(amplitude * unit + amplitude**2 * beta * np.asarray(modes.drift))
        nonlinear, _ = absolute_relative(dynamics, state0, t0, initial, order_times)
        model = amplitude * x1 + amplitude**2 * (second_order + beta * drift_solution)
        residual = nonlinear - model
        value = float(np.max(np.abs(residual)))
        second_errors.append(value)
        print(
            f"   A = {amplitude:.0e}  二阶修正后残差 = {value:.3e}  "
            f"residual/A^3 = {value / amplitude**3:.3f}"
        )
    second_slopes = [
        float(
            np.log(second_errors[index] / second_errors[index + 1])
            / np.log(ladder[index] / ladder[index + 1])
        )
        for index in range(len(ladder) - 1)
    ]
    print("   相邻残差斜率 " + " ".join(f"{slope:.4f}" for slope in second_slopes))
    checks["二阶修正后按三阶收敛"] = all(abs(slope - 3.0) < 0.15 for slope in second_slopes)

    long_times = np.linspace(t0, t0 + LONG_PERIODS * period, LONG_PERIODS * SAMPLES + 1)
    _, long_stm = absolute_relative(dynamics, state0, t0, np.zeros(6), long_times, with_stm=True)
    assert long_stm is not None
    period_indices = np.arange(0, LONG_PERIODS + 1) * SAMPLES
    for amplitude in (1e-3, 3e-3):
        for corrected in (False, True):
            initial = np.asarray(amplitude * unit)
            if corrected:
                initial = initial + amplitude**2 * beta * np.asarray(modes.drift)
            relative, _ = absolute_relative(dynamics, state0, t0, initial, long_times)
            coordinates = drift_coordinates(modes, long_stm, relative)
            drift_samples = coordinates[period_indices]
            slope = float(np.polyfit(np.arange(LONG_PERIODS + 1), drift_samples, 1)[0])
            print(
                f"   A = {amplitude:.0e} 修正={corrected}  "
                f"d(1) = {drift_samples[1]:.3e}  d({LONG_PERIODS}) = {drift_samples[-1]:.3e}  "
                f"每周期斜率 = {slope:.3e}"
            )
            if amplitude == 1e-3 and not corrected:
                raw_slope = slope
            if amplitude == 1e-3 and corrected:
                corrected_slope = slope
    print(f"   1e-3 振幅的漂移斜率由 {raw_slope:.3e} 降至 {corrected_slope:.3e}")
    checks["二阶修正显著抑制长时漂移"] = abs(corrected_slope) < abs(raw_slope) / 10.0

    print("6. 两频率结构")
    alpha_in = float(modes.in_plane.alpha)
    alpha_out = float(modes.out_of_plane.alpha)
    relative_rate = alpha_in - alpha_out
    print(
        f"   相对相位每周期前进 {relative_rate:.10f} rad，周期 {2 * np.pi / relative_rate:.4f} 周"
    )
    ratio = alpha_in / alpha_out
    convergents = continued_fraction_ratio(ratio)[:6]
    for p, q in convergents:
        residual_phase = q * alpha_in - p * alpha_out
        print(f"   收敛子 {p}/{q} = {p / q:.10f}，q·alpha_in - p·alpha_out = {residual_phase:+.6e}")
    recurrence, residual = best_simultaneous_return(alpha_in, alpha_out)
    print(
        f"   不超过 1000 个周期的两频率同时近回归：{recurrence} 周，"
        f"相位残差 {residual:.6f} 周，{recurrence * period * DAYS_PER_TU:.1f} d"
    )
    checks["相对相位每周期显著前进"] = relative_rate > 0.5
    checks["两频率不存在小分母闭合"] = residual > 1e-3

    failed = [name for name, passed in checks.items() if not passed]
    if failed:
        print(f"检查失败：{'、'.join(failed)}")
        return 1
    print("全部检查通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
