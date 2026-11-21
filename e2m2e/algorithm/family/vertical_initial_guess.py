"""Vertical 轨道初猜（垂直 Lyapunov 族）。

Vertical 族是共线平动点线性垂直模态的周期延拓：小振幅端轨道在
平动点附近近乎竖直地穿过 z=0 面，面内运动只有二阶量级。与 Axial
（从平面 Lyapunov 族垂直临界点分岔，继承面内振幅）的初始条件同构：

- Halo: 初始 (x_0, 0, z_0, 0, y_dot_0, 0)：从 xz 平面出发，z_dot_0=0
- Axial / Vertical: 初始 (x_0, 0, 0, 0, y_dot_0, z_dot_0)：从 xy 平面出发，z_0=0

初猜取线性化结果：x_0 取共线平动点横坐标，y_dot_0=0，z_dot_0 给出振幅，
周期取法向模态周期 2 pi/omega_z。非线性修正求解 x_0、y_dot_0 与半周期。
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

from ...integrators import collinear_center_modes_py
from ..dynamics import CR3BPDynamics


def compute_vertical_initial_guess(
    dynamics: CR3BPDynamics,
    collinear_point: int,
    vz0: float,
) -> tuple[npt.NDArray[np.floating], float]:
    """构造 Vertical 轨道的线性初猜状态。

    Args:
        dynamics: CR3BP 动力学对象（只用到 mu）。
        collinear_point: 共线点编号（1=L1, 2=L2）。
        vz0: 初始 z 方向速度（无量纲 DU/TU），带符号区分上/下族。

    Returns:
        (state0, period)：t=0 的 6 维状态 (x_L, 0, 0, 0, 0, z_dot_0) 与
        线性法向模态周期（无量纲 TU）。
    """
    x_L, _, omega_z, _ = collinear_center_modes_py(float(dynamics.system.mu), collinear_point)
    state0 = np.array([x_L, 0.0, 0.0, 0.0, 0.0, float(vz0)])
    return state0, 2.0 * np.pi / omega_z


__all__ = ["compute_vertical_initial_guess"]
