"""固定 vz0 的 x 轴对称三维修正策略（Axial 与 Vertical 共用）。"""

from __future__ import annotations

from ...solver.differential_correction import CorrectionConfig


def _fixed_vz0(
    setup_type: str,
    vz0: float,
    libration_point: int,
) -> CorrectionConfig:
    """构造固定 vz0 的 x 轴对称修正配置（3 自由变量对 3 约束）。"""
    return CorrectionConfig(
        setup_type=setup_type,
        symmetry_condition="x_axis",
        fixed_parameters={"z0": 0.0, "vz0": vz0, "libration_point": libration_point},
        free_variables=["x0", "y_dot0", "T_half"],
        free_variable_indices=[0, 4, 6],
        target_conditions={"y": 0.0, "z": 0.0, "x_dot": 0.0},
        constraint_indices=[1, 2, 3],
    )


def axial_fixed_vz0(vz0: float, libration_point: int = 1) -> CorrectionConfig:
    """固定 vz0 的 Axial 轨道修正（x 轴对称，Gómez Type B）。

    Axial 轨道关于 x 轴对称（旋转 pi + 时间反演），初始状态在 x 轴上：
    (x0, 0, 0, 0, y_dot0, vz0)，半周期处回到 x 轴（y=0, z=0, x_dot=0）。

    与 Halo（Type A, xz 平面对称, z0 != 0, vz0=0）的区别：
    Axial 的 z0=0, vz0 != 0，即轨道从 xy 平面出发，获得面外速度后
    在半周期返回 xy 平面（z 翻转：z(t) = -z(T-t)）。

    Args:
        vz0: 固定的初始 z 方向速度（无量纲 DU/TU），带符号区分上/下族。
        libration_point: 拉格朗日点编号（1=L1, 2=L2）。

    Returns:
        包含对应修正参数的 CorrectionConfig。
    """
    return _fixed_vz0("axial_orbit_fixed_vz0", vz0, libration_point)


def vertical_fixed_vz0(vz0: float, libration_point: int = 1) -> CorrectionConfig:
    """固定 vz0 的 Vertical 轨道修正（垂直 Lyapunov 族，x 轴对称）。

    Vertical 族与 Axial 族初始条件同构（x 轴上 z0=0、vz0 != 0，半周期
    回到 x 轴），区别只在种子：Vertical 从线性法向模态的小振幅解
    延拓，面内振幅按振幅平方量级缓慢增长。Axial 从平面 Lyapunov 族
    的垂直临界分岔点（vt=+1）继承面内振幅。

    Args:
        vz0: 固定的初始 z 方向速度（无量纲 DU/TU），带符号区分上下族。
        libration_point: 拉格朗日点编号（1=L1, 2=L2）。

    Returns:
        包含对应修正参数的 CorrectionConfig。
    """
    return _fixed_vz0("vertical_orbit_fixed_vz0", vz0, libration_point)
