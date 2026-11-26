"""低精度岁差章动计算。

提供岁差矩阵与章动矩阵的纯 Python 实现，不依赖外部 EOP 文件，适合教学、
快速验证以及无 SPICE 内核场景下的近似计算。本模块不是 IAU 2006/2000A 的
完整实现，各项精度如下。

- 平黄赤交角取 IAU 2006 的多项式，截断到三次项。
- 岁差角是一组三次多项式。``zeta_A`` 与 ``z_A`` 不含 IAU 2006
  Fukushima-Williams 参数里正负 2.650545 角秒的常数项，``zeta_A`` 的二次项
  与三次项系数、``theta_A`` 的三次项系数也与该参数不同，这组系数的已发表
  出处未能确认。T 取 1 时 ``zeta_A`` 与 ``z_A`` 相对该参数各差 2.65 角秒，
  ``theta_A`` 差 2.2e-5 角秒。按该参数合成岁差矩阵，保留常数项时与模块矩阵
  的元素差是 1.25e-7，去掉后是 1.07e-10。
- 章动只取月球升交点项，不是完整的 IAU 2000A 级数。对 ERFA 的 ``nut06a``
  在 1975 到 2025 年上，黄经章动最大差 1.85 角秒，交角章动最大差 0.76 角秒。
- ``nutation_matrix`` 的合成把 ``eps0 + deps`` 放在外侧旋转上，与用同一组
  角度的真赤道到平赤道旋转相差最多 13.7 角秒。``iau2000eq_true_matrix``
  因此与 ERFA ``pnm06a`` 的转置相差约 14 角秒，其中约 1.7 角秒来自级数截断。
- 岁差矩阵不含帧偏差，在 J2000 为单位阵，因此 ``iau2000eq_matrix`` 与
  ``iau2000eq_true_matrix`` 指向 J2000 平赤道，不是 ICRF。两者相差帧偏差，
  矩阵元素最大差 0.017 角秒。

参考
====

- IAU 2006 Precession-Nutation Model (Capitaine et al. 2003)，本模块只采用
  其中的平黄赤交角多项式
- Explanatory Supplement to the Astronomical Almanac, 3rd edition
- NASA NAIF SPICE Toolkit 文档中的 ``pxform`` 与 ``iau2000`` 说明
- ERFA 的 ``nut06a``、``pnm06a`` 与 ``pmat06``，用于核对章动、真赤道方向与
  帧偏差的量级

数值上的取舍见 ADR 0003 的 #942 修订小节。
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

from ...data.constants import DAYS_PER_JULIAN_CENTURY, SECONDS_PER_DAY


def _seconds_to_julian_centuries(et: float) -> float:
    """将 SPICE 历书时（秒，TDB）转换为 J2000.0 起算的儒略世纪数。

    Args:
        et: SPICE 历书时（秒）。

    Returns:
        从 J2000.0 起算的儒略世纪数 T。
    """
    # J2000.0 对应的 SPICE 历书时为 0 秒
    # 1 儒略世纪 = 36525 天 = 36525 * 86400 秒
    return et / (DAYS_PER_JULIAN_CENTURY * SECONDS_PER_DAY)


def _arcseconds_to_radians(arcsec: float) -> float:
    """将角秒转换为弧度。"""
    return arcsec * np.pi / (180.0 * 3600.0)


def precession_angles(t: float) -> tuple[float, float, float]:
    """计算三次多项式给出的岁差角。

    多项式与 IAU 2006 的 Fukushima-Williams 参数接近但不相同：``zeta_A`` 与
    ``z_A`` 不含正负 2.650545 角秒的常数项，``zeta_A`` 的二次项与三次项系数、
    ``theta_A`` 的三次项系数也与该参数不同，这组系数的已发表出处未能确认。
    T 取 1 时 ``zeta_A`` 与 ``z_A`` 相对该参数各差约 2.65 角秒，``theta_A``
    差约 2.2e-5 角秒。

    Args:
        t: 从 J2000.0 起算的儒略世纪数。

    Returns:
        三元组 ``(zeta_A, theta_A, z_A)``，单位为弧度。
        满足岁差矩阵 ``P = R3(-z_A) @ R2(theta_A) @ R3(-zeta_A)``。
    """
    zeta_arcsec = 2306.083227 * t + 0.2988500 * t**2 + 0.01803728 * t**3
    theta_arcsec = 2004.191903 * t - 0.4294934 * t**2 - 0.04180064 * t**3
    z_arcsec = 2306.077181 * t + 1.0927348 * t**2 + 0.01826837 * t**3
    return (
        _arcseconds_to_radians(zeta_arcsec),
        _arcseconds_to_radians(theta_arcsec),
        _arcseconds_to_radians(z_arcsec),
    )


def precession_matrix(t: float) -> npt.NDArray[np.floating]:
    """计算岁差矩阵 P(t)。

    矩阵只含岁差，不含帧偏差。与 ICRF 指向相比，除系数差异外还差一个帧偏差
    矩阵，其元素最大 0.017 角秒。

    Args:
        t: 从 J2000.0 起算的儒略世纪数。

    Returns:
        3x3 岁差矩阵，满足 ``r_J2000 = P @ r_mean_equator``，其中
        ``r_J2000`` 指 J2000 平赤道，不是 ICRF。
    """
    zeta, theta, z = precession_angles(t)
    return _rotation3(-z) @ _rotation2(theta) @ _rotation3(-zeta)


def mean_obliquity(t: float) -> float:
    """计算历元 t 的平黄赤交角。

    多项式取 IAU 2006 的系数并截断到三次项，J2000.0 处为 84381.406 角秒。

    Args:
        t: 从 J2000.0 起算的儒略世纪数。

    Returns:
        历元 t 的平黄赤交角，单位为弧度。
    """
    arcsec = 84381.406 - 46.836769 * t - 0.0001831 * t**2 + 0.00200340 * t**3
    return _arcseconds_to_radians(arcsec)


def nutation_angles(t: float) -> tuple[float, float, float]:
    """计算月球升交点项的简化章动角。

    只保留月球升交点的一次正弦项、该论元二次的小项与交角的一次余弦项，
    不是完整的 IAU 2000A 级数。对 ERFA 的 ``nut06a`` 在 T 属于 -0.25 到
    0.25、即 1975 到 2025 年的范围内，黄经章动最大差 1.85 角秒，交角章动
    最大差 0.76 角秒。更高精度需求应使用 SPICE 内核或 ERFA。

    Args:
        t: 从 J2000.0 起算的儒略世纪数。

    Returns:
        三元组 ``(dpsi, deps, eps0)``，分别为黄经章动、交角章动与历元 t 的
        平黄赤交角，单位均为弧度。
    """
    # 黄经章动主项系数（角秒）
    # 基于 IAU 2000A 最大项近似
    dpsi_arcsec = -17.206424 * np.sin(_mean_moon_node(t)) + 0.003386 * np.sin(
        2 * _mean_moon_node(t)
    )
    deps_arcsec = 9.205233 * np.cos(_mean_moon_node(t))

    eps0 = mean_obliquity(t)
    return (_arcseconds_to_radians(dpsi_arcsec), _arcseconds_to_radians(deps_arcsec), eps0)


def nutation_matrix(t: float) -> npt.NDArray[np.floating]:
    """计算章动矩阵 N(t)。

    N 近似把真赤道坐标转到平赤道坐标。合成式把 ``eps0 + deps`` 放在外侧的
    R1 上，与用同一组角度的真赤道到平赤道旋转
    ``R1(eps0) R3(-dpsi) R1(-(eps0 + deps))`` 相比，矩阵元素最大差约
    13.7 角秒。

    Args:
        t: 从 J2000.0 起算的儒略世纪数。

    Returns:
        3x3 章动矩阵，近似满足 ``r_mean_equator = N @ r_true_equator``。
    """
    dpsi, deps, eps0 = nutation_angles(t)
    return _rotation1(-(eps0 + deps)) @ _rotation3(-dpsi) @ _rotation1(eps0)


def iau2000eq_matrix(et: float) -> npt.NDArray[np.floating]:
    """计算从 IAU2000Eq 平赤道/平春分点到 J2000 平赤道的旋转矩阵。

    该矩阵仅包含岁差效应：``R = P``，不含帧偏差，在 J2000 处为单位阵。返回
    值指向 J2000 平赤道，不是 ICRF，两者相差帧偏差，矩阵元素最大 0.017 角秒。

    Args:
        et: SPICE 历书时（秒）。

    Returns:
        3x3 旋转矩阵，满足 ``r_J2000_mean_equator = R @ r_IAU2000Eq``。
    """
    t = _seconds_to_julian_centuries(et)
    return precession_matrix(t)


def iau2000eq_true_matrix(et: float) -> npt.NDArray[np.floating]:
    """计算从真赤道/真春分点（含章动）到 J2000 平赤道的旋转矩阵。

    该矩阵包含岁差与章动效应：``R = N @ P``，不含帧偏差。与 ERFA
    ``pnm06a`` 的转置（真赤道到 GCRS）相比，矩阵元素最大差约 14 角秒，其中
    约 13 角秒来自 ``nutation_matrix`` 的合成，约 1.7 角秒来自章动级数截断。

    Args:
        et: SPICE 历书时（秒）。

    Returns:
        3x3 旋转矩阵，满足 ``r_J2000_mean_equator = R @ r_true_equator``。
    """
    t = _seconds_to_julian_centuries(et)
    p = precession_matrix(t)
    n = nutation_matrix(t)
    return n @ p


def _mean_moon_node(t: float) -> float:
    """计算月球平均升交点黄经（弧度）。"""
    arcsec = 450160.398036 - 6962890.5431 * t + 7.4722 * t**2 + 0.007702 * t**3
    return _arcseconds_to_radians(arcsec)


def _rotation1(angle: float) -> npt.NDArray[np.floating]:
    """绕 x 轴的旋转矩阵。"""
    c = np.cos(angle)
    s = np.sin(angle)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


def _rotation2(angle: float) -> npt.NDArray[np.floating]:
    """绕 y 轴的旋转矩阵。"""
    c = np.cos(angle)
    s = np.sin(angle)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def _rotation3(angle: float) -> npt.NDArray[np.floating]:
    """绕 z 轴的旋转矩阵。"""
    c = np.cos(angle)
    s = np.sin(angle)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
