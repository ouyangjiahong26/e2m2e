"""二体密切根数的批量换算与长期漂移拟合（算法层共享工具）。

设计侧椭圆冻结轨道的计算流程（月心根数提取与漂移统计）与轨道分类学的类别分支
（近地与环月判据）都要把一批笛卡尔状态换算成经典根数、再从根数序列
拟合长期漂移率。两个调用方曾各自持有一份逐行等价的实现，任一侧修
数值问题都会漏掉另一侧，本模块把这两件事合并为单一实现。

输入为惯性系位置速度（km、km/s），中心天体引力参数单位 km^3/s^2。
"""

from __future__ import annotations

import numpy as np

from ..data.constants import SECONDS_PER_JULIAN_YEAR

__all__ = ["cartesian_to_elements", "secular_rate_deg_per_year"]


def cartesian_to_elements(states: np.ndarray, mu: float) -> dict[str, np.ndarray]:
    """由 ``(n, 6)`` 惯性状态换算为经典根数序列（向量化）。

    非物理输入（零位置、零角动量、抛物线能量）产生 inf 或 NaN，由调用
    方按各自判据过滤，本函数不抛异常。

    Args:
        states: ``(n, 6)`` 数组 ``[x, y, z, vx, vy, vz]``（中心天体惯性系）。
        mu: 中心天体引力参数（km^3/s^2）。

    Returns:
        各键对应 ``(n,)`` 数组的字典：``a``（km）、``e``、``i``（度）、
        ``raan``（度）、``aop``（度）、``rp``（km）。``raan`` 与 ``aop``
        的退化分支（升交点矢量或偏心率近零）按 0 或 ``arctan2`` 分支
        填充，与单点换算的三分支语义一致。非物理样本的 ``a`` 与 ``rp``
        可为 inf 或 NaN，由调用方按各自判据过滤。
    """
    rel = np.asarray(states, dtype=float)
    n = rel.shape[0]
    r = rel[:, :3]
    v = rel[:, 3:]
    r_norm = np.linalg.norm(r, axis=1)

    with np.errstate(divide="ignore", invalid="ignore"):
        h = np.cross(r, v)
        h_norm = np.linalg.norm(h, axis=1)

        energy = np.einsum("ij,ij->i", v, v) / 2.0 - mu / r_norm
        a = np.where(np.abs(energy) > 1e-14, -mu / (2.0 * energy), np.inf)

        e_vec = np.cross(v, h) / mu - r / r_norm[:, None]
        e = np.linalg.norm(e_vec, axis=1)

        inc = np.degrees(np.arccos(np.clip(h[:, 2] / h_norm, -1.0, 1.0)))

        # 升交点矢量与保护除法（n_norm approx 0 时分母换 1，分支掩码另行归零）
        n_vec = np.cross(np.array([0.0, 0.0, 1.0]), h)
        n_norm = np.linalg.norm(n_vec, axis=1)
        mask_n = n_norm >= 1e-12
        mask_e = e >= 1e-14

        raan = np.zeros(n)
        cos_raan = np.clip(n_vec[:, 0] / np.where(mask_n, n_norm, 1.0), -1.0, 1.0)
        raan = np.where(mask_n, np.degrees(np.arccos(cos_raan)), 0.0)
        raan = np.where(mask_n & (n_vec[:, 1] < 0), 360.0 - raan, raan)

        # aop 三分支：n_norm<1e-12 用 arctan2（与 e 无关），否则 e<1e-14
        # 归零，其余走 arccos(dot/(n_norm·e)) 并处理 e_vec[2]<0。
        aop = np.zeros(n)
        aop_no_n = np.degrees(np.arctan2(e_vec[:, 1], e_vec[:, 0])) % 360.0
        aop = np.where(~mask_n, aop_no_n, aop)
        denom = np.where(mask_n & mask_e, n_norm * e, 1.0)
        cos_aop = np.clip(np.einsum("ij,ij->i", n_vec, e_vec) / denom, -1.0, 1.0)
        aop = np.where(mask_n & mask_e, np.degrees(np.arccos(cos_aop)), aop)
        aop = np.where(mask_n & mask_e & (e_vec[:, 2] < 0), 360.0 - aop, aop)

        rp = a * (1.0 - e)

    return {"a": a, "e": e, "i": inc, "raan": raan, "aop": aop, "rp": rp}


def secular_rate_deg_per_year(values_deg: np.ndarray, times_sec: np.ndarray) -> float | None:
    """角量序列的线性长期漂移率（度/年）。

    对去卷绕后的序列按秒时间做一次线性拟合，斜率换算为年漂移率。时间
    直接进入拟合，非等间距采样同样成立。样本少于 3 或时间跨度非正时
    返回 ``None``。
    """
    values = np.asarray(values_deg, dtype=float)
    times = np.asarray(times_sec, dtype=float)
    if len(values) < 3 or len(times) != len(values):
        return None
    span = float(times[-1] - times[0])
    if not np.isfinite(span) or span <= 0.0:
        return None
    unwrapped = np.unwrap(np.radians(values))
    centered = times - float(times[0])
    slope_per_sec = float(np.polyfit(centered, np.degrees(unwrapped), 1)[0])
    return slope_per_sec * SECONDS_PER_JULIAN_YEAR
