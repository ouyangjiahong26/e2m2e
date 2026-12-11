#!/usr/bin/env python
"""星历 DRO 数值内核（#990）。

研究包 ``dro_ephem_model_20261206`` 的 core 子系统按 Python 重写：DE430 分裂
历元星历求值、地心 J2000 十一体点质量加间接项、变分方程、固定步长
Gragg-Bulirsch-Stoer 外推积分器，以及一项自检入口。所用单位、常数与算法与研究包的
``core/dm_constants``、``core/dm_eph_*``、``core/dm_force*``、``core/dm_gbs``、
``core/dm_integrate``、``examples/dm_selftest`` 一致。

单位与坐标
----------

- 长度 LU = 384747.981 km，时间 TU = 375699.843898365 s，速度 LU/TU。
- 时间 t 以 TU 计，从 J2000 TDB 起算，星历历元 ET = t * TU 秒。
- 状态是地心 J2000 位置与速度。地球（NAIF 399）为中心天体，十个外部点质量：
  月球 301、太阳 10，以及水星、金星、火星、木星、土星、天王星、海王星、
  冥王星的系统质心 1、2、4、5、6、7、8、9。
- 引力常数全部取 DE430 值，不含月球引力场与太阳光压。

星历
----

星历记录直接读 DE430 的 SPK 类型 2 切比雪夫系数，不经过 SPICE。两种求值：

- 分裂历元：整数秒节点加段内偏移。节点在 ET = (2m - 0.5) 天的网格上，
  2 天的节点段不跨记录边界（DE430 的记录边界都在 ET = (4k - 0.5) 天）。
  单一双精度历元在 ±300 年处的分辨率约 2 微秒，月球位置相应有约 2 mm 的量化
  噪声，分裂历元没有这个损失。
- 单一双精度历元：任意时刻，求值方式与 SPICE ``spkezr`` 相同。

自检
----

::

    .venv/bin/python scripts/research/ephem_dro_kernel.py --selftest
"""

from __future__ import annotations

import argparse
import os
import struct
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np
from scipy.integrate import solve_ivp

__all__ = [
    "DAY_S",
    "DE430_EXTERNAL_BODIES",
    "EXTERNAL_MU",
    "GM_EARTH_KM3_S2",
    "LU",
    "MU_EARTH",
    "NODE_S",
    "S46M_X0",
    "TU",
    "BatchIntegrator",
    "BodySpec",
    "BodyStates",
    "De430Ephemeris",
    "EpochEvaluation",
    "PointMassForceModel",
    "SegmentIntegration",
    "SelfTestCheck",
    "SelfTestReport",
    "default_de430_path",
    "main",
    "run_selftest",
]

# ---------------------------------------------------------------------------
# 单位与常数（研究包 core/dm_constants.m）
# ---------------------------------------------------------------------------

#: 长度单位，km。
LU = 384747.981
#: 时间单位，s。
TU = 375699.843898365
#: 一天对应的秒数。
DAY_S = 86400.0
#: 分裂历元的节点段长度，s（2 天）。
NODE_S = 2.0 * DAY_S

#: 记录边界的网格：DE430 的记录边界都在 ET = (4k - 0.5) 天上。
_GRID_S = 4.0 * DAY_S
_GRID_ORIGIN_S = -0.5 * DAY_S


@dataclass(frozen=True)
class BodySpec:
    """外部点质量天体的标识与引力常数。"""

    name: str
    target: int
    gm_km3_s2: float


#: 地球引力常数，DE430 值（NAIF gm_de431.tpc 的 BODY399_GM），km^3/s^2。
GM_EARTH_KM3_S2 = 3.9860043543609598e5

#: 十个外部点质量，顺序即星历求值与力模型的列序。
DE430_EXTERNAL_BODIES: tuple[BodySpec, ...] = (
    BodySpec("Moon", 301, 4.9028000661637961e3),
    BodySpec("Sun", 10, 1.3271244004193938e11),
    BodySpec("Mercury", 1, 22031.78),
    BodySpec("Venus", 2, 324858.592),
    BodySpec("Mars", 4, 42828.375214000022),
    BodySpec("Jupiter", 5, 126712764.80000021),
    BodySpec("Saturn", 6, 37940585.200000003),
    BodySpec("Uranus", 7, 5794548.600000008),
    BodySpec("Neptune", 8, 6836527.1005800236),
    BodySpec("Pluto", 9, 977.00000000000068),
)

_GM_SCALE = TU**2 / LU**3
#: 地球引力常数，LU^3/TU^2。
MU_EARTH = GM_EARTH_KM3_S2 * _GM_SCALE
#: 十个外部天体的引力常数，LU^3/TU^2。
EXTERNAL_MU = np.array([body.gm_km3_s2 for body in DE430_EXTERNAL_BODIES]) * _GM_SCALE


# ---------------------------------------------------------------------------
# 星历
# ---------------------------------------------------------------------------


class BodyStates(NamedTuple):
    """地心 J2000 的外部天体状态。

    Attributes:
        positions: 形状 ``(N, nb, 3)``，单位 LU，列序同 :data:`DE430_EXTERNAL_BODIES`。
        velocities: 形状 ``(N, nb, 3)``，单位 LU/TU。
    """

    positions: np.ndarray
    velocities: np.ndarray


@dataclass(frozen=True)
class _Spk2Segment:
    """一个 SPK 类型 2 段的记录目录。"""

    target: int
    center: int
    init: float
    intlen: float
    ncoef: int
    total: int
    records: np.ndarray  # (total, 2 + 3 * ncoef)：mid、radius、x/y/z 系数

    @property
    def end(self) -> float:
        """段的覆盖终点，s。"""
        return self.init + self.total * self.intlen

    def record_index(self, et: np.ndarray) -> np.ndarray:
        """包含历元 ``et`` 的记录下标。落在最后边界上的历元取最后一条记录。"""
        idx = np.floor((et - self.init) / self.intlen)
        return np.clip(idx, 0, self.total - 1).astype(np.intp)


def _read_spk2_segments(path: Path, pairs: tuple[tuple[int, int], ...]) -> tuple[_Spk2Segment, ...]:
    """从 DAF/SPK 文件读出给定 ``(target, center)`` 对的类型 2 段目录，顺序同 ``pairs``。"""
    wanted = set(pairs)
    found: dict[tuple[int, int], _Spk2Segment] = {}
    with open(path, "rb") as handle:
        header = handle.read(1024)
        if header[:8] != b"DAF/SPK ":
            raise ValueError(f"{path} 不是 DAF/SPK 文件。")
        nd, ni = struct.unpack("<ii", header[8:16])
        if (nd, ni) != (2, 6):
            raise ValueError(f"{path} 的摘要格式为 ND={nd}、NI={ni}，只支持 ND=2、NI=6。")
        if header[88:96] != b"LTL-IEEE":
            raise ValueError(f"{path} 不是小端 IEEE 编码，只支持 LTL-IEEE。")
        record = struct.unpack("<i", header[76:80])[0]
        words = nd + (ni + 1) // 2
        visited = 0
        while record != 0:
            visited += 1
            if visited > 100000:
                raise ValueError(f"{path} 的摘要记录链没有终止。")
            base = (record - 1) * 1024
            handle.seek(base)
            nxt, _prev, nsum = struct.unpack("<ddd", handle.read(24))
            for slot in range(int(round(nsum))):
                handle.seek(base + 24 + slot * words * 8)
                handle.read(2 * 8)  # 段覆盖起止历元，目录里另有精确值
                target, center, frame, seg_type, start_addr, end_addr = struct.unpack(
                    "<iiiiii", handle.read(24)
                )
                key = (target, center)
                if key not in wanted:
                    continue
                if key in found:
                    raise ValueError(f"{path} 中 {target} 相对 {center} 有多个段。")
                if frame != 1:
                    raise ValueError(
                        f"{path} 中 {target} 相对 {center} 的参考系编号是 {frame}，只支持 J2000。"
                    )
                if seg_type != 2:
                    raise ValueError(
                        f"{path} 中 {target} 相对 {center} 是类型 {seg_type}，只支持类型 2。"
                    )
                handle.seek((end_addr - 4) * 8)
                init, intlen, rsize_f, total_f = struct.unpack("<dddd", handle.read(32))
                rsize = int(round(rsize_f))
                total = int(round(total_f))
                if (rsize - 2) % 3 != 0 or rsize < 8 or intlen <= 0 or total < 1:
                    raise ValueError(f"{path} 中 {target} 相对 {center} 的类型 2 目录无效。")
                if start_addr + rsize * total + 3 != end_addr:
                    raise ValueError(f"{path} 中 {target} 相对 {center} 的段长度与目录不一致。")
                records = np.memmap(
                    path,
                    dtype="<f8",
                    mode="r",
                    offset=(start_addr - 1) * 8,
                    shape=(total, rsize),
                )
                found[key] = _Spk2Segment(
                    target=target,
                    center=center,
                    init=init,
                    intlen=intlen,
                    ncoef=(rsize - 2) // 3,
                    total=total,
                    records=records,
                )
            record = int(round(nxt))
    missing = [pair for pair in pairs if pair not in found]
    if missing:
        raise ValueError(f"{path} 缺少段：{missing}。")
    return tuple(found[pair] for pair in pairs)


def _chebyshev(coef: np.ndarray, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """切比雪夫多项式求值。

    Args:
        coef: 形状 ``(..., ncoef, 3)`` 的系数，末维是 x、y、z 三个分量。
        x: 形状 ``(...)`` 的归一化时间，可与 ``coef`` 的前缀维广播。

    Returns:
        多项式值与对 ``x`` 的导数，形状都是 ``(..., 3)``。
    """
    x = np.asarray(x, dtype=float)[..., None]
    t0 = np.ones_like(x)
    t1 = x
    p = coef[..., 0, :] * t0 + coef[..., 1, :] * t1
    u0 = np.zeros_like(x)
    u1 = np.ones_like(x)
    dp = coef[..., 1, :] * u1
    for j in range(2, coef.shape[-2]):
        t2 = 2.0 * x * t1 - t0
        p = p + coef[..., j, :] * t2
        u2 = 2.0 * t1 + 2.0 * x * u1 - u0
        dp = dp + coef[..., j, :] * u2
        t0, t1 = t1, t2
        u0, u1 = u1, u2
    return p, dp


#: 需要的 SPK 段，``(target, center)``。段序固定：月球、地心、地月系质心、十个天体。
_PAIRS: tuple[tuple[int, int], ...] = (
    (301, 3),
    (399, 3),
    (3, 0),
    (10, 0),
    (1, 0),
    (2, 0),
    (4, 0),
    (5, 0),
    (6, 0),
    (7, 0),
    (8, 0),
    (9, 0),
)
#: 外部天体在 :data:`_PAIRS` 中的段下标。
_BODY_PAIR_INDEX = np.array([0] + list(range(3, 12)))


class EpochEvaluation:
    """一批历元上的星历求值。

    记录系数按历元预先取出，之后每次求值只做切比雪夫递推。分裂历元下，历元
    = 整数秒节点 + 段内偏移，偏移在求值时才给出，单一双精度历元下偏移只能是 0，
    给出非零偏移会报错，不做静默忽略。
    归一化时间按 ``(历元 - mid) / radius`` 计算，节点与 mid 都是整数秒，差值
    先做减法再加偏移，偏移不与节点历元本身相加。
    由 :meth:`De430Ephemeris.epoch` 与 :meth:`De430Ephemeris.epoch_double` 构造。
    """

    def __init__(
        self,
        segments: Sequence[_Spk2Segment],
        node_et: np.ndarray,
        split: bool,
    ) -> None:
        node = np.asarray(node_et, dtype=float).reshape(-1)
        n = node.size
        ncoef_max = max(seg.ncoef for seg in segments)
        coef = np.zeros((n, len(segments), ncoef_max, 3))
        delta = np.empty((n, len(segments)))
        radius_all = np.empty((n, len(segments)))
        for k, seg in enumerate(segments):
            idx = seg.record_index(node)
            records = seg.records[idx]
            coef[:, k, : seg.ncoef, :] = records[:, 2:].reshape(n, 3, seg.ncoef).swapaxes(1, 2)
            delta[:, k] = node - records[:, 0]
            radius_all[:, k] = records[:, 1]
            if split:
                start = seg.init + idx * seg.intlen
                if np.any(node < start) or np.any(node + NODE_S > start + seg.intlen):
                    raise ValueError(
                        f"{seg.target} 相对 {seg.center} 的 2 天节点段跨记录边界或超出覆盖。"
                    )
        self._coef = coef
        self._delta = delta
        self._radius = radius_all
        self._split = split

    def _polynomials(self, offset_s: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
        """各段多项式的值（km）与对时间的导数（km/s），形状 ``(N, npairs, 3)``。"""
        if self._split:
            x = (self._delta + np.asarray(offset_s, dtype=float).reshape(-1, 1)) / self._radius
        else:
            if np.any(np.asarray(offset_s, dtype=float) != 0.0):
                raise ValueError("单一双精度历元求值不接受非零偏移，偏移只能用于分裂历元。")
            x = self._delta / self._radius
        if np.any(np.abs(x) > 1.0 + 1e-9):
            raise ValueError("历元超出记录覆盖。")
        p, dp = _chebyshev(self._coef, x)
        return p, dp / self._radius[..., None]

    @staticmethod
    def _geocentric(p: np.ndarray) -> np.ndarray:
        """各段多项式的值（km）按 SPICE 链式换算成外部天体的地心 J2000 位置（km）。"""
        earth = p[:, 1]
        ssb_to_earth = p[:, 2] + earth
        positions = p[:, _BODY_PAIR_INDEX] - ssb_to_earth[:, None, :]
        positions[:, 0] = p[:, 0] - earth
        return positions

    def positions(self, offset_s: np.ndarray | float = 0.0) -> np.ndarray:
        """外部天体的地心 J2000 位置，形状 ``(N, nb, 3)``，单位 LU。"""
        p, _ = self._polynomials(offset_s)
        return self._geocentric(p) / LU

    def states(self, offset_s: np.ndarray | float = 0.0) -> BodyStates:
        """外部天体的地心 J2000 位置与速度。"""
        p, dp = self._polynomials(offset_s)
        return BodyStates(self._geocentric(p) / LU, self._geocentric(dp) * (TU / LU))


class De430Ephemeris:
    """DE430 类型 2 记录上的地心 J2000 星历求值。

    记录按需从文件映射读取，加载只解析 DAF 摘要。链式与 SPICE ``spkezr``
    以 399 为传播原点时相同：月球 = (301 相对 3) - (399 相对 3)。
    其他天体 = (T 相对 0) - [(3 相对 0) + (399 相对 3)]。
    """

    def __init__(self, path: Path, segments: Sequence[_Spk2Segment]) -> None:
        self._path = path
        self._segments = tuple(segments)
        for seg in self._segments:
            offset = (seg.init - _GRID_ORIGIN_S) % _GRID_S
            if offset != 0.0 or seg.intlen % _GRID_S != 0.0:
                raise ValueError(
                    f"{path} 中 {seg.target} 相对 {seg.center} 的记录边界不在 "
                    "ET = (4k - 0.5) 天网格上，2 天节点段可能跨记录边界，"
                    "不能用于分裂历元求值。"
                )

    @classmethod
    def from_file(cls, path: str | os.PathLike[str]) -> De430Ephemeris:
        """打开 DE430 内核文件并解析类型 2 段目录。"""
        path = Path(path)
        return cls(path, _read_spk2_segments(path, _PAIRS))

    @property
    def path(self) -> Path:
        """内核文件路径。"""
        return self._path

    @property
    def coverage(self) -> tuple[float, float]:
        """全部段共同覆盖的 ET 区间，s。"""
        start = max(seg.init for seg in self._segments)
        end = min(seg.end for seg in self._segments)
        return start, end

    def epoch(self, node_et: np.ndarray | float) -> EpochEvaluation:
        """分裂历元求值器：整数秒节点加段内偏移。

        Args:
            node_et: 整数秒节点，标量或形状 ``(N,)``，须落在 2 天节点网格
                ET = (2m - 0.5) 天上。

        Returns:
            求值器，调用 ``positions(offset_s)`` 或 ``states(offset_s)`` 取值，
            偏移单位 s。
        """
        node = np.asarray(node_et, dtype=float)
        if node.ndim > 1 or not np.array_equal(node, np.round(node)):
            raise ValueError("节点历元必须是整数秒。")
        return EpochEvaluation(self._segments, node, True)

    def epoch_double(self, et_s: np.ndarray | float) -> EpochEvaluation:
        """单一双精度历元求值器。

        Args:
            et_s: TDB 秒，标量或形状 ``(N,)``。

        Returns:
            求值器，偏移只能为 0，给出非零偏移会报 ``ValueError``。
        """
        et = np.asarray(et_s, dtype=float)
        if et.ndim > 1:
            raise ValueError("历元必须是一维数组或标量。")
        return EpochEvaluation(self._segments, et, False)

    def evaluate_split(
        self, node_et: np.ndarray | float, offset_s: np.ndarray | float
    ) -> BodyStates:
        """分裂历元求值：历元 = 整数秒节点 + 段内偏移。

        Args:
            node_et: 整数秒节点，标量或形状 ``(N,)``。
            offset_s: 段内偏移，s，与节点广播后形状 ``(N,)``。

        Returns:
            外部天体的地心 J2000 位置与速度。
        """
        node, offset = np.broadcast_arrays(
            np.asarray(node_et, dtype=float), np.asarray(offset_s, dtype=float)
        )
        if node.ndim > 1:
            raise ValueError("节点历元必须是一维数组或标量。")
        evaluation = self.epoch(node)
        return evaluation.states(offset)

    def evaluate_double(self, et_s: np.ndarray | float) -> BodyStates:
        """单一双精度历元求值。

        Args:
            et_s: TDB 秒，标量或形状 ``(N,)``。

        Returns:
            外部天体的地心 J2000 位置与速度。
        """
        return self.epoch_double(et_s).states()


# ---------------------------------------------------------------------------
# 力模型
# ---------------------------------------------------------------------------


class _Geometry(NamedTuple):
    """力模型的公共几何量。"""

    bodies: np.ndarray  # (N, nb, 3)
    r2: np.ndarray  # |r|^2
    i3: np.ndarray  # 1/|r|^3
    d: np.ndarray  # r - R_b，(N, nb, 3)
    d2: np.ndarray  # |r - R_b|^2
    di3: np.ndarray  # 1/|r - R_b|^3


class PointMassForceModel:
    """地心 J2000 的点质量运动方程与变分方程。

    加速度含中心天体与每个外部天体的直接项和间接项::

        r'' = -mu_E r/|r|^3 - sum_b mu_b [(r - R_b)/|r - R_b|^3 + R_b/|R_b|^3]

    变分方程为 ``Phi' = A Phi``，``A = [[0, I], [-H, 0]]``，H 是势的 Hessian。
    外部天体的引力常数表作为构造参数传入，位置由调用方按同一列序给出。
    """

    def __init__(self, mu_earth: float, external_mu: Sequence[float] | np.ndarray) -> None:
        self.mu_earth = float(mu_earth)
        self.external_mu = np.asarray(external_mu, dtype=float).reshape(-1)

    def acceleration(self, r: np.ndarray, body_positions: np.ndarray) -> np.ndarray:
        """加速度，形状 ``(N, 3)``，单位 LU/TU^2。

        Args:
            r: 位置，形状 ``(N, 3)`` 或 ``(3,)``。
            body_positions: 外部天体位置，形状 ``(N, nb, 3)`` 或 ``(nb, 3)``。
        """
        r = np.atleast_2d(np.asarray(r, dtype=float))
        return -self._gradient(r, body_positions)

    def variational(self, r: np.ndarray, body_positions: np.ndarray) -> np.ndarray:
        """变分矩阵 ``A``，形状 ``(N, 6, 6)``，单位随状态导数的分量。"""
        r = np.atleast_2d(np.asarray(r, dtype=float))
        hess = self._hessian(r, body_positions)
        a = np.zeros((r.shape[0], 6, 6))
        a[:, :3, 3:] = np.eye(3)
        a[:, 3, 0] = -hess[:, 0]
        a[:, 4, 1] = -hess[:, 1]
        a[:, 5, 2] = -hess[:, 2]
        a[:, 3, 1] = a[:, 4, 0] = -hess[:, 3]
        a[:, 3, 2] = a[:, 5, 0] = -hess[:, 4]
        a[:, 4, 2] = a[:, 5, 1] = -hess[:, 5]
        return a

    def derivative(self, state: np.ndarray, body_positions: np.ndarray) -> np.ndarray:
        """状态导数 ``[v, a]``，形状 ``(N, 6)``。"""
        return self.rhs(np.atleast_2d(np.asarray(state, dtype=float)), body_positions)

    def rhs(self, augmented: np.ndarray, body_positions: np.ndarray) -> np.ndarray:
        """状态导数，形状 ``(N, 6)``。增广状态再给出 STM 导数，形状 ``(N, 42)``。

        增广状态的第 7 到 42 列是按行展开的 6x6 STM。
        """
        y = np.atleast_2d(np.asarray(augmented, dtype=float))
        n, width = y.shape
        if width not in (6, 42):
            raise ValueError(f"状态列数是 {width}，只支持 6 或 42。")
        r = y[:, :3]
        dy = np.empty_like(y)
        dy[:, :3] = y[:, 3:6]
        dy[:, 3:6] = -self._gradient(r, body_positions)
        if width == 42:
            hess = self._hessian(r, body_positions)
            phi = y[:, 6:].reshape(n, 6, 6)
            q0, q1, q2 = phi[:, 0], phi[:, 1], phi[:, 2]
            dphi = np.empty_like(phi)
            dphi[:, :3] = phi[:, 3:]
            dphi[:, 3] = -(hess[:, 0:1] * q0 + hess[:, 3:4] * q1 + hess[:, 4:5] * q2)
            dphi[:, 4] = -(hess[:, 3:4] * q0 + hess[:, 1:2] * q1 + hess[:, 5:6] * q2)
            dphi[:, 5] = -(hess[:, 4:5] * q0 + hess[:, 5:6] * q1 + hess[:, 2:3] * q2)
            dy[:, 6:] = dphi.reshape(n, 36)
        return dy

    def _geometry(self, r: np.ndarray, body_positions: np.ndarray) -> _Geometry:
        """加速度与 Hessian 共用的几何量。"""
        bodies = np.asarray(body_positions, dtype=float)
        if bodies.ndim == 2:
            bodies = bodies[None, :, :]
        if bodies.shape[1] != self.external_mu.size:
            raise ValueError(
                f"外部天体位置有 {bodies.shape[1]} 列，引力常数表有 {self.external_mu.size} 项。"
            )
        r2 = (r * r).sum(axis=1)
        d = r[:, None, :] - bodies
        d2 = (d * d).sum(axis=-1)
        return _Geometry(
            bodies=bodies,
            r2=r2,
            i3=1.0 / (r2 * np.sqrt(r2)),
            d=d,
            d2=d2,
            di3=1.0 / (d2 * np.sqrt(d2)),
        )

    def _gradient(self, r: np.ndarray, body_positions: np.ndarray) -> np.ndarray:
        """``g = mu_E r/|r|^3 + sum_b mu_b (d/|d|^3 + R_b/|R_b|^3)``，形状 ``(N, 3)``。"""
        geo = self._geometry(r, body_positions)
        mu = self.external_mu
        rb2 = (geo.bodies * geo.bodies).sum(axis=-1)
        rbi3 = 1.0 / (rb2 * np.sqrt(rb2))
        g = self.mu_earth * geo.i3[:, None] * r
        direct = (mu * geo.di3)[:, :, None] * geo.d
        indirect = (mu * rbi3)[:, :, None] * geo.bodies
        return g + (direct + indirect).sum(axis=1)

    def _hessian(self, r: np.ndarray, body_positions: np.ndarray) -> np.ndarray:
        """势的 Hessian，按 ``(xx, yy, zz, xy, xz, yz)`` 打包，形状 ``(N, 6)``。"""
        geo = self._geometry(r, body_positions)
        mu = self.external_mu
        i5 = 3.0 * geo.i3 / geo.r2
        di5 = 3.0 * geo.di3 / geo.d2
        x, y, z = r[:, 0], r[:, 1], r[:, 2]
        dx, dy, dz = geo.d[..., 0], geo.d[..., 1], geo.d[..., 2]
        hess = np.empty((r.shape[0], 6))
        hess[:, 0] = self.mu_earth * (geo.i3 - i5 * x * x) + (mu * (geo.di3 - di5 * dx * dx)).sum(
            axis=1
        )
        hess[:, 1] = self.mu_earth * (geo.i3 - i5 * y * y) + (mu * (geo.di3 - di5 * dy * dy)).sum(
            axis=1
        )
        hess[:, 2] = self.mu_earth * (geo.i3 - i5 * z * z) + (mu * (geo.di3 - di5 * dz * dz)).sum(
            axis=1
        )
        hess[:, 3] = -self.mu_earth * i5 * x * y - (mu * di5 * dx * dy).sum(axis=1)
        hess[:, 4] = -self.mu_earth * i5 * x * z - (mu * di5 * dx * dz).sum(axis=1)
        hess[:, 5] = -self.mu_earth * i5 * y * z - (mu * di5 * dy * dz).sum(axis=1)
        return hess


# ---------------------------------------------------------------------------
# 积分器
# ---------------------------------------------------------------------------

#: S46m 参考轨道在 ET 0 的地心 J2000 状态（研究包 pipeline/dm_presets.m），LU 与 LU/TU。
S46M_X0 = np.array(
    [
        -0.6805043026331493,
        -0.6174737104200044,
        -0.17584886400927677,
        0.8817764607677986,
        -0.8792646331217453,
        -0.40186450476018476,
    ]
)


class SegmentIntegration(NamedTuple):
    """一批完整 2 天节点段的积分结果。

    Attributes:
        states: 段末状态，形状 ``(N, 6)``，已合并 Kahan 补偿。
        stm: 段末 STM，形状 ``(N, 6, 6)``，不传播 STM 时为 None。
        samples: 保留宏步长末的状态，形状 ``(K, N, 6)``，未指定保留步时为 None。
        sample_stm: 保留宏步长末的 STM，形状 ``(K, N, 6, 6)``，未指定保留步或不传播 STM 时为 None。
    """

    states: np.ndarray
    stm: np.ndarray | None
    samples: np.ndarray | None
    sample_stm: np.ndarray | None


class BatchIntegrator:
    """固定步长 Gragg-Bulirsch-Stoer 外推积分器。

    区间在 2 天节点历元 ET = (2m - 0.5) 天处切开，每一段用分裂历元星历求值，
    各段内所有列一起推进。宏步长之间用 Kahan 补偿求和，中点递推只累加增量
    ``w = z - y``。研究包的设置是宏步长 0.125 天、子步序列 2、4、6、8、10
    （10 阶），单段 2 天 STM 的辛缺陷约 1e-15。
    """

    def __init__(
        self,
        force_model: PointMassForceModel,
        ephemeris: De430Ephemeris,
        macro_days: float = 0.125,
        sequence: Sequence[int] = (2, 4, 6, 8, 10),
    ) -> None:
        seq = tuple(int(n) for n in sequence)
        if (
            not seq
            or any(n < 1 for n in seq)
            or any(b <= a for a, b in zip(seq, seq[1:], strict=False))
        ):
            raise ValueError("子步序列必须是严格递增的正整数。")
        if not macro_days > 0.0:
            raise ValueError("宏步长天数必须为正。")
        self.force_model = force_model
        self.ephemeris = ephemeris
        self.macro_days = float(macro_days)
        self.sequence = seq

    def integrate(
        self, x0: np.ndarray, t0: float, t1: float, with_stm: bool = False
    ) -> tuple[np.ndarray, np.ndarray | None]:
        """从 ``t0`` 传播到 ``t1``，``t1 < t0`` 时后向积分。

        Args:
            x0: 初始状态，形状 ``(N, 6)`` 或 ``(6,)``，地心 J2000，LU 与 LU/TU。
            t0: 起始时刻，TU，从 J2000 TDB 起算。
            t1: 终止时刻，TU。
            with_stm: 是否同时传播 6x6 状态转移矩阵。

        Returns:
            终止状态 ``(N, 6)`` 与 STM ``(N, 6, 6)``。不传播 STM 时后者为 None。
        """
        x0 = np.atleast_2d(np.asarray(x0, dtype=float))
        if x0.ndim != 2 or x0.shape[1] != 6:
            raise ValueError(f"初始状态的形状是 {x0.shape}，应为 (N, 6) 或 (6,)。")
        y = self._augment(x0, with_stm)
        ylo = np.zeros_like(y)

        day = DAY_S / TU
        direction = float(np.sign(t1 - t0))
        max_piece = int(np.ceil(abs(t1 - t0) / (2.0 * day))) + 3
        t = t0
        pieces = 0
        while t != t1:
            pieces += 1
            if pieces > max_piece:
                raise RuntimeError("分段计数超出上限，节点分段逻辑有误。")
            # 含 t 的 2 天节点段：前向取下界，后向取上界减一。
            dd = (t / day + 0.5) / 2.0
            m = int(np.floor(dd)) if direction > 0 else int(np.ceil(dd)) - 1
            node_et, b = self._piece_end(m, t1, direction)
            if b != t1 and (b - t) * direction <= 0.0:
                # t 落在段末的舍入误差内，改取下一段。
                m += int(direction)
                node_et, b = self._piece_end(m, t1, direction)
            offset_s = t * TU - node_et
            epoch = self.ephemeris.epoch(node_et)
            n_macro = max(1, int(np.ceil(abs(b - t) / (self.macro_days * day) - 1e-9)))
            y, ylo, _ = self._gbs(epoch, offset_s, y + ylo, (b - t) / n_macro, n_macro)
            t = b
        y = y + ylo
        return y[:, :6], self._stm(y, with_stm)

    def integrate_segments(
        self,
        node_et: np.ndarray | float,
        x0: np.ndarray,
        with_stm: bool = False,
        keep: Sequence[int] | None = None,
    ) -> SegmentIntegration:
        """从各自的节点历元出发，把一批完整的 2 天节点段积分到段末。

        每段的起点是它自己的节点历元 ET = (2m - 0.5) 天，整批一起推进
        ``2 / macro_days`` 个宏步长，宏步长天数必须整除 2 天。

        Args:
            node_et: 节点历元，整数秒，标量或形状 ``(N,)``。
            x0: 各段起点的状态，形状 ``(N, 6)`` 或 ``(6,)``。
            with_stm: 是否同时传播 6x6 状态转移矩阵。
            keep: 需要保留的宏步长序号（从 1 起，严格递增），用于段内采样。None 表示不保留。

        Returns:
            段末状态、段末 STM 与保留步的状态、STM。
        """
        node = np.asarray(node_et, dtype=float).reshape(-1)
        x0 = np.atleast_2d(np.asarray(x0, dtype=float))
        if x0.ndim != 2 or x0.shape != (node.size, 6):
            raise ValueError(f"初始状态的形状是 {x0.shape}，应为 ({node.size}, 6) 或 (6,)。")
        node_days = NODE_S / DAY_S
        n_macro = round(node_days / self.macro_days)
        if abs(n_macro * self.macro_days - node_days) > 1e-9 * node_days:
            raise ValueError("宏步长天数必须整除 2 天的节点段。")
        steps = () if keep is None else tuple(int(s) for s in keep)
        if any(b <= a for a, b in zip(steps, steps[1:], strict=False)) or any(
            s < 1 or s > n_macro for s in steps
        ):
            raise ValueError(f"保留步必须是 1 到 {n_macro} 之间严格递增的宏步长序号。")
        y = self._augment(x0, with_stm)
        epoch = self.ephemeris.epoch(node)
        y, ylo, kept = self._gbs(epoch, 0.0, y, NODE_S / TU / n_macro, n_macro, steps)
        end = y + ylo
        samples = sample_stm = None
        if kept is not None:
            samples = kept[..., :6]
            sample_stm = self._stm(kept, with_stm)
        return SegmentIntegration(end[:, :6], self._stm(end, with_stm), samples, sample_stm)

    def rhs_at(self, t: float, y: np.ndarray) -> np.ndarray:
        """单一双精度历元下的状态导数，供变步长积分器使用。

        Args:
            t: 时刻，TU。
            y: 状态，形状 ``(N, 6)`` 或 ``(N, 42)``。

        Returns:
            状态导数，形状同 ``y``。
        """
        positions = self.ephemeris.evaluate_double(t * TU).positions
        return self.force_model.rhs(y, positions)

    @staticmethod
    def _augment(x0: np.ndarray, with_stm: bool) -> np.ndarray:
        """状态后接按行展开的 6x6 单位 STM，得到 42 列的增广状态。不传播 STM 时只复制。"""
        if not with_stm:
            return x0.copy()
        return np.concatenate([x0, np.tile(np.eye(6).reshape(36), (x0.shape[0], 1))], axis=1)

    @staticmethod
    def _stm(y: np.ndarray, with_stm: bool) -> np.ndarray | None:
        """从增广状态取出按行展开的 6x6 STM，形状 ``(..., 6, 6)``。不传播 STM 时为 None。"""
        return y[..., 6:].reshape(*y.shape[:-1], 6, 6) if with_stm else None

    @staticmethod
    def _piece_end(m: int, t1: float, direction: float) -> tuple[float, float]:
        """节点段 ``m`` 的节点历元（整数秒）与本段内这一片的终点，TU。"""
        node_et = (2 * m - 0.5) * DAY_S
        if direction > 0:
            return node_et, min(t1, (node_et + NODE_S) / TU)
        return node_et, max(t1, node_et / TU)

    def _rhs(
        self, epoch: EpochEvaluation, offset_s: float, tau: float, y: np.ndarray
    ) -> np.ndarray:
        """片内本地时间 ``tau``（TU）处的状态导数。"""
        return self.force_model.rhs(y, epoch.positions(offset_s + tau * TU))

    def _gbs(
        self,
        epoch: EpochEvaluation,
        offset_s: float,
        y: np.ndarray,
        h: float,
        n_macro: int,
        keep: Sequence[int] | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        """一个节点段内推进 ``n_macro`` 个宏步长，每步 ``h``（TU，负值后向）。

        返回宏步长结束时的状态高位部分与 Kahan 补偿的低位部分。``keep`` 给出时，
        另返回这些宏步长末的高低位合并结果（``y + ylo``），形状 ``(len(keep), N, width)``。
        """
        seq = self.sequence
        ylo = np.zeros_like(y)
        wanted = () if keep is None else tuple(keep)
        kept = np.empty((len(wanted), *y.shape)) if wanted else None
        for s in range(n_macro):
            tau0 = s * h
            f0 = self._rhs(epoch, offset_s, tau0, y)
            prev: list[np.ndarray] = []
            for j, n in enumerate(seq):
                hh = h / n
                wm = np.zeros_like(y)
                w = hh * f0
                for m in range(1, n):
                    wn = wm + (2.0 * hh) * self._rhs(epoch, offset_s, tau0 + m * hh, y + w)
                    wm, w = w, wn
                cur = [0.5 * (w + wm + hh * self._rhs(epoch, offset_s, tau0 + h, y + w))]
                for k in range(1, j + 1):
                    ratio = (seq[j] / seq[j - k]) ** 2
                    cur.append(cur[k - 1] + (cur[k - 1] - prev[k - 1]) / (ratio - 1))
                prev = cur
            inc = prev[-1] + ylo
            ynew = y + inc
            ylo = inc - (ynew - y)
            y = ynew
            if kept is not None and (s + 1) in wanted:
                kept[wanted.index(s + 1)] = y + ylo
        return y, ylo, kept


# ---------------------------------------------------------------------------
# 自检
# ---------------------------------------------------------------------------

_SYMPLECTIC_J = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])


@dataclass(frozen=True)
class SelfTestCheck:
    """自检的一项：名称、说明、实测值、判据与结论。"""

    name: str
    description: str
    value: float
    criterion: str
    passed: bool


@dataclass(frozen=True)
class SelfTestReport:
    """自检结果：逐项实测值与判定。"""

    checks: tuple[SelfTestCheck, ...]

    @property
    def passed(self) -> bool:
        """全部检查项都通过。"""
        return all(check.passed for check in self.checks)

    def render(self) -> str:
        """逐项输出实测值与判定，末行给出总结论。"""
        lines = [
            f"{check.description}：{check.value:.6g}（判据 {check.criterion}）"
            f"{'通过' if check.passed else '失败'}"
            for check in self.checks
        ]
        lines.append("自检结论：" + ("全部通过" if self.passed else "存在失败项"))
        return "\n".join(lines)


def default_de430_path() -> Path:
    """默认 DE430 内核路径：``SPICE_KERNEL_DIR`` 下的 ``de430.bsp``，未设时取仓库 ``kernels/``。"""
    kernel_dir = Path(
        os.environ.get("SPICE_KERNEL_DIR", Path(__file__).resolve().parents[2] / "kernels")
    )
    return kernel_dir / "de430.bsp"


def run_selftest(kernel_path: str | os.PathLike[str] | None = None) -> SelfTestReport:
    """运行研究包 ``dm_selftest`` 的六项检查，返回逐项实测值与判定。

    六项检查是：分裂历元与单一双精度历元的星历一致性、10 天传播与独立变步长
    积分器对比、两种 GBS 设置对比、STM 辛性与有限差分对照、前后向往返、10 天
    内的月心距范围。月心距与往返两项各按上下界拆成两条。

    Args:
        kernel_path: DE430 内核路径，缺省取 :func:`default_de430_path`。

    Returns:
        自检结果，每项含实测值、判据与是否通过。
    """
    ephemeris = De430Ephemeris.from_file(
        default_de430_path() if kernel_path is None else kernel_path
    )
    force = PointMassForceModel(MU_EARTH, EXTERNAL_MU)
    gbs = BatchIntegrator(force, ephemeris)
    day = DAY_S / TU
    checks: list[SelfTestCheck] = []

    def add(
        name: str,
        description: str,
        value: float | np.floating[Any],
        criterion: str,
        passed: bool | np.bool_,
    ) -> None:
        checks.append(SelfTestCheck(name, description, float(value), criterion, bool(passed)))

    # 1. 分裂历元与单一双精度历元在 J2000 附近一致。
    node = (2.0 * np.arange(-5, 6) - 0.5) * DAY_S
    offset = 0.7 * DAY_S
    split = ephemeris.evaluate_split(node, offset)
    double = ephemeris.evaluate_double(node + offset)
    rel = np.max(
        np.abs(split.positions - double.positions) / np.maximum(np.abs(double.positions), 1e-3)
    )
    add(
        "eph_split_vs_double",
        "星历：分裂历元与单一双精度历元的最大相对差",
        rel,
        "< 1e-14",
        rel < 1e-14,
    )
    moon = ephemeris.evaluate_double(0.0).positions[0, 0]
    moon_km = float(np.linalg.norm(moon) * LU)
    add(
        "moon_distance_j2000_km",
        "星历：J2000 时的月心距，km",
        moon_km,
        "402449 ± 1",
        abs(moon_km - 402449.0) <= 1.0,
    )

    # 2. S46m 初值积分 10 天：GBS 与独立变步长积分器对比。
    t1 = 10.0 * day
    x1, phi = gbs.integrate(S46M_X0, 0.0, t1, with_stm=True)
    assert phi is not None
    sol = solve_ivp(
        lambda t, y: gbs.rhs_at(t, y[None, :])[0],
        (0.0, t1),
        S46M_X0,
        method="DOP853",
        rtol=2.3e-14,
        atol=1e-16,
        max_step=0.05,
    )
    if not sol.success:
        raise RuntimeError(f"变步长积分器未收敛：{sol.message}")
    diff_km = np.linalg.norm(x1[0, :3] - sol.y[:3, -1]) * LU
    add(
        "gbs_vs_variable_step_km",
        "10 天：GBS 与 DOP853 的位置差，km",
        diff_km,
        "< 1e-6",
        diff_km < 1e-6,
    )

    # 3. 两种 GBS 设置（10 阶 3 小时与 12 阶 4 小时）对比。
    gbs12 = BatchIntegrator(force, ephemeris, macro_days=1.0 / 6.0, sequence=(2, 4, 6, 8, 10, 12))
    x1b, _ = gbs12.integrate(S46M_X0, 0.0, t1)
    settings_km = np.linalg.norm(x1[0, :3] - x1b[0, :3]) * LU
    add(
        "gbs_settings_km",
        "10 天：10 阶 3 小时与 12 阶 4 小时的 GBS 位置差，km",
        settings_km,
        "<= 1e-8",
        settings_km <= 1e-8,
    )

    # 4. STM 辛，且与有限差分一致。
    stm = phi[0]
    defect = np.linalg.norm(stm.T @ _SYMPLECTIC_J @ stm - _SYMPLECTIC_J) / np.linalg.norm(stm) ** 2
    add("stm_symplectic_rel", "STM：10 天相对辛缺陷", defect, "<= 1e-14", defect <= 1e-14)
    h = 1e-7
    e = np.zeros(6)
    e[3] = h
    xp, _ = gbs.integrate(S46M_X0 + e, 0.0, t1)
    xm, _ = gbs.integrate(S46M_X0 - e, 0.0, t1)
    fd = np.linalg.norm((xp[0] - xm[0]) / (2.0 * h) - stm[:, 3]) / np.linalg.norm(stm[:, 3])
    add("stm_vs_finite_diff", "STM：第 4 列与中心差分的相对差", fd, "< 1e-6", fd < 1e-6)

    # 5. 前向再后向回到起点。
    x0b, _ = gbs.integrate(x1, t1, 0.0)
    round_trip_km = np.linalg.norm(x0b[0, :3] - S46M_X0[:3]) * LU
    add(
        "round_trip_km",
        "前向 10 天再后向 10 天：回到起点的位置差，km",
        round_trip_km,
        "<= 1e-8",
        round_trip_km <= 1e-8,
    )

    # 6. 10 天内的月心距范围。
    ts = np.linspace(0.0, t1, 41)
    x = S46M_X0.copy()
    distances = [float(np.linalg.norm(x[:3] - moon) * LU)]
    for k in range(1, ts.size):
        x, _ = gbs.integrate(x, ts[k - 1], ts[k])
        moon_k = ephemeris.evaluate_double(ts[k] * TU).positions[0, 0]
        distances.append(float(np.linalg.norm(x[0, :3] - moon_k) * LU))
    add(
        "moon_distance_min_km",
        "S46m：10 天内月心距最小值，km",
        min(distances),
        ">= 42000",
        min(distances) >= 42000.0,
    )
    add(
        "moon_distance_max_km",
        "S46m：10 天内月心距最大值，km",
        max(distances),
        "<= 50000",
        max(distances) <= 50000.0,
    )

    return SelfTestReport(tuple(checks))


def main(argv: Sequence[str] | None = None) -> int:
    """命令行入口：``--selftest`` 运行自检并打印逐项结果，全部通过返回 0。"""
    parser = argparse.ArgumentParser(description="星历 DRO 数值内核自检（#990）。")
    parser.add_argument("--selftest", action="store_true", help="运行研究包 dm_selftest 的六项检查")
    parser.add_argument(
        "--kernel", default=None, help="DE430 内核路径，缺省取 SPICE_KERNEL_DIR 下的 de430.bsp"
    )
    args = parser.parse_args(argv)
    if not args.selftest:
        parser.error("当前只有 --selftest 一项功能。")
    report = run_selftest(args.kernel)
    print(report.render())
    return 0 if report.passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
