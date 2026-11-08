"""轨道分类学分类器（orbit taxonomy classify）。

43 标签词汇见 ``labels.py``；本模块实现“给一条轨迹推断周期族标签或
轨道类别”的解析判据。词汇采自 STK 未发布 CODE 组件，**判据为
e2m2e 自定**——无公开出处可抄，全部阈值与级联顺序的权威记录是
ADR 0042 与 ADR 0068，测试以随包 baseline 数据集为回归锚点。

输入两种形态（ADR 0042 决策 2）：

- 整条周期轨迹（``states`` n≥2，覆盖一个周期、首末闭合）——按输入
  原样消费，不重传播；
- 最小形态（``states`` (1,6) + ``period``——轨道族成员的仓库存储
  形态）——内部传播一个周期物化轨迹后统一处理。

判据级联（顺序即优先序，ADR 0042 决策 3）：

1. ``periodicity="quasi-periodic"`` → unclassified（合法输出非失败）。
2. **月心分支**（平面或空间）：绕月净卷绕 ≈ ±2π、月心最大半径 ≤
   ρ_SOI = μ^(2/5)（Chebotarev 口径，Primer §5.4.2）、且月心顺逆可判
   （近月点 h_z 非退化）。SOI 展布闸把深近月 NRHO 端成员（绕月但展布
   超 SOI）留给平动点分支。逆行按 ρ_max 分 low_retrograde /
   distant_retrograde；顺行分 distant_prograde / low_prograde（东西 =
   月心会合系近月点方向半平面，
   +y 朝月球公转方向为东）。空间且 SOI 内但月心判据不可判（近月点
   h_z≈0，如极轨/近极地，或面内投影卷绕退化）的输入不进入任何平动点
   分支，显式 unclassified("moon_centered_indeterminate")；卷绕共线 L
   点的空间轨道仍走共线分支。
3. **L4/L5 分支**：平面轨道绕 L4 或 L5 净卷绕 ≈ ±2π：T/T_moon > 2 →
   longperiod_l{4,5}，否则 shortperiod_l{4,5}。
4. **共线平动点分支**：绕某共线 L 净卷绕，或（深近月端成员不卷绕
   任何 L 的回退路径）三维且有 x-z 面垂直穿越、距共线 L 足够近。
   侧别（L1/L2/L3）由轨迹时间平均 x 相对月球的符号定（L3 另加
   x̄ < -0.5 闸）。族形态按穿越几何：

   - 三维、每周期 ≥2 次法向速度主导的 z=0 面穿越（|vz| ≥ 3·面内速度
     大小，且交点在共线点 0.1 邻域内）→ vertical（先于下面的 halo/axial
     判定：vertical 轨道的面内投影是小椭圆，常同时带 2 次垂直 x-z 面
     穿越，仅按 y=0 面计数会误归 halo）；
   - x-z 面垂直穿越（穿越处 vx≈vz≈0）每周期 2/4/6 次 → halo /
     butterfly / dragonfly（南北 = vy<0 穿越处的 z 符号）；
   - 三维、有 x-z 面穿越但非垂直（axial 族种子 vz≠0）→ axial；
   - 平面且垂直穿越 → lyapunov。

5. **共振分支**：绕质心净卷绕 ≈ ±2π，结合带符号净卷绕圈数与
   ``T/T_moon`` 推出带符号惯性圈数比 ``n = 1 + w·T_moon/T``。
   ``|n|`` 与 11 个比值通约时返回 resonant_p_q，方向修饰取 ``n`` 的
   符号（``n < 0`` 为逆行），见 :class:`ResonanceDirection`。
6. 其余 → unclassified("no_matching_label")。

类别分支（ADR 0068 决策 2）：``frame="gcrs_km"`` 的输入不进入上述
周期族级联，也不要求周期闭合。类别判据用密切根数，先比较全程最小
月心距与最小地心距决定环月类或近地类，再按固定优先序判 ELFO、低月
轨与远月轨，或高椭圆、低地与中地轨道。输入须随状态提供等长的月球
GCRS 状态与时间序列；缺少任一项按非法输入失败。

多标签：月心/L4/L5 命中且周期同时通约 → 追加 resonant 标签
（primary 取月心/L4/L5 族）。月心/L4/L5 的辅助标签仍使用原
``T/T_moon`` 通约语义；绕质心主分支使用卷绕感知的惯性圈数比。设计侧族
↔ 分类标签的映射与入库冲突策略见 ADR 0042 映射表，落在
catalog_ingest 模块。
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from functools import lru_cache
from typing import cast

import numpy as np

from ...data.catalog.terminology import (
    ORBIT_CLASSES,
    TAXONOMY_BY_CANONICAL,
    Hemisphere,
    ResonanceDirection,
    TaxonomyLabel,
)
from ...data.constants import MOON, SECONDS_PER_JULIAN_YEAR, Datum
from ...status import ConvergenceState, FailureCause, ResultStatus
from ..dynamics import CR3BP_Dynamics
from ..dynamics.cr3bp_system import CR3BP_System

__all__ = ["TaxonomyResult", "classify_orbit"]

#: 绕天体/平动点净卷绕判据：|Δθ| ≥ 1.5π 视为环绕一周。
_WINDING_GATE = 1.5 * math.pi

#: 月心分支的展布闸指数：ρ_max ≤ μ^(2/5)（Chebotarev SOI）。
_SOI_EXPONENT = 0.4

#: 月心族 low/distant 分界（无量纲 ≈11917 km，ADR 0068 决策 5）。
#: 顺行与逆行共用同一阈值；低月轨类别也按该值折算公里。
_LOW_MOON_RHO_MAX_DU = 0.031

#: LEO 与 MEO 的远地点高度分界（km，ADR 0068 决策 2 的约定值）。
_LEO_APOGEE_ALTITUDE_MAX_KM = 2000.0

#: HEO 判据的偏心率门槛（Vallado 2013 常用口径）。ADR 0068 允许按
#: 远地点高度或偏心率标定，本实现取偏心率，避免与 MEO 的高度分档
#: 互相覆盖。
_HEO_ECCENTRICITY_GATE = 0.25

#: ELFO 判据的判据级门槛（ADR 0068 决策 2）。设计侧 3000 km 半长轴、
#: 75° 倾角、200 km 近月点高度的成员实测 e≈0.354、i≈75°、rp≈1938 km，
#: 一天弧段的 ω 长期漂移约 9°/年，十天弧段约 0.4°/年。
_ELFO_ECCENTRICITY_MIN = 0.2
_ELFO_INCLINATION_RANGE_DEG = (55.0, 125.0)
_ELFO_PERILUNE_ALTITUDE_MAX_KM = 2000.0
_ELFO_AOP_SECULAR_MAX_DEG_PER_YEAR = 30.0

#: 月重力场参考半径（km），取数据层 MOON 常数（GRGM900C），与设计侧
#: ELFO 管线的近月点高度口径一致。
_MOON_REFERENCE_RADIUS_KM = cast(float, MOON.gravity_ref_radius_km)

#: 高度分档的浮点容差（km），只吸收同一物理边界的舍入噪声。
_ALTITUDE_TOL_KM = 1e-6

#: 分类器支持的输入帧。会合系无量纲是既有 CR3BP 口径；gcrs_km 为
#: 地心惯性位置速度（km、km/s）。
_FRAME_SYNODIC_ND = "synodic_barycentric_nd"
_FRAME_GCRS_KM = "gcrs_km"
_FRAMES = frozenset((_FRAME_SYNODIC_ND, _FRAME_GCRS_KM))

_ORBIT_CLASSES = frozenset(ORBIT_CLASSES)

#: L4/L5 长短周期分界：T/T_moon > 2 为长周期（baseline：spo≈1.05、lpo≈3.36）。
_LONGPERIOD_T_RATIO = 2.0

#: 平面判据：全程 |z| 最大值（平面族是会合系不变流形，传播后严格为 0；
#: 三维族最小 z 振幅 ≈6.5e-4）。
_PLANAR_Z_MAX = 1e-7

#: 垂直穿越判据：穿越处横向速度 |vx|、|vz|（y=0 面）或 |vx|、|vy|
#: （z=0 面）。halo/lyapunov 穿越处理论为 0；axial 族种子 vz ≥ 1e-3。
_PERP_V_GATE = 5e-4

#: vertical 判据：z=0 面穿越处法向速度与面内速度之比的门限。垂直
#: Lyapunov 轨道在穿越点近乎竖直通过（|vz| 远大于面内速度），其面内
#: 速度随振幅增长，绝对速度门限在高振幅侧必然失效（#864）。标定：vertical
#: 族实测比值随振幅单调降（L1 5000 km 约 116、60000 km 约 7.8；L2
#: 60000 km 约 5.1），baseline 的 halo/NRHO/axial 全体成员最大 2.26。
_VERTICAL_CONE_RATIO = 3.0

#: vertical 判据的锚定闸：法向主导的 z=0 面穿越点还须落在共线点邻域内
#: （无量纲会合系）。vertical 族在交点处经过 x 轴，到 L 的距离随振幅
#: 缓增（60000 km 时 L1 约 0.017、L2 约 0.021，判据级合成曲线约 0.058）；
#: 极轨月心轨道虽同样竖直穿过 z=0 面，但交点距 L1 约 0.16，不得贴平动点
#: 族标签（#707 的月心不可判闸优先于共线回退）。
_VERTICAL_ANCHOR_GATE = 0.1

#: 共振通约容差：主分支按惯性圈数比比较，辅助分支为 T/T_moon = q/p。
_RESONANCE_TOL = 0.01

#: L1/L3 侧别闸：时间平均 x < -0.5 归 L3（L1 族 x̄ ≥ -0.15）。
_L3_MEAN_X_GATE = -0.5

#: L4/L5 分支的局域化闸：轨道到三角平动点的最小距离（spo/lpo 实测
#: ≤0.095；远距绕地圆虽把 L4 圈在内但距离 ≥0.6，不得误入）。
_TRIANGULAR_EXTENT_GATE = 0.15
#: 三角族还必须保持在三角平动点邻域的质心尺度内；大振幅偏心 RO
#: 可能瞬时掠过 L4/L5，但不应因此覆盖其主共振标签。
_TRIANGULAR_BARYCENTRIC_GATE = 1.5
#: 共线分支的轨道-共线 L 最小距离闸（卷绕与回退路径共用；深近月
#: NRHO 端约 0.17，远距绕地圆大于 0.6 不得误入）。
_COLLINEAR_EXTENT_GATE = 0.25

#: 最小形态内部传播的每周期采样点数。
_N_SAMPLES = 720

#: 轨迹闭合判据（首末状态差的相对范数）。
_CLOSURE_TOL = 1e-5

_RESONANCES: tuple[tuple[int, int], ...] = (
    (1, 1),
    (1, 2),
    (1, 3),
    (1, 4),
    (2, 1),
    (3, 1),
    (3, 2),
    (3, 4),
    (2, 3),
    (4, 1),
    (4, 3),
)


@dataclass(frozen=True)
class TaxonomyResult:
    """分类结果（状态契约：status/cause/message 三元组）。

    unclassified 是合法输出（labels 为空 + unclassified_reason），
    不是失败；失败（非法输入、最小形态传播失败）走 FAILED 状态。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    labels: tuple[TaxonomyLabel, ...] = ()
    unclassified_reason: str | None = None
    orbit_class: str | None = None
    diagnostics: dict[str, float | int | str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)

    @property
    def primary(self) -> TaxonomyLabel | None:
        """主标签（多标签时取第一项）。"""
        return self.labels[0] if self.labels else None

    @property
    def canonical_labels(self) -> tuple[str, ...]:
        """规范字符串形式的标签序列（序列化键，MCP/catalog 用）。"""
        return tuple(label.canonical for label in self.labels)


@lru_cache(maxsize=4)
def _default_dynamics(mu: float) -> CR3BP_Dynamics:
    """按 μ 缓存的默认地月 CR3BP 动力学（最小形态传播用）。"""
    return CR3BP_Dynamics(CR3BP_System(mu=mu, primary="earth", secondary="moon"))


@lru_cache(maxsize=4)
def _libration_points(mu: float) -> dict[int, np.ndarray]:
    """五平动点位置（解析求根并按 μ 缓存）。"""
    system = CR3BP_System(mu=mu, primary="earth", secondary="moon")
    points = system.compute_libration_points()
    return {int(point.name[1]): np.asarray(pos, dtype=float) for point, pos in points.items()}


def _auxiliary_resonance_label(t_ratio: float) -> TaxonomyLabel | None:
    """为月心/L4/L5 多标签保留原 ``T/T_moon = q/p`` 语义。"""
    best: tuple[float, tuple[int, int]] | None = None
    for p, q in _RESONANCES:
        gap = abs(t_ratio - q / p)
        if gap < _RESONANCE_TOL and (best is None or gap < best[0]):
            best = (gap, (p, q))
    if best is None:
        return None
    return TAXONOMY_BY_CANONICAL[f"resonant_{best[1][0]}_{best[1][1]}"]


def _resonance_label(t_ratio: float, winding: float) -> TaxonomyLabel | None:
    """按质心净卷绕推断恒星共振标签与方向。

    ``w = round(winding / (2π))`` 为带符号净卷绕圈数；带符号惯性
    圈数比为 ``n = 1 + w / (T/T_moon)``。``|n|`` 与 11 个比值通约时
    返回 resonant_p_q，方向修饰取 ``n`` 的符号：``n > 0`` 顺行，
    ``n < 0`` 逆行。月心/L4/L5 的辅助多标签不调用本函数，以保留其
    共转小环周期的旧语义。
    """
    winding_count = round(winding / (2.0 * math.pi))
    if winding_count == 0:
        return None
    inertial_ratio = 1.0 + winding_count / t_ratio
    magnitude = abs(inertial_ratio)
    best: tuple[float, tuple[int, int]] | None = None
    for p, q in _RESONANCES:
        gap = abs(magnitude - p / q)
        if gap < _RESONANCE_TOL and (best is None or gap < best[0]):
            best = (gap, (p, q))
    if best is None:
        return None
    direction = (
        ResonanceDirection.RETROGRADE if inertial_ratio < 0.0 else ResonanceDirection.PROGRADE
    )
    return replace(
        TAXONOMY_BY_CANONICAL[f"resonant_{best[1][0]}_{best[1][1]}"],
        resonance_direction=direction,
    )


@dataclass
class _Features:
    """一个周期轨迹的分类特征（全部无量纲会合系量）。"""

    t_ratio: float
    winding_moon: float
    winding_earth: float
    windings_l: dict[int, float]
    rho_max: float
    z_abs_max: float
    mean_x_rel_moon: float
    moon_prograde: bool | None  # None = 近月点处 h_z≈0（不判月心顺逆）
    perilune_azimuth: float  # 月心会合系近月点方向角（弧度，(-π, π]）
    crossings_y0: list[np.ndarray]  # y=0 面穿越状态（线性内插）
    perp_y0: list[np.ndarray]  # 其中垂直穿越（|vx|、|vz| 均小于门）的子集
    perp_z0: list[np.ndarray]  # z=0 面垂直穿越（|vx|、|vy| 均小于门）
    vertical_z0: list[np.ndarray]  # 法向速度主导的 z=0 面穿越（vertical 判据）
    min_collinear_dist: float
    min_triangular_dist: float


def _winding(pos: np.ndarray, center_x: float, center_y: float) -> float:
    """绕 (center_x, center_y) 的净方位角变化（解卷绕）。"""
    theta = np.unwrap(np.arctan2(pos[:, 1] - center_y, pos[:, 0] - center_x))
    return float(theta[-1] - theta[0])


def _crossings(states: np.ndarray, axis: int) -> list[np.ndarray]:
    """``axis`` 分量变号处的线性内插穿越状态。

    ``axis=1`` 为 y=0（x-z 面）穿越；``axis=2`` 为 z=0（轨道面）穿越。
    周期轨迹首末点重复落在同一穿越上（如 halo 种子 y(0)=y(T)=0），
    末段（内插分数 >0.999）按周期重复丢弃，避免重复计数。
    """
    values = states[:, axis]
    crossed: list[np.ndarray] = []
    for k in np.where(np.diff(np.sign(values)) != 0)[0]:
        frac = -values[k] / (values[k + 1] - values[k])
        if frac > 0.999:
            continue
        crossed.append(states[k] + frac * (states[k + 1] - states[k]))
    return crossed


def _extract_features(states: np.ndarray, period: float, mu: float) -> _Features:
    pos = states[:, :3]
    moon_x = 1.0 - mu
    rel = pos - np.array([moon_x, 0.0, 0.0])
    rho = np.linalg.norm(rel, axis=1)
    l_positions = _libration_points(mu)

    perilune = int(np.argmin(rho))
    h_z = float(rel[perilune, 0] * states[perilune, 4] - rel[perilune, 1] * states[perilune, 3])
    crossings_y0 = _crossings(states, 1)
    perp_y0 = [s for s in crossings_y0 if abs(s[3]) < _PERP_V_GATE and abs(s[5]) < _PERP_V_GATE]
    crossings_z0 = _crossings(states, 2)
    perp_z0 = [s for s in crossings_z0 if abs(s[3]) < _PERP_V_GATE and abs(s[4]) < _PERP_V_GATE]
    vertical_z0 = [
        s
        for s in crossings_z0
        if abs(s[5]) >= _VERTICAL_CONE_RATIO * math.hypot(s[3], s[4])
        and min(float(np.linalg.norm(s[:3] - l_positions[point])) for point in (1, 2, 3))
        <= _VERTICAL_ANCHOR_GATE
    ]
    return _Features(
        t_ratio=period / (2.0 * math.pi),
        winding_moon=_winding(pos, moon_x, 0.0),
        winding_earth=_winding(pos, 0.0, 0.0),
        windings_l={point: _winding(pos, lp[0], lp[1]) for point, lp in l_positions.items()},
        rho_max=float(rho.max()),
        z_abs_max=float(np.abs(pos[:, 2]).max()),
        mean_x_rel_moon=float(np.mean(pos[:, 0]) - moon_x),
        moon_prograde=(None if abs(h_z) < 1e-12 else h_z > 0.0),
        perilune_azimuth=float(np.arctan2(rel[perilune, 1], rel[perilune, 0])),
        crossings_y0=crossings_y0,
        perp_y0=perp_y0,
        perp_z0=perp_z0,
        vertical_z0=vertical_z0,
        min_collinear_dist=min(
            float(np.min(np.linalg.norm(pos - l_positions[point], axis=1))) for point in (1, 2, 3)
        ),
        min_triangular_dist=min(
            float(np.min(np.linalg.norm(pos - l_positions[point], axis=1))) for point in (4, 5)
        ),
    )


def _diagnostics(f: _Features, mu: float, reason: str | None) -> dict[str, float | int | str]:
    diag: dict[str, float | int | str] = {
        "t_over_t_moon": round(f.t_ratio, 6),
        "winding_moon": round(f.winding_moon, 3),
        "winding_earth": round(f.winding_earth, 3),
        "rho_max": round(f.rho_max, 6),
        "soi_moon": round(mu**_SOI_EXPONENT, 6),
        "z_abs_max": float(f.z_abs_max),
        "mean_x_rel_moon": round(f.mean_x_rel_moon, 6),
        "n_crossings_y0": len(f.crossings_y0),
        "n_perp_crossings_y0": len(f.perp_y0),
        "n_perp_crossings_z0": len(f.perp_z0),
        "n_vertical_crossings_z0": len(f.vertical_z0),
    }
    if reason is not None:
        diag["unclassified_reason"] = reason
    return diag


def _ok(labels: list[TaxonomyLabel], f: _Features, mu: float) -> TaxonomyResult:
    return TaxonomyResult(
        ConvergenceState.CONVERGED,
        FailureCause.NONE,
        "ok",
        labels=tuple(labels),
        diagnostics=_diagnostics(f, mu, None),
    )


def _unclassified(reason: str, f: _Features, mu: float) -> TaxonomyResult:
    return TaxonomyResult(
        ConvergenceState.CONVERGED,
        FailureCause.NONE,
        "ok",
        unclassified_reason=reason,
        diagnostics=_diagnostics(f, mu, reason),
    )


def _classify_features(f: _Features, mu: float) -> TaxonomyResult:
    """对已提取特征执行判据级联。"""
    planar = f.z_abs_max <= _PLANAR_Z_MAX
    soi = mu**_SOI_EXPONENT
    wind_moon = abs(f.winding_moon) >= _WINDING_GATE

    moon_local = f.rho_max <= soi
    # 2. 月心分支（平面或空间，#707）：绕月、展布在 SOI 内、顺逆可判
    #    （近月点 h_z 非退化）时不强贴；SOI 展布闸把深近月 NRHO 端成员
    #    （绕月但展布超 SOI）留给平动点分支。
    if wind_moon and moon_local and f.moon_prograde is not None:
        labels: list[TaxonomyLabel] = []
        if f.moon_prograde is False:
            key = "low_retrograde" if f.rho_max <= _LOW_MOON_RHO_MAX_DU else "distant_retrograde"
            labels.append(TAXONOMY_BY_CANONICAL[key])
        else:
            if f.rho_max > _LOW_MOON_RHO_MAX_DU:
                labels.append(TAXONOMY_BY_CANONICAL["distant_prograde"])
            else:
                east = 0.0 < f.perilune_azimuth < math.pi
                labels.append(
                    TAXONOMY_BY_CANONICAL[
                        "low_prograde_eastern" if east else "low_prograde_western"
                    ]
                )
        resonance = _auxiliary_resonance_label(f.t_ratio)
        if resonance is not None:
            labels.append(resonance)
        return _ok(labels, f, mu)

    # 2b. 空间且 SOI 内但月心判据不可判（#707）：近月点 h_z≈0（极轨/
    #     近极地）或面内投影卷绕退化的输入显式 unclassified，不得落入
    #     共线分支误标；卷绕共线 L 的空间轨道（如完全在 SOI 内的小型
    #     halo）不在此拦截，留给共线分支。vertical 族在 L1/L2 附近的面内
    #     投影不绕任何共线点，低振幅段整段落在 SOI 球内（#864；60000 km
    #     包络边缘的 rho_max 约 0.188 已略超 ρ_SOI，那些成员不经本闸而
    #     直接走共线分支），按垂直 z=0 面穿越与共线邻域两项放行。卷绕
    #     月球的空间轨道（如极轨）即使穿越也竖直，仍按本闸显式未分类。
    vertical_exempt = len(f.vertical_z0) >= 2 and abs(f.winding_moon) < _WINDING_GATE
    if (
        not planar
        and moon_local
        and not any(abs(f.windings_l[point]) >= _WINDING_GATE for point in (1, 2, 3))
        and not vertical_exempt
    ):
        return _unclassified("moon_centered_indeterminate", f, mu)

    # 3. L4/L5 分支：平面、绕三角平动点一周且局域在其邻域内。
    if planar:
        for point in (4, 5):
            if (
                abs(f.windings_l[point]) >= _WINDING_GATE
                and f.min_triangular_dist <= _TRIANGULAR_EXTENT_GATE
                and f.rho_max <= _TRIANGULAR_BARYCENTRIC_GATE
            ):
                family = "longperiod" if f.t_ratio > _LONGPERIOD_T_RATIO else "shortperiod"
                labels = [TAXONOMY_BY_CANONICAL[f"{family}_l{point}"]]
                resonance = _auxiliary_resonance_label(f.t_ratio)
                if resonance is not None:
                    labels.append(resonance)
                return _ok(labels, f, mu)
    # 大振幅平面 RO 可能同时掠过 L3/L4/L5 邻域；局域三角族已在上面
    # 返回，非局域轨道应先按质心卷绕识别主共振，避免落入 Lyapunov。
    if (
        planar
        and f.rho_max > _TRIANGULAR_BARYCENTRIC_GATE
        and abs(f.winding_earth) >= _WINDING_GATE
    ):
        resonance = _resonance_label(f.t_ratio, f.winding_earth)
        if resonance is not None:
            return _ok([resonance], f, mu)

    # 4. 共线平动点分支：卷绕或（三维垂直穿越形态的）回退路径，都要求
    # 轨道局域在共线点邻域内（远距绕地圆把共线点圈在内也不得误入）。
    wound = [point for point in (1, 2, 3) if abs(f.windings_l[point]) >= _WINDING_GATE]
    spatial = not planar
    halo_like = spatial and len(f.perp_y0) >= 2
    vertical_like = spatial and len(f.vertical_z0) >= 2
    near_collinear = f.min_collinear_dist <= _COLLINEAR_EXTENT_GATE
    if near_collinear and (wound or halo_like or vertical_like):
        label = _collinear_family(f, _collinear_side(f, wound), spatial)
        if label is not None:
            return _ok([label], f, mu)

    # 5. 共振分支：绕质心环绕且周期通约。
    if abs(f.winding_earth) >= _WINDING_GATE:
        resonance = _resonance_label(f.t_ratio, f.winding_earth)
        if resonance is not None:
            return _ok([resonance], f, mu)

    return _unclassified("no_matching_label", f, mu)


def _collinear_side(f: _Features, wound: list[int]) -> int:
    """共线侧别：卷绕命中者优先；未卷绕（深近月端回退路径）由时间
    平均 x 相对月球的符号定（L1 族全体 x̄<0、L2 族全体 x̄>0，零重叠）。"""
    if wound:
        if len(wound) > 1:
            return min(wound)  # 横跨多点的极端振幅取靠地侧（ADR 0042）
        return wound[0]
    if f.mean_x_rel_moon < _L3_MEAN_X_GATE:
        return 3
    return 1 if f.mean_x_rel_moon < 0.0 else 2


def _hemisphere(crossings: list[np.ndarray]) -> Hemisphere:
    """南北：vy<0 的垂直穿越处 z 符号（与设计侧 halo_class 同源的几何量）。"""
    for state in crossings:
        if state[4] < 0.0:
            return Hemisphere.NORTHERN if state[2] > 0.0 else Hemisphere.SOUTHERN
    return Hemisphere.NORTHERN if crossings[0][2] > 0.0 else Hemisphere.SOUTHERN


def _collinear_family(f: _Features, point: int, spatial: bool) -> TaxonomyLabel | None:
    """共线平动点族形态判定（穿越几何，ADR 0042 决策 3）。"""
    if spatial:
        # vertical 族（垂直 Lyapunov 轨道）在穿越 z=0 面时法向速度远大于
        # 面内速度（判据见 _VERTICAL_CONE_RATIO 与 _VERTICAL_ANCHOR_GATE）。
        # 其面内投影是小椭圆，常同时带 2 次垂直 y=0 面穿越，若按 y=0 面
        # 计数会误归 halo，因此 vertical 判定先于穿越计数（#864）。
        if len(f.vertical_z0) >= 2:
            return TAXONOMY_BY_CANONICAL[f"vertical_l{point}"]
        by_count = {2: "halo", 4: "butterfly", 6: "dragonfly"}
        family = by_count.get(len(f.perp_y0))
        if family is not None:
            hemisphere = _hemisphere(f.perp_y0)
            if family == "halo":
                return TAXONOMY_BY_CANONICAL[f"halo_l{point}_{hemisphere.value}"]
            return TAXONOMY_BY_CANONICAL[f"{family}_{hemisphere.value}"]
        if f.crossings_y0:
            # 三维且有 x-z 面穿越但非垂直（axial 族种子 vz≠0）。
            return TAXONOMY_BY_CANONICAL[f"axial_l{point}"]
        return None
    if f.perp_y0:
        return TAXONOMY_BY_CANONICAL[f"lyapunov_l{point}"]
    return None


def _cart_to_elements(states: np.ndarray, mu: float) -> dict[str, np.ndarray]:
    """批量笛卡尔状态 → 经典根数（km、km/s 口径）。

    只算类别判据用到的量：半长轴、偏心率、倾角、近月点幅角与近心距。
    非物理输入（零位置、零角动量）产生非有限值，由调用方按有效样本
    过滤，不在此抛异常。
    """
    r = states[:, :3]
    v = states[:, 3:]
    r_norm = np.linalg.norm(r, axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        h = np.cross(r, v)
        h_norm = np.linalg.norm(h, axis=1)
        energy = 0.5 * np.einsum("ij,ij->i", v, v) - mu / r_norm
        a = np.full_like(r_norm, np.inf)
        bound = np.abs(energy) > 1e-14
        a[bound] = -mu / (2.0 * energy[bound])
        e_vec = np.cross(v, h) / mu - r / r_norm[:, None]
        e = np.linalg.norm(e_vec, axis=1)
        i = np.degrees(np.arccos(np.clip(h[:, 2] / h_norm, -1.0, 1.0)))
        n_vec = np.cross(np.array([0.0, 0.0, 1.0]), h)
        n_norm = np.linalg.norm(n_vec, axis=1)
        mask_n = n_norm >= 1e-12
        mask_e = e >= 1e-14
        aop = np.degrees(np.arctan2(e_vec[:, 1], e_vec[:, 0])) % 360.0
        denom = np.where(mask_n & mask_e, n_norm * e, 1.0)
        cos_aop = np.clip(np.einsum("ij,ij->i", n_vec, e_vec) / denom, -1.0, 1.0)
        aop = np.where(mask_n & mask_e, np.degrees(np.arccos(cos_aop)), aop)
        aop = np.where(mask_n & mask_e & (e_vec[:, 2] < 0.0), 360.0 - aop, aop)
        rp = a * (1.0 - e)
    return {"a": a, "e": e, "i": i, "aop": aop, "rp": rp}


def _bound_element_mask(elements: dict[str, np.ndarray]) -> np.ndarray:
    """椭圆根数有效样本：半长轴与偏心率有限、a>0 且 e<1。"""
    return (
        np.isfinite(elements["a"])
        & np.isfinite(elements["e"])
        & (elements["a"] > 0.0)
        & (elements["e"] < 1.0)
    )


def _secular_aop_rate(aop: np.ndarray, times: np.ndarray) -> float | None:
    """近月点幅角的线性长期漂移率（度/年）；样本少于 3 时返回 None。"""
    if len(aop) < 3:
        return None
    unwrapped = np.unwrap(np.radians(aop))
    centered = np.asarray(times, dtype=float) - float(times[0])
    slope_per_sec = float(np.polyfit(centered, np.degrees(unwrapped), 1)[0])
    return slope_per_sec * SECONDS_PER_JULIAN_YEAR


def _category_result(
    orbit_class: str,
    diagnostics: dict[str, float | int | str],
) -> TaxonomyResult:
    if orbit_class not in _ORBIT_CLASSES:
        raise ValueError(f"未知轨道类别：{orbit_class!r}")
    return TaxonomyResult(
        ConvergenceState.CONVERGED,
        FailureCause.NONE,
        "ok",
        orbit_class=orbit_class,
        diagnostics=diagnostics,
    )


def _unclassified_category(
    reason: str,
    diagnostics: dict[str, float | int | str],
) -> TaxonomyResult:
    return TaxonomyResult(
        ConvergenceState.CONVERGED,
        FailureCause.NONE,
        "ok",
        unclassified_reason=reason,
        diagnostics=diagnostics,
    )


def _is_elfo(
    eccentricity: float,
    inclination_deg: float,
    perilune_altitude_km: float,
    secular_aop_rate_deg_per_year: float | None,
) -> bool:
    """ELFO 判据（ADR 0068 决策 2 的判据级标定）。"""
    if eccentricity < _ELFO_ECCENTRICITY_MIN:
        return False
    if not (_ELFO_INCLINATION_RANGE_DEG[0] <= inclination_deg <= _ELFO_INCLINATION_RANGE_DEG[1]):
        return False
    if perilune_altitude_km > _ELFO_PERILUNE_ALTITUDE_MAX_KM + _ALTITUDE_TOL_KM:
        return False
    if secular_aop_rate_deg_per_year is None:
        return False
    return abs(secular_aop_rate_deg_per_year) <= _ELFO_AOP_SECULAR_MAX_DEG_PER_YEAR


def _classify_earth_category(
    states: np.ndarray,
    diagnostics: dict[str, float | int | str],
) -> TaxonomyResult:
    """近地类：HEO 按偏心率优先，其后按远地点高度分 LEO 与 MEO。"""
    elements = _cart_to_elements(states, Datum.DE421.earth_gm)
    valid = _bound_element_mask(elements)
    if not valid.any():
        return _unclassified_category("no_matching_class", diagnostics)
    eccentricity = float(np.mean(elements["e"][valid]))
    semi_major_axis = float(np.mean(elements["a"][valid]))
    apogee_altitude = semi_major_axis * (1.0 + eccentricity) - Datum.WGS84.earth_radius_km
    diagnostics.update(
        {
            "mean_eccentricity": eccentricity,
            "mean_apogee_altitude_km": apogee_altitude,
        }
    )
    if eccentricity >= _HEO_ECCENTRICITY_GATE:
        return _category_result("highly_elliptical_orbit", diagnostics)
    if apogee_altitude <= _LEO_APOGEE_ALTITUDE_MAX_KM + _ALTITUDE_TOL_KM:
        return _category_result("low_earth_orbit", diagnostics)
    return _category_result("medium_earth_orbit", diagnostics)


def _classify_lunar_category(
    states: np.ndarray,
    times: np.ndarray,
    moon_states: np.ndarray,
    diagnostics: dict[str, float | int | str],
) -> TaxonomyResult:
    """环月类：先判 ELFO，未命中再按全程最大月心距分低月轨与远月轨。"""
    relative = states - moon_states
    elements = _cart_to_elements(relative, Datum.DE421.moon_gm)
    valid = _bound_element_mask(elements)
    if not valid.any():
        return _unclassified_category("no_matching_class", diagnostics)
    eccentricity = float(np.mean(elements["e"][valid]))
    inclination = float(np.mean(elements["i"][valid]))
    perilune_altitude = float(np.mean(elements["rp"][valid])) - _MOON_REFERENCE_RADIUS_KM
    secular_aop = _secular_aop_rate(elements["aop"][valid], times[valid])
    diagnostics.update(
        {
            "mean_eccentricity": eccentricity,
            "mean_inclination_deg": inclination,
            "mean_perilune_altitude_km": perilune_altitude,
        }
    )
    if secular_aop is not None:
        diagnostics["secular_aop_rate_deg_per_year"] = secular_aop
    if _is_elfo(eccentricity, inclination, perilune_altitude, secular_aop):
        return _category_result("elliptical_lunar_frozen_orbit", diagnostics)
    low_lunar_limit_km = _LOW_MOON_RHO_MAX_DU * Datum.DE421.char_length_km
    if float(diagnostics["max_moon_distance_km"]) <= low_lunar_limit_km:
        return _category_result("low_lunar_orbit", diagnostics)
    return _category_result("distant_lunar_orbit", diagnostics)


def _classify_gcrs(
    states: np.ndarray,
    times: np.ndarray | None,
    moon_states: np.ndarray | None,
) -> TaxonomyResult:
    """``gcrs_km`` 输入的类别分支（ADR 0068 决策 2）。

    类别判定不进入周期族级联，也不要求首末闭合；输入须至少两个状态，
    并随状态提供等长的月球 GCRS 状态与秒时间序列。
    """
    n = states.shape[0]
    if n < 2:
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "gcrs_km 输入至少需要两个状态",
        )
    if times is None:
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "gcrs_km 输入必须提供时间序列",
        )
    time_array = np.asarray(times, dtype=float)
    if time_array.shape != (n,) or not np.all(np.isfinite(time_array)):
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "gcrs_km 时间序列须为与 states 等长的有限值",
        )
    if np.any(np.diff(time_array) <= 0.0):
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "gcrs_km 时间序列须严格递增",
        )
    if moon_states is None:
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "gcrs_km 输入必须提供月球 GCRS 状态",
        )
    moon = np.asarray(moon_states, dtype=float)
    if moon.shape != states.shape or not np.all(np.isfinite(moon)):
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "月球状态须为与 states 等形的有限值",
        )

    earth_distance = np.linalg.norm(states[:, :3], axis=1)
    moon_distance = np.linalg.norm(states[:, :3] - moon[:, :3], axis=1)
    diagnostics: dict[str, float | int | str] = {
        "frame": _FRAME_GCRS_KM,
        "n_states": n,
        "min_earth_distance_km": float(np.min(earth_distance)),
        "min_moon_distance_km": float(np.min(moon_distance)),
        "max_moon_distance_km": float(np.max(moon_distance)),
    }
    if float(np.min(moon_distance)) < float(np.min(earth_distance)):
        return _classify_lunar_category(states, time_array, moon, diagnostics)
    return _classify_earth_category(states, diagnostics)


def classify_orbit(
    states: np.ndarray,
    times: np.ndarray | None = None,
    *,
    period: float | None = None,
    mu: float | None = None,
    periodicity: str = "periodic",
    frame: str = _FRAME_SYNODIC_ND,
    moon_states: np.ndarray | None = None,
) -> TaxonomyResult:
    """对一条轨迹做轨道分类学判定或轨道类别判定。

    Args:
        states: 状态序列 (n, 6)。``frame="synodic_barycentric_nd"`` 时为
            无量纲会合系，n=1 是最小形态（须给 ``period``，内部传播一个
            周期），n≥2 按输入原样消费。``frame="gcrs_km"`` 时为地心惯性
            位置速度（km、km/s），n≥2，不要求周期闭合。
        times: ``synodic_barycentric_nd`` 为无量纲时间序列；``gcrs_km``
            为秒，须严格递增且与 states 等长。
        period: 会合系周期（无量纲），仅 synodic 口径使用。
        mu: CR3BP 质量比；缺省取 DE421 地月值，仅 synodic 口径使用。
        periodicity: 族元数据的周期性标注，仅 synodic 口径使用。
        frame: 输入帧，取 ``synodic_barycentric_nd`` 或 ``gcrs_km``。
        moon_states: 月球 GCRS 状态序列 (n, 6)，仅 ``gcrs_km`` 使用且必填。

    Returns:
        :class:`TaxonomyResult`；unclassified 是合法输出（labels 空或
        ``orbit_class`` 空 + 原因），非法输入/最小形态传播失败为 FAILED
        状态。
    """
    if frame not in _FRAMES:
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            f"不支持的 frame={frame!r}，取值为 {sorted(_FRAMES)}",
        )
    array = np.asarray(states, dtype=float)
    if array.ndim != 2 or array.shape[1] != 6 or array.shape[0] == 0:
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            f"states 须为 (n, 6)，当前 {array.shape}",
        )
    if not np.all(np.isfinite(array)):
        return TaxonomyResult(
            ConvergenceState.FAILED, FailureCause.INVALID_INPUT, "states 含非有限值"
        )
    if frame == _FRAME_GCRS_KM:
        return _classify_gcrs(array, times, moon_states)
    if periodicity != "periodic":
        return TaxonomyResult(
            ConvergenceState.CONVERGED,
            FailureCause.NONE,
            "ok",
            unclassified_reason="quasi_periodic",
            diagnostics={"periodicity": periodicity},
        )

    mu_value = Datum.DE421.mu if mu is None else float(mu)
    if period is None and array.shape[0] >= 2 and times is not None:
        time_array = np.asarray(times, dtype=float)
        if time_array.shape[0] != array.shape[0]:
            return TaxonomyResult(
                ConvergenceState.FAILED,
                FailureCause.INVALID_INPUT,
                "states 与 times 长度不一致",
            )
        period = float(time_array[-1] - time_array[0])
    if period is None:
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            "最小形态（单状态）必须提供 period",
        )
    if not math.isfinite(period) or period <= 0.0:
        return TaxonomyResult(
            ConvergenceState.FAILED,
            FailureCause.INVALID_INPUT,
            f"period 须为正有限值，当前 {period}",
        )

    if array.shape[0] == 1:
        try:
            propagated = _default_dynamics(mu_value).propagate(
                array[0], (0.0, period), t_eval=np.linspace(0.0, period, _N_SAMPLES)
            )
        except Exception as exc:  # 最小形态传播失败按积分失败契约上报
            return TaxonomyResult(
                ConvergenceState.FAILED,
                FailureCause.INTEGRATION_FAILED,
                f"周期传播失败：{exc}",
            )
        trajectory = np.asarray(propagated["states"], dtype=float)
    else:
        trajectory = array

    closure = float(np.linalg.norm(trajectory[-1] - trajectory[0]))
    scale = max(1.0, float(np.linalg.norm(trajectory[0])))
    if closure > _CLOSURE_TOL * scale:
        return TaxonomyResult(
            ConvergenceState.CONVERGED,
            FailureCause.NONE,
            "ok",
            unclassified_reason="non_periodic",
            diagnostics={"closure_error": closure},
        )

    features = _extract_features(trajectory, period, mu_value)
    return _classify_features(features, mu_value)
