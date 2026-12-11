"""分区可容纳域可行性诊断（issue #789）。

给定短弧 attributable（角度与角速率，可选距离变率观测），把分区框架自身的
判据（五区分类 Table 1 半长轴带）当约束，在距离 rho 与距离变率 rho_dot 平面上枚举
可容纳域，量化可行域面积、跨分区歧义与距离变率通道的收缩贡献，并给出对
传感器精度的敏感性。结论数字与 `docs/plans/admissible-domain-feasibility.md`
一一对应，表名以本脚本 stdout 的 T1 到 T6 为准。

预先登记的判据与处理方式（运行前固定，运行后不得放宽）：

- 观测锚点取地心（地球中心），惯性轴取历元 t0=0 时的会合系轴。锚点不引入
  站址、测量方程与估计器，rho 恰为分区判据的地心距轴，观测平面与判据平面
  同轴可比。会合系速度按 v_syn = v_inertial - omega×r 归算（月球圆轨道自检）。
- attributable 的名义值取真值状态的精确几何换算，短弧采样只用于三次多项式
  拟合的估计协方差（传感器敏感性用），不改名义值。
- 判据复用：网格标签 = `classify_by_semi_major_axis` 在 a/a_moon 轴上的采样表
  （表界之外按判据本身钳位），a(rho,rho_dot) 用与 `classify_state` 相同的
  vis-viva 闭合式，双曲（能量非负）无标签，与 `classify_state` 行为一致。
- 网格：rho 对数均匀 [R_earth+200 km, 1.05 r_H_earth]，1440 点，rho_dot 均匀 ±12 km/s，
  481 点。面积按格点计数 × 格元面积（非均匀 rho 网格逐格元计）。
- 弧长：10 min / 1 h / 6 h，采样步长 30 s / 120 s / 300 s。
- 多普勒：毫米每秒级条带宽度（±3 sigma <= 6e-5 km/s）远小于 rho_dot 网格步长
  （0.05 km/s），消融与扫描一律按 rho_dot 精确行求值（完美多普勒极限），行平移
  饱和证据单列。光学 1 到 10 角秒（逐坐标独立高斯），MC 抽样 120 次。

重新运行（不依赖网络、SPICE 内核与外部数据，需已构建 Rust 扩展 `make dev`）::

    .venv/bin/python scripts/diagnose_admissible_domain.py
    .venv/bin/python scripts/diagnose_admissible_domain.py --npz /tmp/admissible.npz
"""

from __future__ import annotations

import argparse
import math
import time
from dataclasses import dataclass

import numpy as np

from e2m2e.algorithm.spatiography import (
    PRIMER_DEFAULTS,
    RegionId,
    classify_by_semi_major_axis,
    classify_state,
    hill_radius_earth,
    primer_cr3bp_system,
)
from e2m2e.algorithm.spatiography.cartography import elements_to_state
from e2m2e.algorithm.spatiography.regions import StateDiagnostics
from e2m2e.integrators import propagate_cr3bp_py, require_rust_extension

# ---- 前置登记常量（运行前固定） ----
ARC_BANDS_S: tuple[float, ...] = (600.0, 3600.0, 21600.0)
CADENCE_S: dict[float, float] = {600.0: 30.0, 3600.0: 120.0, 21600.0: 300.0}
FIT_DEGREE = 3
RHO_MIN_PAD_KM = 200.0
RHO_CAP_HILL_FACTOR = 1.05
N_RHO = 1440
RRDOT_LIMIT_KM_S = 12.0
N_RRDOT = 481
A_TABLE_LO = 0.008
A_TABLE_HI = 3.95
A_TABLE_N = 262_145
SIGMA_ARCSEC_TIERS: tuple[float, ...] = (1.0, 2.0, 3.0, 5.0, 7.0, 10.0)
SIGMA_RRDOT_SWEEP_MM_S: tuple[float, ...] = (0.5, 1.0, 2.0, 5.0, 10.0)
STRIP_SIGMA = 3.0
N_MC = 120
SEED = 20261108
PHASE_SCAN_STEP_DEG = 2.0
MOON_CLEARANCE_KM = 5000.0
PROP_RTOL = 1e-12
PROP_ATOL = 1e-12
RAD_PER_ARCSEC = math.pi / (180.0 * 3600.0)

# 真值轨道生成参数：名称、根数半长轴 a/a_moon（地心惯性二体）、e、i、Omega、omega、
# 目标分区。会合系元素的定义下 a_syn 与根数半长轴不同（v_syn = v - omega×r），
# 分区隶属以 classify_state 的 a_syn 判定，根数只作生成器。
TRUTH_CASES: tuple[tuple[str, float, float, float, float, float, RegionId], ...] = (
    ("terrestrial", 0.105, 0.05, 25.0, 40.0, 60.0, RegionId.TERRESTRIAL),
    (
        "cislunar_outer_resonant",
        2.0 ** (-2.0 / 3.0),
        0.15,
        20.0,
        80.0,
        100.0,
        RegionId.CISLUNAR_OUTER_RESONANT,
    ),
    ("circumlunar", 1.30, 0.10, 15.0, 120.0, 140.0, RegionId.CIRCUMLUNAR),
    ("translunar", 1.60, 0.20, 30.0, 160.0, 200.0, RegionId.TRANSLUNAR),
)

#: 分区 id 对应的术语表中文名（GLOSSARY 制图与宿命一节）。
REGION_CN: dict[int, str] = {
    RegionId.TERRESTRIAL.value: "地球区域",
    RegionId.CISLUNAR_INNER_SECULAR.value: "地月内带",
    RegionId.CISLUNAR_OUTER_RESONANT.value: "地月外带",
    RegionId.CIRCUMLUNAR.value: "环月区域",
    RegionId.TRANSLUNAR.value: "月外区域",
    RegionId.HELIOCENTRIC.value: "日心区域",
}
ALL_REGION_IDS: tuple[int, ...] = tuple(REGION_CN)
#: a/a_moon 超出采样表上界时的判据钳位标签（a > r_H_earth 时取月外 + 日心）。
_CLAMP_HI_BITS = (1 << RegionId.TRANSLUNAR.value) | (1 << RegionId.HELIOCENTRIC.value)
_CLAMP_LO_BITS = 1 << RegionId.TERRESTRIAL.value


@dataclass(frozen=True)
class Attributable:
    """地心锚点 attributable：角度、角速率与视线基。"""

    alpha: float
    delta: float
    adot: float
    ddot: float
    u: np.ndarray
    udot: np.ndarray

    def perturbed(
        self, d_alpha: float, d_delta: float, d_adot: float, d_ddot: float
    ) -> Attributable:
        """按 (alpha, delta, alpha_dot, delta_dot) 扰动重建视线基。"""
        return attributable_from_angles(
            self.alpha + d_alpha, self.delta + d_delta, self.adot + d_adot, self.ddot + d_ddot
        )


def attributable_from_angles(alpha: float, delta: float, adot: float, ddot: float) -> Attributable:
    """由 (alpha, delta, alpha_dot, delta_dot) 换算单位视线 u 与视线变率 u_dot。"""
    ca, sa, cd, sd = math.cos(alpha), math.sin(alpha), math.cos(delta), math.sin(delta)
    u = np.array([cd * ca, cd * sa, sd])
    e_alpha = np.array([-sa, ca, 0.0])
    e_delta = np.array([-sd * ca, -sd * sa, cd])
    udot = adot * cd * e_alpha + ddot * e_delta
    return Attributable(alpha, delta, adot, ddot, u, udot)


def attributable_from_state(r_i: np.ndarray, v_i: np.ndarray) -> Attributable:
    """由地心惯性状态换算 attributable（精确几何换算）。"""
    rho = float(np.linalg.norm(r_i))
    u = r_i / rho
    rrdot = float(v_i @ u)
    v_perp = v_i - rrdot * u
    alpha = math.atan2(r_i[1], r_i[0])
    delta = math.asin(r_i[2] / rho)
    e_alpha = np.array([-math.sin(alpha), math.cos(alpha), 0.0])
    e_delta = np.array(
        [-math.sin(delta) * math.cos(alpha), -math.sin(delta) * math.sin(alpha), math.cos(delta)]
    )
    # 视向投影除以 rho 才是角速率：alpha_dot cosdelta = (v perp ·e_alpha)/rho、
    # delta_dot = (v perp ·e_delta)/rho。
    adot = float(v_perp @ e_alpha) / (rho * math.cos(delta))
    ddot = float(v_perp @ e_delta) / rho
    att = attributable_from_angles(alpha, delta, adot, ddot)
    # 几何自洽：|u|=1、u perp u_dot、|u_dot|^2 = alpha_dot^2 cos^2 delta + delta_dot^2。
    assert abs(float(np.linalg.norm(att.u)) - 1.0) < 1e-12
    assert abs(float(att.u @ att.udot)) < 1e-12
    ud2 = float(np.linalg.norm(att.udot)) ** 2
    assert abs(ud2 - (att.adot * math.cos(att.delta)) ** 2 - att.ddot**2) < 1e-12 * max(1.0, ud2)
    return att


@dataclass(frozen=True)
class TruthCase:
    """一条真值轨道及其 attributable 与完整分区诊断。"""

    name: str
    mean_anom_deg: float
    syn_bary_km: np.ndarray
    r_i_km: np.ndarray
    v_i_km: np.ndarray
    rho_km: float
    rrdot_km_s: float
    att: Attributable
    diag: StateDiagnostics


def rot_z(angle: float) -> np.ndarray:
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def build_truth_cases(c, sys_) -> list[TruthCase]:
    """按登记根数扫描平近点角选真值相位。

    选取约定：收集主标签命中目标分区且月心距满足安全裕度的全部相位，取
    a_syn 最接近命中集合中位数的一个相位（并列取更小平近点角），避免真值
    恰好贴在分区带边界上。
    """
    omega_vec = np.array([0.0, 0.0, c.cr3bp_mean_motion_rad_s])
    p_earth = np.array([-sys_.mu * c.moon_a_km, 0.0, 0.0])
    cases: list[TruthCase] = []
    for name, a_over, ecc, inc, raan, argp, target in TRUTH_CASES:
        hits: list[tuple[float, np.ndarray, np.ndarray, np.ndarray, float]] = []
        for m_deg in np.arange(0.0, 360.0, PHASE_SCAN_STEP_DEG):
            state_i = elements_to_state(
                a_over * c.moon_a_km,
                ecc,
                math.radians(inc),
                math.radians(raan),
                math.radians(argp),
                math.radians(float(m_deg)),
                c.earth_gm,
            )
            r_i, v_i = state_i[:3], state_i[3:]
            v_syn = v_i - np.cross(omega_vec, r_i)
            syn_bary = np.concatenate([p_earth + r_i, v_syn])
            diag = classify_state(syn_bary.tolist(), system=sys_, include_overlaps=False)
            if diag.rho_selenocentric_km < c.moon_radius_km + MOON_CLEARANCE_KM:
                continue
            if diag.zone_ids and diag.zone_ids[0] == target.value:
                hits.append((float(m_deg), r_i, v_i, syn_bary, diag.a_over_a_moon))
        if not hits:
            raise RuntimeError(f"未找到主标签命中 {target} 的相位（{name}）")
        a_mid = float(np.median([h[4] for h in hits]))
        m_deg, r_i, v_i, syn_bary, _ = min(hits, key=lambda h: (abs(h[4] - a_mid), h[0]))
        cases.append(
            TruthCase(
                name,
                m_deg,
                syn_bary,
                r_i,
                v_i,
                float(np.linalg.norm(r_i)),
                float(v_i @ (r_i / np.linalg.norm(r_i))),
                attributable_from_state(r_i, v_i),
                classify_state(syn_bary.tolist(), system=sys_),
            )
        )
    return cases


def build_a_table(sys_) -> tuple[np.ndarray, np.ndarray]:
    """a/a_moon 轴上按库函数采样分区标签位掩码。"""
    nodes = np.linspace(A_TABLE_LO, A_TABLE_HI, A_TABLE_N)
    bits = np.zeros(A_TABLE_N, dtype=np.int8)
    for k, a in enumerate(nodes):
        mask = 0
        for rid in classify_by_semi_major_axis(float(a), system=sys_):
            mask |= 1 << rid
        bits[k] = mask
    return nodes, bits


def labels_for_a(a_over: np.ndarray, nodes: np.ndarray, bits: np.ndarray) -> np.ndarray:
    """网格 a 求标签位掩码（双曲为 NaN 时取 0，表界外按判据本身钳位）。"""
    a_flat = np.asarray(a_over, dtype=float).ravel()
    out = np.zeros(a_flat.shape, dtype=np.int8)
    finite = np.isfinite(a_flat)
    idx = np.clip(np.searchsorted(nodes, a_flat[finite]), 0, len(nodes) - 1)
    vals = bits[idx].astype(np.int16)
    vals = np.where(a_flat[finite] > A_TABLE_HI, _CLAMP_HI_BITS, vals)
    vals = np.where(a_flat[finite] < A_TABLE_LO, _CLAMP_LO_BITS, vals)
    out[finite] = vals.astype(np.int8)
    return out


def domain_bits(
    att: Attributable,
    omega_vec: np.ndarray,
    rho_grid: np.ndarray,
    rrdot_grid: np.ndarray,
    c,
    nodes: np.ndarray,
    bits: np.ndarray,
) -> np.ndarray:
    """由 (rho, rho_dot) 网格得到分区标签位掩码矩阵，形状 (N_rho_dot, N_rho)。

    隐含地心惯性状态：r = rho u、v = rho_dot u + rho u_dot。会合系速度 v_syn = v - omega×r，
    |v_syn|^2 = rho_dot^2 + rho^2|u_dot - omega×u|^2。a 用 `classify_state` 同款 vis-viva
    闭合式 a = 1/(2/r - |v_syn|^2/GM_earth)。
    """
    q = att.udot - np.cross(omega_vec, att.u)
    q2 = float(q @ q)
    rho2 = rho_grid[None, :] ** 2
    v2 = rrdot_grid[:, None] ** 2 + rho2 * q2
    denom = 2.0 / rho_grid[None, :] - v2 / c.earth_gm
    with np.errstate(divide="ignore", invalid="ignore"):
        a_km = np.where(denom > 0.0, 1.0 / np.where(denom > 0.0, denom, 1.0), np.nan)
    flat = labels_for_a(a_km / c.moon_a_km, nodes, bits)
    return flat.reshape(rrdot_grid.size, rho_grid.size)


def rho_weights(rho_grid: np.ndarray) -> np.ndarray:
    """rho 格元宽度（km）：非均匀网格取相邻节点中点差，首末半宽外推。"""
    edges = np.empty(rho_grid.size + 1)
    edges[1:-1] = 0.5 * (rho_grid[:-1] + rho_grid[1:])
    edges[0] = rho_grid[0] - 0.5 * (rho_grid[1] - rho_grid[0])
    edges[-1] = rho_grid[-1] + 0.5 * (rho_grid[-1] - rho_grid[-2])
    return np.diff(edges)


def cell_weights(rho_grid: np.ndarray, rrdot_grid: np.ndarray) -> np.ndarray:
    """格元面积权重（km·km/s）= rho 格元宽 × rho_dot 步长。"""
    return rho_weights(rho_grid) * (rrdot_grid[1] - rrdot_grid[0])


def mask_area(mask: np.ndarray, w: np.ndarray) -> float:
    """布尔域面积：mask 取 (N_rho_dot, N_rho) 掩码或 (N_rho,) 行向量，权重随 rho。"""
    return float((mask.astype(np.float64) @ w).sum())


def region_areas(masks: np.ndarray, w: np.ndarray) -> dict[int, float]:
    """逐分区面积（km·km/s）。"""
    return {rid: mask_area((masks >> rid & 1).astype(bool), w) for rid in ALL_REGION_IDS}


def overlap_index(
    masks: np.ndarray, w: np.ndarray, rid_a: int, rid_b: int
) -> tuple[float, float, float]:
    """分区对 (A,B) 的面积重叠指标 |A cap B|/|A cup B| 与两域面积。"""
    ma = (masks >> rid_a & 1).astype(bool)
    mb = (masks >> rid_b & 1).astype(bool)
    area_a = mask_area(ma, w)
    area_b = mask_area(mb, w)
    area_ab = mask_area(ma & mb, w)
    union = area_a + area_b - area_ab
    return (area_ab / union if union > 0.0 else 0.0), area_a, area_b


def boundary_report(masks: np.ndarray, rid: int) -> dict[str, int]:
    """分区域触碰网格四边的情况（有界性证据）。"""
    m = (masks >> rid & 1).astype(bool)
    return {
        "rho_floor": int(m[:, 0].sum()),
        "rho_cap": int(m[:, -1].sum()),
        "rrdot_min": int(m[0, :].sum()),
        "rrdot_max": int(m[-1, :].sum()),
    }


def synthesize_arc(
    case: TruthCase, band_s: float, c, sys_
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """真值弧采样：先做 CR3BP 传播，再换算为地心惯性 (alpha, delta) 序列（弧中点为 t0=0）。"""
    require_rust_extension("propagate_cr3bp_py")
    step = CADENCE_S[band_s]
    # 初值语义：state0 是 t_span[0] 处的状态。以 t0=0 为中心分正负两腿传播。
    t_pos = np.arange(0.0, 0.5 * band_s + 0.5 * step, step)
    t_neg_desc = -t_pos[1:]  # [-step, …, -T/2]，降序，span 终点为最负端
    state0 = np.concatenate(
        [
            case.syn_bary_km[:3] / c.moon_a_km,
            case.syn_bary_km[3:] / (c.moon_a_km * c.cr3bp_mean_motion_rad_s),
        ]
    ).tolist()

    def leg(times: np.ndarray) -> np.ndarray:
        tu = [float(c.cr3bp_mean_motion_rad_s * t) for t in times]
        out = propagate_cr3bp_py(sys_.mu, (0.0, tu[-1]), tu, state0, PROP_RTOL, PROP_ATOL)
        return np.asarray(out["states"], dtype=float)

    states = np.vstack([leg(t_neg_desc)[::-1], leg(t_pos)])
    t_s = np.concatenate([t_neg_desc[::-1], t_pos])
    p_earth = np.array([-sys_.mu * c.moon_a_km, 0.0, 0.0])
    mid = t_s.size // 2
    alpha = np.empty(t_s.size)
    delta = np.empty(t_s.size)
    for k in range(t_s.size):
        dp_syn = states[k, :3] * c.moon_a_km - p_earth
        # 会合系绕 z 以 +omega 相对惯性系旋转，分量回惯性系为 r_I = R_z(+omega t) r_syn。
        # t=0 两系重合，弧中点回代检查在 theta=0 处，方向错误靠本注释与月球绕行
        # 方向（逆时针）共同锚定。
        rot = rot_z(c.cr3bp_mean_motion_rad_s * t_s[k])
        r_i = rot @ dp_syn
        if k == mid:
            assert np.allclose(r_i, case.r_i_km, rtol=1e-9, atol=1e-6), "弧中点回代不闭合"
        rho = float(np.linalg.norm(r_i))
        delta[k] = math.asin(r_i[2] / rho)
        alpha[k] = math.atan2(r_i[1], r_i[0])
    # alpha 逐点 atan2 在弧不跨分支切割时 unwrap 不改值，跨 ±pi 时展开为连续
    # 序列，避免三次拟合把 2 pi 跳变误计为模型残差。
    alpha = np.unwrap(alpha)
    return t_s, alpha, delta


def fit_covariance(
    t_s: np.ndarray, series: np.ndarray, sigma_rad: float
) -> tuple[np.ndarray, float]:
    """三次多项式拟合的 (值, 速率) 协方差与无噪声拟合残差 rms（rad）。"""
    tau_h = (t_s - t_s[t_s.size // 2]) / 3600.0
    van = np.vander(tau_h, FIT_DEGREE + 1, increasing=True)
    ata_inv = np.linalg.inv(van.T @ van) * sigma_rad**2
    # 值 = c0（tau=0），速率 = c1（由 rad/h 转 rad/s 时除以 3600）。
    scale = np.array([1.0, 1.0 / 3600.0])
    cov = ata_inv[:2, :2] * scale[:, None] * scale[None, :]
    coef, *_ = np.linalg.lstsq(van, series, rcond=None)
    resid = float(np.sqrt(np.mean((van @ coef - series) ** 2)))
    return cov, resid


def mc_draws(att: Attributable, cov_alpha: np.ndarray, cov_delta: np.ndarray, rng) -> np.ndarray:
    """从拟合协方差联合抽取 (dalpha, ddelta, dalpha_dot, ddelta_dot) 扰动样本。"""
    da = rng.multivariate_normal(np.zeros(2), cov_alpha, size=N_MC)
    dd = rng.multivariate_normal(np.zeros(2), cov_delta, size=N_MC)
    # 协方差在 (alpha cosdelta)′ 上给出，线性化到 alpha_dot：/ cosdelta（二阶项角秒级可忽略）。
    cd = math.cos(att.delta)
    return np.column_stack([da[:, 0] / cd, dd[:, 0], da[:, 1] / cd, dd[:, 1]])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--npz", type=str, default=None, help="可选：域图网格与标签写入文件的路径")
    args = parser.parse_args()

    c = PRIMER_DEFAULTS
    sys_ = primer_cr3bp_system(c)
    omega_vec = np.array([0.0, 0.0, c.cr3bp_mean_motion_rad_s])
    rng = np.random.default_rng(SEED)

    print("== 前置：判据采样表与真值轨道 ==")
    t_start = time.perf_counter()
    nodes, bits = build_a_table(sys_)
    print(
        f"a 采样表：[{A_TABLE_LO}, {A_TABLE_HI}] × {A_TABLE_N} 节点，"
        f"建表 {time.perf_counter() - t_start:.1f} s"
    )

    cases = build_truth_cases(c, sys_)
    rho_min = c.earth_ref_radius_km + RHO_MIN_PAD_KM
    rho_cap = RHO_CAP_HILL_FACTOR * hill_radius_earth(c)
    rho_grid = np.geomspace(rho_min, rho_cap, N_RHO)
    rrdot_grid = np.linspace(-RRDOT_LIMIT_KM_S, RRDOT_LIMIT_KM_S, N_RRDOT)

    # 帧约定自检：月球圆轨道（a=a_moon、e=0、i=0）在地心惯性系下的圆速度经
    # omega×r 扣除后会合系速度应为零，位置应与月球位置重合（残差来自月球平均
    # 运动用 mu_earth、会合旋转用 mu_earth+mu_moon 的 0.4% 取值差，阈值按此放宽）。
    moon_state = elements_to_state(c.moon_a_km, 0.0, 0.0, 0.0, 0.0, 0.0, c.earth_gm)
    moon_v_syn = moon_state[3:] - np.cross(omega_vec, moon_state[:3])
    assert float(np.linalg.norm(moon_v_syn)) < 0.01, "月球闭合自检失败"
    moon_pos = np.array([-sys_.mu * c.moon_a_km, 0.0, 0.0]) + moon_state[:3]
    assert abs(moon_pos[0] - (1.0 - sys_.mu) * c.moon_a_km) < 1.0, "月球位置自检失败"

    # ---- 自检 ----
    for case in cases:
        att = case.att
        v_i = case.rrdot_km_s * att.u + case.rho_km * att.udot
        v_syn = v_i - np.cross(omega_vec, case.rho_km * att.u)
        assert np.allclose(v_syn, case.syn_bary_km[3:], rtol=1e-9, atol=1e-9), case.name
        masks_point = domain_bits(
            att, omega_vec, np.array([case.rho_km]), np.array([case.rrdot_km_s]), c, nodes, bits
        )
        lib_ids = set(case.diag.zone_ids)
        fast_ids = {r for r in ALL_REGION_IDS if masks_point[0, 0] >> r & 1}
        assert fast_ids == lib_ids, (case.name, fast_ids, lib_ids)
    probe = rng.uniform(size=(200, 2))
    for fr, fd in probe:
        rho = math.exp(math.log(rho_min) + fr * (math.log(rho_cap) - math.log(rho_min)))
        rrd = -RRDOT_LIMIT_KM_S + 2.0 * RRDOT_LIMIT_KM_S * fd
        att = cases[0].att
        v_i = rrd * att.u + rho * att.udot
        v_syn = v_i - np.cross(omega_vec, rho * att.u)
        syn = np.concatenate([cases[0].syn_bary_km[:3] - cases[0].r_i_km + rho * att.u, v_syn])
        lib = set(classify_state(syn.tolist(), system=sys_).zone_ids)
        fast = domain_bits(att, omega_vec, np.array([rho]), np.array([rrd]), c, nodes, bits)
        fast_ids = {r for r in ALL_REGION_IDS if fast[0, 0] >> r & 1}
        assert fast_ids == lib, (rho, rrd, fast_ids, lib)
    # 旋转方向自检（t != 0）：合成弧在 t0 处的数值角速率必须等于 attributable
    # 的 alpha_dot 与 delta_dot，方向转反时该差约为 2 omega 量级，远超容差。
    for case in cases:
        t_chk, a_chk, d_chk = synthesize_arc(case, ARC_BANDS_S[0], c, sys_)
        mid = t_chk.size // 2
        dt = t_chk[1] - t_chk[0]
        adot_num = (a_chk[mid + 1] - a_chk[mid - 1]) / (2.0 * dt)
        ddot_num = (d_chk[mid + 1] - d_chk[mid - 1]) / (2.0 * dt)
        scale_a = max(abs(case.att.adot), 1e-9)
        scale_d = max(abs(case.att.ddot), 1e-9)
        assert abs(adot_num - case.att.adot) < 0.05 * scale_a, (case.name, adot_num, case.att.adot)
        assert abs(ddot_num - case.att.ddot) < 0.05 * scale_d, (case.name, ddot_num, case.att.ddot)
    print("自检通过：另含弧上数值角速率与 attributable 一致（旋转方向检查）")

    # ---- T1 真值轨道与分区诊断 ----
    print("\nT1 真值轨道与分区诊断")
    print("case, M_deg, rho_km, rrdot_km_s, a_syn/a, r_sel_km, C, case拓扑, labels")
    for case in cases:
        d = case.diag
        labels = "+".join(REGION_CN[r] for r in d.zone_ids)
        print(
            f"{case.name}, {case.mean_anom_deg:.0f}, {case.rho_km:.0f}, "
            f"{case.rrdot_km_s:.4f}, {d.a_over_a_moon:.4f}, {d.rho_selenocentric_km:.0f}, "
            f"{d.jacobi_constant:.4f}, {d.topology_case}, {labels}"
        )

    # ---- T2 域图与面积（噪声自由） ----
    print("\nT2 可容纳域面积（噪声自由 attributable，单位 km·km/s）与有界性")
    print(
        "边触计数顺序：rho 下界与 rho 上界为触格的 rho_dot 格数，"
        "rho_dot 下界与上界为触格的 rho 列数"
    )
    domap: dict[str, np.ndarray] = {}
    w = cell_weights(rho_grid, rrdot_grid)
    map_runtime: dict[str, float] = {}
    for case in cases:
        t0 = time.perf_counter()
        masks = domain_bits(case.att, omega_vec, rho_grid, rrdot_grid, c, nodes, bits)
        map_runtime[case.name] = time.perf_counter() - t0
        domap[case.name] = masks
        areas = region_areas(masks, w)
        parts = []
        for rid in ALL_REGION_IDS:
            if areas[rid] > 0.0:
                b = boundary_report(masks, rid)
                parts.append(
                    f"{REGION_CN[rid]}={areas[rid]:.3f}[边触{b['rho_floor']}/"
                    f"{b['rho_cap']}/{b['rrdot_min']}/{b['rrdot_max']}]"
                )
        print(f"{case.name}（建图 {map_runtime[case.name] * 1e3:.0f} ms）: " + "; ".join(parts))

    # ---- T3 分区对歧义（噪声自由，含全平面与 rho_dot 精确行） ----
    print("\nT3 分区对重叠指标 |A cap B|/|A cup B|（噪声自由）")
    print("case, pair, 共存全域, 重叠全域, 共存行, 重叠行")
    w_rho = rho_weights(rho_grid)

    def row_of(att: Attributable, rrdot: float) -> np.ndarray:
        """rho_dot 精确行标签（整 rho 网格），即完美多普勒极限。"""
        return domain_bits(att, omega_vec, rho_grid, np.array([rrdot]), c, nodes, bits)[0]

    for case in cases:
        masks = domap[case.name]
        row = row_of(case.att, case.rrdot_km_s)
        for i, ra in enumerate(ALL_REGION_IDS):
            for rb in ALL_REGION_IDS[i + 1 :]:
                ov_full, area_a, area_b = overlap_index(masks, w, ra, rb)
                ov_row, row_a, row_b = overlap_index(row, w_rho, ra, rb)
                coexist_full = int(area_a > 0.0 and area_b > 0.0)
                coexist_row = int(row_a > 0.0 and row_b > 0.0)
                if not (coexist_full or coexist_row):
                    continue
                print(
                    f"{case.name}, {REGION_CN[ra]}×{REGION_CN[rb]}, "
                    f"{coexist_full}, {ov_full:.4f}, {coexist_row}, {ov_row:.4f}"
                )

    # ---- T4 距离变率消融（按 rho_dot 精确行求值） ----
    # 毫米每秒级条带宽度（±3 sigma <= 6e-5 km/s）远小于 rho_dot 网格步长（0.05 km/s），
    # 条带退化为 rho_dot = rho_dot_meas 的精确行，即完美多普勒极限。
    print("\nT4 距离变率消融（多普勒按 rho_dot 精确行求值，即完美多普勒极限）")
    print("case, region, 全域面积(km·km/s), rho投影跨度(km), 行跨度(km), 收缩比")
    for case in cases:
        masks = domap[case.name]
        row = row_of(case.att, case.rrdot_km_s)
        for rid in ALL_REGION_IDS:
            m_any = (masks >> rid & 1).any(axis=0)
            len_full = mask_area(m_any, w_rho)
            if len_full <= 0.0:
                continue
            area_full = mask_area((masks >> rid & 1).astype(bool), w)
            len_row = mask_area((row >> rid & 1).astype(bool), w_rho)
            print(
                f"{case.name}, {REGION_CN[rid]}, {area_full:.3f}, {len_full:.0f}, "
                f"{len_row:.0f}, {len_row / len_full:.4f}"
            )

    # ---- T5 传感器敏感性（光学角精度 × 弧长） ----
    # 模型有效性判据：三次多项式对无噪声弧的拟合残差不得超过该角精度对应的噪声，
    # 超过时 attributable 模型先于传感器失效，该行标 残差超噪声。
    print("\nT5 光学角精度敏感性（MC 抽样，行求值，报告真值分区）")
    print(
        "case, band_s, sigma_arcsec, sigma_rate_mas/s, 残差alpha cosdelta(arcsec), "
        "残差delta(arcsec), 全域面积p10/中位/p90(km·km/s), 行跨度p10/中位/p90(km), "
        "混淆发生率, 模型"
    )
    for case in cases:
        truth_rid = case.diag.zone_ids[0]
        for band in ARC_BANDS_S:
            t_s, alpha, delta = synthesize_arc(case, band, c, sys_)
            alpha_cos = alpha * np.cos(delta)
            for tier in SIGMA_ARCSEC_TIERS:
                sigma_rad = tier * RAD_PER_ARCSEC
                cov_a, resid_a = fit_covariance(t_s, alpha_cos, sigma_rad)
                cov_d, resid_d = fit_covariance(t_s, delta, sigma_rad)
                resid_a_arcsec = resid_a / RAD_PER_ARCSEC
                resid_d_arcsec = resid_d / RAD_PER_ARCSEC
                # rad/s 换 mas/s：1 rad = 206 264.8 角秒 = 2.062648e8 mas。
                rate_sig = math.sqrt(max(cov_a[1, 1], cov_d[1, 1])) * 2.062648e8
                model_ok = max(resid_a_arcsec, resid_d_arcsec) <= tier
                draws = mc_draws(case.att, cov_a, cov_d, rng)
                areas: list[float] = []
                spans: list[float] = []
                confused = 0
                for d_al, d_de, d_ad, d_dd in draws:
                    att = case.att.perturbed(d_al, d_de, d_ad, d_dd)
                    masks = domain_bits(att, omega_vec, rho_grid, rrdot_grid, c, nodes, bits)
                    areas.append(mask_area((masks >> truth_rid & 1).astype(bool), w))
                    row = row_of(att, case.rrdot_km_s)
                    spans.append(mask_area((row >> truth_rid & 1).astype(bool), w_rho))
                    extra = np.zeros_like(row, dtype=bool)
                    for r in ALL_REGION_IDS:
                        if r != truth_rid:
                            extra |= (row >> r & 1).astype(bool)
                    confused += int(bool(extra.any()))
                a10, a50, a90 = np.percentile(areas, [10, 50, 90])
                q10, q50, q90 = np.percentile(spans, [10, 50, 90])
                flag = "ok" if model_ok else "残差超噪声"
                print(
                    f"{case.name}, {band:.0f}, {tier:.0f}, {rate_sig:.3g}, "
                    f"{resid_a_arcsec:.2f}, {resid_d_arcsec:.2f}, "
                    f"{a10:.0f}/{a50:.0f}/{a90:.0f}, "
                    f"{q10:.0f}/{q50:.0f}/{q90:.0f}, {confused / N_MC:.2f}, {flag}"
                )

    # ---- T6 多普勒精度扫描（饱和证据 + MC 行重叠） ----
    print("\nT6 多普勒精度扫描（sigma_theta=1 角秒，弧长 6 h，rho_dot 行求值）")
    print("case, sigma_mm_s, 行跨度中位(km), 行内分区对最大重叠(中位)")
    band6 = ARC_BANDS_S[-1]
    shift_mm_max = max(SIGMA_RRDOT_SWEEP_MM_S) * STRIP_SIGMA
    for case in cases:
        base = row_of(case.att, case.rrdot_km_s)
        shift = shift_mm_max * 1e-6
        n_pos = int(np.count_nonzero(row_of(case.att, case.rrdot_km_s + shift) != base))
        n_neg = int(np.count_nonzero(row_of(case.att, case.rrdot_km_s - shift) != base))
        print(
            f"{case.name}, 行平移 +{shift_mm_max:g} 与 -{shift_mm_max:g} mm/s 时"
            f"标签变化列数 {n_pos} 与 {n_neg}（共 {rho_grid.size} 列）"
        )
        t_s, alpha, delta = synthesize_arc(case, band6, c, sys_)
        cov_a, _ = fit_covariance(t_s, alpha * np.cos(delta), RAD_PER_ARCSEC)
        cov_d, _ = fit_covariance(t_s, delta, RAD_PER_ARCSEC)
        draws = mc_draws(case.att, cov_a, cov_d, rng)
        truth_rid = case.diag.zone_ids[0]
        for sigma_mm in SIGMA_RRDOT_SWEEP_MM_S:
            sigma = sigma_mm * 1e-6
            spans = []
            ovs = []
            for d_al, d_de, d_ad, d_dd in draws:
                rrd_meas = case.rrdot_km_s + rng.normal(0.0, sigma)
                row = row_of(case.att.perturbed(d_al, d_de, d_ad, d_dd), rrd_meas)
                spans.append(mask_area((row >> truth_rid & 1).astype(bool), w_rho))
                best = 0.0
                for i, ra in enumerate(ALL_REGION_IDS):
                    for rb in ALL_REGION_IDS[i + 1 :]:
                        ov, _, _ = overlap_index(row, w_rho, ra, rb)
                        best = max(best, ov)
                ovs.append(best)
            print(f"{case.name}, {sigma_mm:g}, {np.median(spans):.0f}, {np.median(ovs):.4f}")

    if args.npz:
        payload = {"rho_grid": rho_grid, "rrdot_grid": rrdot_grid}
        for case in cases:
            payload[f"bits_{case.name}"] = domap[case.name]
            # 精确行随域图一并写入文件：真值 rho_dot 不在网格节点上，行结构表以此为准。
            payload[f"row_{case.name}"] = row_of(case.att, case.rrdot_km_s)
        np.savez_compressed(args.npz, **payload)
        print(f"\n域图与 rho_dot 精确行已写入 {args.npz}")
    print("\nALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
