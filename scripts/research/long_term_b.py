"""长期准 Floquet 变换 B(t) 与常数标准形（#992）。

研究包 ``dro_ephem_model_20261206`` 的 ``integrable/dm_B_build``、``dm_B_select``、
``dm_B_chain`` 与 ``dm_B_at`` 按 Python 重写：在 #996 的参考轨道与 #995 的起始变换 B0
之上构造长期准 Floquet 变换 B(t) 与常数标准形 D，输出节点 B、0.5 天采样 B 与诊断量。

B(t) = Phi(t) B0 exp(-D t)，B^T J B = J_s，D 是剪切对加两个椭圆对的直和，列序为
(q1, p1, q2, p2, q3, p3)：切向列 b1（沿轨相位）、作用量列 b2（尺寸）、面内两列、
面外两列。节点上满足 B_{j+1} = Phi_j B_j exp(-D h) 并逐点做辛投影。

选取
----

第一步按平衡规范缩放起始变换并做辛 Gram-Schmidt：b1 乘 lambda0，b2 乘 1/lambda0，
kappa 乘 1/lambda0^2。第二步在解族 B'(t) = B(t) exp(D0 t) X exp(-D' t)（X 属于
Sp(J_s)，D' 属于 sp(J_s)）上用两级 Levenberg-Marquardt 选取节点上 sum ||B'||_F^2
最小的成员。第一级只放开切向误差 s、中心化 c、选取参数 mu 与 kappa，第二级放开
X 的 19 个方向与 kappa、w、nu_v 共 22 个参数。分块对角的 D 下耦合参数 u、v 固定为
零，与研究包 ``dm_B_select`` 相同。

准则在两个椭圆频率上是平坦的：exp(-D' t) 在两个椭圆块上是正交阵，右乘它不改
Frobenius 范数，与 X 的形状无关。w 与 nu_v 因此是准则的零空间方向，选取结果只反映
起始变换的 nu_p、nu_v 与优化路径，不是拟合出的频率。第三步用选定的 B(0) 与 D 在精确
节点链上重建 B，并给出 0.5 天采样。

``select_window`` 按研究包 ``dm_B_select`` 的 ``window`` 限制参与准则的节点范围，
先按节点历元筛选，再从窗口内第一个节点起取步长。窗口只影响选取，B 与 D 仍在整条
节点链上重建。研究包 ``dm_B_build`` 对同一条轨道做两次选取：±300 年窗口与全时段。

运行（仓库根目录，不需要内核）::

    .venv/bin/python scripts/research/long_term_b.py --run \
        --floquet ~/codes/e2m2e-research/artifacts/issue995/floquet_start_s46m/manifest.json \
        --orbit ~/codes/e2m2e-research/artifacts/issue996/ephem_dro_s46m_140y/manifest.json \
        --output scripts/research/output/long_term_b_s46m

全时段轨道上的 ±300 年选取（#998）::

    .venv/bin/python scripts/research/long_term_b.py --run \
        --floquet ~/codes/e2m2e-research/artifacts/issue995/floquet_start_s46m/manifest.json \
        --orbit ~/codes/e2m2e-research/artifacts/issue998/ephem_dro_s46m_full/manifest.json \
        --select-window -300 300 \
        --output scripts/research/output/long_term_b_s46m_p300

默认 pytest 不执行长弧，只覆盖解析合成网格与 ±0.1 年短弧。
"""

from __future__ import annotations

import argparse
import os
import sys
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import NamedTuple, cast

import numpy as np
from scipy.linalg import expm, logm
from scipy.optimize import least_squares

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.dro_model.manifest import (  # noqa: E402
    input_entry,
    read_manifest,
    write_manifest,
)
from scripts.research.dro_model.products import (  # noqa: E402
    LONG_TERM_B_PRODUCT,
    MAX_FUNCTION_EVALUATIONS,
    LongTermB,
)
from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DAY_S,
    EXTERNAL_MU,
    MU_EARTH,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
    default_de430_path,
)
from scripts.research.ephem_dro_reference import (  # noqa: E402
    S46M_PRESET,
    SYMPLECTIC_J,
    YEAR_DAYS,
    rotating_axes,
    to_rotating,
)
from scripts.research.floquet_start import (  # noqa: E402
    J_S,
    LAMBDA0_REF,
    RATIO_REF,
    AcceptanceCheck,
    FloquetStart,
    basis_scale,
    symplectic_gram_schmidt,
)
from scripts.research.floquet_start import load_products as load_floquet_start  # noqa: E402

__all__ = [
    "CONTINUITY_TOLERANCE",
    "DEFAULT_STRIDE",
    "FREE_PARAMETERS",
    "MAX_FUNCTION_EVALUATIONS",
    "NORMALIZED_DEFECT_TOLERANCE",
    "REQUIRED_COVERAGE_YEARS",
    "SELECTION_SCALE",
    "STAGE_ONE_PARAMETERS",
    "STATE_TOLERANCE",
    "SYMPLECTIC_TOLERANCE",
    "S46M_EXPECT",
    "BAtTime",
    "LongTermB",
    "ReferenceGrid",
    "ResearchExpectation",
    "build_long_term_b",
    "column_rms",
    "constant_normal_form_defect",
    "evaluate_acceptance",
    "evaluate_b",
    "format_report",
    "load_products",
    "load_reference_grid",
    "main",
    "write_products",
]

#: 选取用的节点步长（研究包 dm_B_select 的缺省值）。
DEFAULT_STRIDE = 8
#: B 相对 J_s 的最大元素误差上限。
SYMPLECTIC_TOLERANCE = 1e-12
#: 节点递推相对缺陷上限。
CONTINUITY_TOLERANCE = 1e-14
#: 归一化辛缺陷上限。研究包 S46m 全时段的最大值是 7.7e-15，这里取同一量级。
NORMALIZED_DEFECT_TOLERANCE = 1e-14
#: 长期准 Floquet 变换 B(t) 至少要覆盖的窗口，年。
REQUIRED_COVERAGE_YEARS = (-60.0, 140.0)
#: 起始变换的初值与参考轨道 ET 0 采样状态的最大差，6 维状态的 2 范数，LU 与 LU/TU 混合。
#: 研究包要求起始变换与参考轨道属于同一个状态，不一致时选取会落到 kappa 接近零的坏的局部极小。
STATE_TOLERANCE = 1e-9
#: 读回长期准 Floquet 变换 B(t) 结果文件时接受的 manifest 编号与旧结果文件的规则见
#: :data:`scripts.research.dro_model.manifest.LEGACY_SCHEMAS`。#992 的第一版结果文件没有
#: ``select_window`` 字段，读回时用节点跨度补齐。第一版的乘积本来就按整条节点链统计。
_PRODUCT_NAME = LONG_TERM_B_PRODUCT
_MANIFEST_NAME = "manifest.json"
#: 把段内 STM 投影到辛流形的极分解步数（研究包做两步）。
PROJECTION_STEPS = 2
#: 选取参数的尺度（研究包 dm_B_build 的 sc）：19 个 X 方向、kappa、w、u、v、nu_v。
SELECTION_SCALE = np.array(
    [1e-3, 1.0, 1e-2, 1e-5, 1e-5, 1e-5, 1e-5, 1e-1, 1e-1]
    + [1e-2] * 10
    + [1e-4, 1e-6, 1e-5, 1e-5, 1e-7]
)
#: 选取参数 theta 的下标：19 个 X 方向之后依次是 kappa、w、u、v、nu_v。
_THETA_KAPPA = 19
_THETA_W = 20
_THETA_U = 21
_THETA_V = 22
_THETA_NU_V = 23
#: 第一级选取放开的参数：切向误差 s、中心化 c、选取参数 mu 与 kappa。
STAGE_ONE_PARAMETERS = (0, 1, 2, _THETA_KAPPA)
#: 分块对角的 D 下不放开的耦合参数 u、v。
COUPLED_PARAMETERS = (_THETA_U, _THETA_V)
#: 第二级放开的参数：X 的 19 个方向与 kappa、w、nu_v，共 22 个。
FREE_PARAMETERS = tuple(
    index for index in range(SELECTION_SCALE.size) if index not in COUPLED_PARAMETERS
)


@dataclass(frozen=True)
class ResearchExpectation:
    """研究包 ``pipeline/dm_presets.m`` 记录的 S46m 研究记录。

    两个频率取自 ``ephem_dro_reference`` 的参考轨道预设 ``S46M_PRESET.expect``，起始变换、
    参考轨道与长期准 Floquet 变换 B(t) 不各自记一份。kappa、乘积与两个缺陷上限按研究包
    记录，属 ADR 0055 的结果性数值，只作人工对照，不进断言。

    Attributes:
        nu_p: 面内椭圆频率，rad/TU。
        nu_v: 面外椭圆频率，rad/TU。
        kappa_p300: ±300 年窗口选取的剪切系数。
        kappa_full: 全时段（-449 到 +600 年）选取的剪切系数。
        product_p300: ±300 年窗口上 rms|b1| 与 rms|b2| 的乘积。
        product_full: 全时段上 rms|b1| 与 rms|b2| 的乘积。
        continuity_max: 全时段的节点连续性缺陷最大值。
        normalized_defect_max: 全时段的归一化辛缺陷最大值。
    """

    nu_p: float = cast(float, S46M_PRESET.expect["nu_p"])
    nu_v: float = cast(float, S46M_PRESET.expect["nu_v"])
    kappa_p300: float = -0.9387750
    kappa_full: float = -0.6979300
    product_p300: float = 9.0
    product_full: float = 11.2
    continuity_max: float = 6.3e-15
    normalized_defect_max: float = 7.7e-15


#: S46m 的研究记录。
S46M_EXPECT = ResearchExpectation()


@dataclass(frozen=True, eq=False)
class ReferenceGrid:
    """长期准 Floquet 变换 B(t) 用到的参考轨道网格。

    Attributes:
        node_et: 节点历元，s，形状 ``(M,)``，等间距 2 天，含 ET -0.5 天的节点。
        sample_et: 0.5 天采样的历元，s，形状 ``(4(M-1)+1,)``。
        sample_states: 采样状态，地心 J2000，形状 ``(4(M-1)+1, 6)``。
        stm_rotating: 段内 0.5、1、1.5、2 天处换到旋转系的 STM，形状 ``(M-1, 4, 6, 6)``。
    """

    node_et: np.ndarray
    sample_et: np.ndarray
    sample_states: np.ndarray
    stm_rotating: np.ndarray


def _project_symplectic(matrix: np.ndarray, target: np.ndarray) -> np.ndarray:
    """一阶极分解步：``M <- M + M (target (M^T J M - target)) / 2``。

    ``target`` 是 ``J`` 时把 STM 投影到辛流形，是 ``J_s`` 时把 B 投影到
    ``B^T J B = J_s``。这一步与 sp 正交，不沿中性方向移动 B。
    """
    defect = matrix.transpose(*range(matrix.ndim - 2), -1, -2) @ SYMPLECTIC_J @ matrix - target
    return matrix + matrix @ (0.5 * target @ defect)


def _symplectic_inverse(matrix: np.ndarray) -> np.ndarray:
    """辛矩阵的逆 ``-J M^T J``。"""
    return -SYMPLECTIC_J @ matrix.transpose(*range(matrix.ndim - 2), -1, -2) @ SYMPLECTIC_J


def _exp_d(d: np.ndarray, t: np.ndarray) -> np.ndarray:
    """``exp(D t)`` 的解析式，形状 ``(N, 6, 6)``，D 是剪切对加两个椭圆对的直和。"""
    t = np.asarray(t, dtype=float).reshape(-1)
    out = np.zeros((t.size, 6, 6))
    out[:, 0, 0] = 1.0
    out[:, 1, 1] = 1.0
    out[:, 0, 1] = d[0, 1] * t
    for start in (2, 4):
        angle = d[start + 1, start] * t
        out[:, start, start] = np.cos(angle)
        out[:, start + 1, start + 1] = np.cos(angle)
        out[:, start, start + 1] = -np.sin(angle)
        out[:, start + 1, start] = np.sin(angle)
    return out


def _symmetric_generator(theta: np.ndarray) -> np.ndarray:
    """X 的对称生成元（研究包 dm_B_select 的 symS）。"""
    s = np.zeros((6, 6))
    s[0, 0], s[1, 1], s[0, 1] = theta[0], theta[1], theta[2]
    s[0, 2:6] = theta[3:7]
    s[1, 2:6] = theta[7:11]
    s[2, 2], s[3, 3], s[2, 3] = theta[11], -theta[11], theta[12]
    s[4, 4], s[5, 5], s[4, 5] = theta[13], -theta[13], theta[14]
    s[2, 4:6] = theta[15:17]
    s[3, 4:6] = theta[17:19]
    return s + np.triu(s, 1).T


def _normal_form(theta: np.ndarray) -> np.ndarray:
    """选取参数给出的常数标准形 ``D' = -J_s S'``，u 与 v 取零。"""
    s = np.zeros((6, 6))
    s[1, 1] = -theta[_THETA_KAPPA]
    s[2, 2] = s[3, 3] = theta[_THETA_W]
    s[4, 4] = s[5, 5] = theta[_THETA_NU_V]
    return -J_S @ s


def _chain(
    phi: np.ndarray, b_start: np.ndarray, d: np.ndarray, anchor: int, step: float
) -> np.ndarray:
    """从 B(0) = b_start 出发的精确节点链，零时刻在锚定节点之后 0.5 天。

    前向取 ``B_{j+1} = proj(Phi_j B_j exp(-D h))``，后向取辛逆传递，每个节点都做辛投影。
    """
    segments = phi.shape[0]
    node_b = np.empty((segments + 1, 6, 6))
    node_b[anchor] = _project_symplectic(
        _symplectic_inverse(phi[anchor, 0]) @ b_start @ expm(d * step / 4), J_S
    )
    forward = expm(-d * step)
    backward = expm(d * step)
    for j in range(anchor, segments):
        node_b[j + 1] = _project_symplectic(phi[j, 3] @ node_b[j] @ forward, J_S)
    for j in range(anchor - 1, -1, -1):
        node_b[j] = _project_symplectic(
            _symplectic_inverse(phi[j, 3]) @ node_b[j + 1] @ backward, J_S
        )
    return node_b


def _samples(phi: np.ndarray, node_b: np.ndarray, d: np.ndarray, step: float) -> np.ndarray:
    """0.5 天采样上的 B：``B(t_j + k h/4) = Phi_{j,k} B_j exp(-D k h/4)``。"""
    segments = phi.shape[0]
    out = np.empty((4 * segments + 1, 6, 6))
    out[0] = node_b[0]
    for k in range(4):
        out[1 + k :: 4] = phi[:, k] @ node_b[:-1] @ expm(-d * (k + 1) * step / 4)
    return out


def _symplectic_defects(b: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """各矩阵相对 ``J_s`` 的辛缺陷：Frobenius 范数、归一化最大元素与最大元素。"""
    defect = b.transpose(0, 2, 1) @ SYMPLECTIC_J @ b - J_S
    columns = np.linalg.norm(b, axis=1)
    return (
        np.linalg.norm(defect, axis=(1, 2)),
        np.max(np.abs(defect) / (columns[:, :, None] * columns[:, None, :]), axis=(1, 2)),
        np.max(np.abs(defect), axis=(1, 2)),
    )


def _continuity(phi: np.ndarray, node_b: np.ndarray, d: np.ndarray, step: float) -> np.ndarray:
    """节点递推的相对 Frobenius 缺陷 ``|B_{j+1} - Phi_j B_j exp(-D h)|_F / |B_{j+1}|_F``。"""
    residual = node_b[1:] - phi[:, 3] @ node_b[:-1] @ expm(-d * step)
    return np.linalg.norm(residual, axis=(1, 2)) / np.linalg.norm(node_b[1:], axis=(1, 2))


def _initial_parameters(d0: np.ndarray) -> np.ndarray:
    """选取参数的初值：X 为单位阵，kappa、w、nu_v 取起始变换在平衡规范下的值。"""
    theta = np.zeros(SELECTION_SCALE.size)
    theta[_THETA_KAPPA] = d0[0, 1]
    theta[_THETA_W] = d0[3, 2]
    theta[_THETA_NU_V] = d0[5, 4]
    return theta


def _selection_residual(
    base: np.ndarray, d0: np.ndarray, ts: np.ndarray, theta: np.ndarray
) -> np.ndarray:
    """族成员在节点上的残差 ``vec(B(t_j) exp(D0 t_j) X exp(-D' t_j)) / sqrt(ns)``。

    平方和是节点上 ``||B||_F^2`` 的均值，即选取准则。
    """
    x = expm(-J_S @ _symmetric_generator(theta))
    g = _exp_d(d0, ts) @ x @ _exp_d(_normal_form(theta), -ts)
    return (base @ g).reshape(-1) / np.sqrt(ts.size)


def _select(
    base: np.ndarray,
    d0: np.ndarray,
    node_et: np.ndarray,
    stride: int,
    window: tuple[float, float],
    max_evaluations: int = MAX_FUNCTION_EVALUATIONS,
) -> tuple[np.ndarray, float, float, float, tuple[int, ...], tuple[int, ...]]:
    """两级 Levenberg-Marquardt 选取。

    返回参数、选取前、第一级后、第二级后的准则值，以及四次求解的函数求值数与终止状态。
    雅可比用中心差分（研究包 ``lsqnonlin`` 的 ``FiniteDifferenceType`` 取 ``central``）。
    每级从上一级的解出发连续求解两次，第二次用于消除第一次在步长容差处停下的残余。
    窗口按研究包 ``dm_B_select`` 的方式先按节点历元筛选，再从窗口内第一个节点起取步长。
    """
    node_t = node_et / TU
    sel = np.flatnonzero(_window_mask(node_et, window))
    sel = sel[::stride]
    ts = node_t[sel]
    b_sel = base[sel]
    evaluations: list[int] = []
    status: list[int] = []

    def solve(free: np.ndarray, template: np.ndarray) -> tuple[np.ndarray, float]:
        """放开 ``free`` 指定的参数，从 ``template`` 出发求解两次，返回参数与起始准则值。"""

        def fill(z: np.ndarray) -> np.ndarray:
            theta = template.copy()
            theta[free] = z * SELECTION_SCALE[free]
            return theta

        def residual(z: np.ndarray) -> np.ndarray:
            return _selection_residual(b_sel, d0, ts, fill(z))

        z0 = template[free] / SELECTION_SCALE[free]
        r0 = residual(z0)
        options = {
            "method": "lm",
            "jac": "3-point",
            "ftol": 1e-15,
            "xtol": 1e-14,
            "gtol": 1e-14,
            "max_nfev": max_evaluations,
        }
        solution = least_squares(residual, z0, **options)
        evaluations.append(int(solution.nfev))
        status.append(int(solution.status))
        solution = least_squares(residual, solution.x, **options)
        evaluations.append(int(solution.nfev))
        status.append(int(solution.status))
        return fill(solution.x), float(r0 @ r0)

    def cost_of(theta: np.ndarray) -> float:
        """给定全部参数时的准则值。"""
        r = _selection_residual(b_sel, d0, ts, theta)
        return float(r @ r)

    theta0 = _initial_parameters(d0)
    theta1, cost0 = solve(np.array(STAGE_ONE_PARAMETERS), theta0)
    theta2, _ = solve(np.array(FREE_PARAMETERS), theta1)
    return theta2, cost0, cost_of(theta1), cost_of(theta2), tuple(evaluations), tuple(status)


def build_long_term_b(
    reference_orbit: ReferenceGrid,
    floquet_start: FloquetStart,
    *,
    stride: int = DEFAULT_STRIDE,
    select_window: tuple[float, float] | None = None,
    max_evaluations: int = MAX_FUNCTION_EVALUATIONS,
) -> LongTermB:
    """由参考轨道与起始变换 B0 构造长期准 Floquet 变换 B(t)。

    Args:
        reference_orbit: 参考轨道网格，或带同样四个数组的 ``ReferenceOrbit``。
        floquet_start: #995 的起始变换 B0。
        stride: 选取用的节点步长。
        select_window: 选取窗口 ``(起点, 终点)``，单位年，缺省取整条节点链的跨度。
            窗口只限制哪些节点参与选取准则，B 与 D 仍在整条节点链上重建。
        max_evaluations: 每次 Levenberg-Marquardt 求解的函数求值上限。

    Returns:
        长期准 Floquet 变换 B(t)、常数标准形、节点与采样上的 B(t) 以及诊断量。
    """
    if stride < 1:
        raise ValueError("选取用的节点步长必须为正。")
    grid = ReferenceGrid(
        node_et=np.asarray(reference_orbit.node_et, dtype=float),
        sample_et=np.asarray(reference_orbit.sample_et, dtype=float),
        sample_states=np.asarray(reference_orbit.sample_states, dtype=float),
        stm_rotating=np.asarray(reference_orbit.stm_rotating, dtype=float),
    )
    node_et = grid.node_et
    if node_et.ndim != 1 or node_et.size < 3:
        raise ValueError(f"节点历元的形状是 {node_et.shape}，应为一维且不少于 3 个节点。")
    segments = node_et.size - 1
    if grid.stm_rotating.shape != (segments, 4, 6, 6):
        raise ValueError(
            f"段内 STM 的形状是 {grid.stm_rotating.shape}，应为 ({segments}, 4, 6, 6)。"
        )
    if grid.sample_et.shape != (4 * segments + 1,) or grid.sample_states.shape != (
        4 * segments + 1,
        6,
    ):
        raise ValueError(f"采样历元或采样状态的形状与 {segments} 个节点段不符。")
    if not np.allclose(np.diff(node_et), 2.0 * DAY_S, rtol=0.0, atol=1e-6):
        raise ValueError("节点历元必须等间距 2 天。")
    expected_samples = node_et[0] + 0.5 * DAY_S * np.arange(4 * segments + 1)
    if not np.allclose(grid.sample_et, expected_samples, rtol=0.0, atol=1e-6):
        raise ValueError("采样历元必须是从首个节点起每 0.5 天一个。")
    if not (
        np.isfinite(grid.sample_states).all()
        and np.isfinite(grid.stm_rotating).all()
        and np.isfinite(floquet_start.b0).all()
        and np.isfinite(floquet_start.d).all()
    ):
        raise ValueError("采样状态、段内 STM 与起始变换必须有限。")
    anchor = np.flatnonzero(np.abs(node_et + 0.5 * DAY_S) < 1.0)
    if anchor.size != 1:
        raise ValueError("节点网格里没有唯一的 ET -0.5 天节点。")
    anchor_index = int(anchor[0])
    if not (0 < anchor_index < segments):
        raise ValueError("ET -0.5 天的节点必须落在节点段内部。")
    state_difference = float(
        np.linalg.norm(grid.sample_states[4 * anchor_index + 1] - floquet_start.propagation.x0)
    )
    if state_difference > STATE_TOLERANCE:
        raise ValueError(
            f"起始变换与参考轨道不是同一个状态：ET 0 的状态相差 {state_difference:.3e}，"
            f"超过 {STATE_TOLERANCE:g}。"
        )

    ratio, lambda0 = basis_scale(floquet_start.b0)
    b0 = symplectic_gram_schmidt(
        floquet_start.b0 @ np.diag([lambda0, 1.0 / lambda0, 1.0, 1.0, 1.0, 1.0])
    )
    d0 = floquet_start.d.copy()
    d0[0, 1] /= lambda0**2

    stm_defect_before = float(
        np.max(
            np.linalg.norm(
                grid.stm_rotating.transpose(0, 1, 3, 2) @ SYMPLECTIC_J @ grid.stm_rotating
                - SYMPLECTIC_J,
                axis=(2, 3),
            )
        )
    )
    phi = grid.stm_rotating
    for _ in range(PROJECTION_STEPS):
        phi = _project_symplectic(phi, SYMPLECTIC_J)
    stm_defect_after = float(
        np.max(
            np.linalg.norm(
                phi.transpose(0, 1, 3, 2) @ SYMPLECTIC_J @ phi - SYMPLECTIC_J, axis=(2, 3)
            )
        )
    )

    node_t = node_et / TU
    step = float(node_t[1] - node_t[0])
    base = _chain(phi, b0, d0, anchor_index, step)
    window = (
        (_years(node_et[0]), _years(node_et[-1]))
        if select_window is None
        else (float(select_window[0]), float(select_window[1]))
    )
    if window[0] > window[1]:
        raise ValueError(f"选取窗口的起点 {window[0]} 年晚于终点 {window[1]} 年。")
    if not np.any(_window_mask(node_et, window)):
        raise ValueError(f"选取窗口 {window[0]} 到 {window[1]} 年内没有节点。")
    theta, cost0, cost_stage1, cost1, evaluations, status = _select(
        base, d0, node_et, stride, window, max_evaluations
    )

    b_start = b0 @ expm(-J_S @ _symmetric_generator(theta))
    d = _normal_form(theta)
    node_b = _chain(phi, b_start, d, anchor_index, step)
    sample_b = _samples(phi, node_b, d, step)
    symplectic, normalized, element = _symplectic_defects(sample_b)
    return LongTermB(
        b0=b_start,
        d=d,
        kappa=float(theta[_THETA_KAPPA]),
        nu_p=float(theta[_THETA_W]),
        nu_v=float(theta[_THETA_NU_V]),
        theta=theta,
        ratio=ratio,
        lambda0=lambda0,
        stride=stride,
        select_window=window,
        node_et=node_et,
        sample_et=grid.sample_et,
        node_b=node_b,
        sample_b=sample_b,
        sample_states=grid.sample_states,
        anchor_index=anchor_index,
        continuity=_continuity(phi, node_b, d, step),
        symplectic=symplectic,
        normalized_defect=normalized,
        node_defect=float(np.max(_symplectic_defects(node_b)[2])),
        sample_defect=float(np.max(element)),
        cost0=cost0,
        cost_stage1=cost_stage1,
        cost1=cost1,
        lm_evaluations=evaluations,
        lm_status=status,
        stm_defect_before=stm_defect_before,
        stm_defect_after=stm_defect_after,
        max_evaluations=max_evaluations,
    )


class BAtTime(NamedTuple):
    """任意时刻的 B(t) 与参考状态。

    Attributes:
        b: B(t)，形状 ``(N, 6, 6)``。
        rotating: 参考轨道的月心旋转正则坐标 ``[q; p]``，形状 ``(N, 6)``。
        inertial: 参考轨道的地心 J2000 状态，形状 ``(N, 6)``。
        axes: 时刻处月球的旋转系 ``C = [e_x e_y e_z]``，形状 ``(N, 3, 3)``。
    """

    b: np.ndarray
    rotating: np.ndarray
    inertial: np.ndarray
    axes: np.ndarray


def _moon_frame(ephemeris: De430Ephemeris, t: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """时刻 ``t``（TU）处月球的地心位置、速度与旋转系 ``C``。

    历元按 2 天节点段拆成整数秒节点加段内偏移，与积分器的分段方式一致。
    """
    node_et = (2 * int(np.floor((t * TU / DAY_S + 0.5) / 2.0)) - 0.5) * DAY_S
    moon = ephemeris.evaluate_split(node_et, t * TU - node_et)
    return (
        moon.positions[0, 0],
        moon.velocities[0, 0],
        rotating_axes(moon.positions[:, 0], moon.velocities[:, 0])[0],
    )


def evaluate_b(
    long_term_b: LongTermB,
    t: float | np.ndarray,
    *,
    kernel_path: str | os.PathLike[str] | None = None,
) -> BAtTime:
    """任意时刻的 B(t) 与参考状态，不插值。

    采样点上直接取存储值。采样点之间从前一个采样出发用 GBS 积分器带 STM 传播到
    ``t``，``B(t) = Phi_rot(t, t_s) B(t_s) exp(-D (t - t_s))``。

    Args:
        long_term_b: 长期准 Floquet 变换 B(t)。
        t: 时刻，TU，从 J2000 TDB 起算，标量或一维数组。
        kernel_path: DE430 内核路径，缺省取 ``SPICE_KERNEL_DIR`` 下的 de430.bsp。

    Returns:
        各时刻的 B、月心旋转坐标、地心 J2000 状态与月球旋转系。

    Raises:
        ValueError: 时刻超出 B(t) 的时间覆盖，或形状不是一维。
    """
    times = np.atleast_1d(np.asarray(t, dtype=float))
    if times.ndim != 1:
        raise ValueError(f"时刻的形状是 {times.shape}，应为一维数组或标量。")
    sample_t = long_term_b.sample_et / TU
    if np.any(times < sample_t[0]) or np.any(times > sample_t[-1]):
        raise ValueError("时刻超出 B 的时间覆盖。")
    ephemeris = De430Ephemeris.from_file(
        default_de430_path() if kernel_path is None else Path(kernel_path)
    )
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    index = np.clip(np.searchsorted(sample_t, times, side="right") - 1, 0, sample_t.size - 1)

    b = np.empty((times.size, 6, 6))
    rotating = np.empty((times.size, 6))
    inertial = np.empty((times.size, 6))
    axes = np.empty((times.size, 3, 3))
    for n in range(times.size):
        start = int(index[n])
        tau = times[n] - sample_t[start]
        state = long_term_b.sample_states[start]
        if tau > 0.0:
            state, stm = integrator.integrate(state, sample_t[start], times[n], with_stm=True)
            assert stm is not None
            state = state[0]
            _, _, axes_start = _moon_frame(ephemeris, sample_t[start])
            r_m, v_m, axes_end = _moon_frame(ephemeris, times[n])
            phi = to_rotating(stm, axes_end[None], axes_start[None])[0]
            b[n] = phi @ long_term_b.sample_b[start] @ expm(-long_term_b.d * tau)
        else:
            r_m, v_m, axes_end = _moon_frame(ephemeris, times[n])
            b[n] = long_term_b.sample_b[start]
        inertial[n] = state
        axes[n] = axes_end
        rotating[n] = np.concatenate(
            [axes_end.T @ (state[:3] - r_m), axes_end.T @ (state[3:] - v_m)]
        )
    return BAtTime(b, rotating, inertial, axes)


# ---------------------------------------------------------------------------
# 结果文件
# ---------------------------------------------------------------------------


def _years(et: float) -> float:
    """历元（s）换成年。"""
    return float(et) / DAY_S / YEAR_DAYS


def _window_mask(node_et: np.ndarray, window: tuple[float, float]) -> np.ndarray:
    """落在选取窗口内的节点掩码。

    年份与 :func:`_years` 用同一个表达式，缺省窗口（整条节点链的跨度）恰好选中全部
    节点，不会因浮点舍入漏掉首尾节点。
    """
    years = node_et / DAY_S / YEAR_DAYS
    return (years >= window[0]) & (years <= window[1])


def column_rms(result: LongTermB) -> tuple[float, float, float]:
    """选取窗口内节点上切向列与作用量列的均方根范数，以及两者的乘积（与规范无关）。

    研究包 ``dm_B_build`` 的乘积在选取窗口内的节点上统计：±300 年选取只统计 ±300 年
    内的节点，全时段选取统计全部节点。
    """
    node_b = result.node_b[_window_mask(result.node_et, result.select_window)]
    b1 = np.sqrt(np.mean(np.sum(node_b[:, :, 0] ** 2, axis=1)))
    b2 = np.sqrt(np.mean(np.sum(node_b[:, :, 1] ** 2, axis=1)))
    return float(b1), float(b2), float(b1 * b2)


def constant_normal_form_defect(
    reference_orbit: ReferenceGrid,
    result: LongTermB,
) -> np.ndarray:
    """每个 2 天节点段上有效常数标准形与 ``D`` 的最大差，验证 A2 的常数性。

    研究包 ``validation/dm_val_nf`` 的定义：段内变换后的流是
    ``E_j = B_{j+1}^{-1} Phi_j B_j``，有效常数矩阵 ``D_j = log(E_j) / h``，
    哈密顿形式 ``S_j = -J_s D_j``。``S_j`` 与 ``D`` 给出的 ``S`` 的差逐段取最大元素，
    量纲为一。``B`` 的逆按研究包的写法 ``-J_s B^T J`` 计算，``J`` 是标准辛形式，
    ``J_s`` 是起始变换与长期准 Floquet 变换 B(t) 的目标形式。

    Args:
        reference_orbit: 参考轨道，提供 2 天节点上的旋转系 STM。
        result: 长期准 Floquet 变换 B(t)，提供节点上的 B(t) 与常数标准形 ``D``。

    Returns:
        逐段的 ``max |S_j - S|``，形状 ``(节点段数,)``。

    Raises:
        ValueError: 节点网格与 STM 的段数不符，或节点历元不是等间距 2 天。
    """
    segments = result.node_et.size - 1
    if reference_orbit.stm_rotating.shape != (segments, 4, 6, 6):
        raise ValueError(
            f"STM 的形状是 {reference_orbit.stm_rotating.shape}，应为 ({segments}, 4, 6, 6)。"
        )
    node_t = result.node_et / TU
    step = node_t[1] - node_t[0]
    if not np.allclose(np.diff(node_t), step, rtol=0.0, atol=1e-9 * step):
        raise ValueError("节点历元必须等间距。")
    target = -J_S @ result.d
    defects = np.empty(segments)
    for j in range(segments):
        symplectic_inverse = -J_S @ result.node_b[j + 1].T @ SYMPLECTIC_J
        effective = symplectic_inverse @ reference_orbit.stm_rotating[j, 3] @ result.node_b[j]
        generator = np.real(logm(effective)) / step
        defects[j] = float(np.max(np.abs(-J_S @ generator - target)))
    return defects


def _relative(value: float, expected: float) -> float:
    """相对差 ``|value - expected| / |expected|``。"""
    return abs(value - expected) / abs(expected)


def write_products(
    result: LongTermB,
    out_dir: str | os.PathLike[str],
    *,
    checks: Sequence[AcceptanceCheck] = (),
    floquet_manifest: str | os.PathLike[str] | None = None,
    orbit_manifest: str | os.PathLike[str] | None = None,
) -> Path:
    """把长期准 Floquet 变换 B(t) 写成 npz 与 manifest，返回 manifest 路径。

    manifest 记录窗口、节点数、平衡规范、选取参数、准则值、诊断量、与研究记录的对照、
    验收判定与结果文件的校验和。给出起始变换与参考轨道的 manifest 路径时，另记两份
    输入结果文件的校验和。

    Args:
        result: 长期准 Floquet 变换 B(t)。
        out_dir: 结果文件目录，不存在时创建。
        checks: 验收判定，写进 manifest。
        floquet_manifest: #995 起始变换结果文件的 manifest 路径。
        orbit_manifest: 参考轨道结果文件的 manifest 路径。

    Returns:
        manifest 路径。
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    product = out / _PRODUCT_NAME
    np.savez_compressed(product, **result.arrays())

    expected = S46M_EXPECT
    rms_b1, rms_b2, product_rms = column_rms(result)
    years = (_years(result.node_et[0]), _years(result.node_et[-1]))
    sections: dict[str, object] = {
        "window": {
            "node_et_start_s": float(result.node_et[0]),
            "node_et_end_s": float(result.node_et[-1]),
            "start_years": years[0],
            "end_years": years[1],
            "node_count": int(result.node_et.size),
            "segment_count": int(result.node_et.size - 1),
            "sample_interval_s": 0.5 * DAY_S,
            "sample_count": int(result.sample_et.size),
            "anchor_index": result.anchor_index,
        },
        "gauge": {
            "lambda0": result.lambda0,
            "r": result.ratio,
            "lambda0_ref": LAMBDA0_REF,
            "ratio_ref": RATIO_REF,
            "definition": (
                "lambda0 = lambda0_ref * sqrt(r / ratio_ref)，"
                "b1 乘 lambda0，b2 乘 1/lambda0，kappa 乘 1/lambda0^2"
            ),
        },
        "selection": {
            "stride": result.stride,
            "window_years": list(result.select_window),
            "free_parameters": list(FREE_PARAMETERS),
            "stage_one_parameters": list(STAGE_ONE_PARAMETERS),
            "scale": SELECTION_SCALE.tolist(),
            "theta": result.theta.tolist(),
            "cost0": result.cost0,
            "cost_stage1": result.cost_stage1,
            "cost1": result.cost1,
            "max_function_evaluations": result.max_evaluations,
            "function_evaluations": list(result.lm_evaluations),
            "status": list(result.lm_status),
            "status_note": (
                "四次求解依次是第一级的两次与第二级的两次，状态 0 表示达到函数求值上限，"
                "各级的结果取第二次求解"
            ),
            "criterion": "节点上 ||B||_F^2 的均值，分块对角的 D（u = v = 0）",
        },
        "diagnostics": {
            "continuity_max": float(np.max(result.continuity)),
            "continuity_median": float(np.median(result.continuity)),
            "symplectic_max": float(np.max(result.symplectic)),
            "normalized_defect_max": float(np.max(result.normalized_defect)),
            "node_defect": result.node_defect,
            "sample_defect": result.sample_defect,
            "stm_defect_before": result.stm_defect_before,
            "stm_defect_after": result.stm_defect_after,
            "rms_b1": rms_b1,
            "rms_b2": rms_b2,
            "product": product_rms,
        },
        "expected": {**asdict(expected), "source": "研究包 pipeline/dm_presets.m"},
        "comparison": {
            "window_years": list(result.select_window),
            "selection": (
                f"两级 Levenberg-Marquardt，节点步长 {result.stride}，"
                f"选取窗口 {result.select_window[0]:g} 到 {result.select_window[1]:g} 年，"
                "分块对角的 D（u = v = 0），准则为节点上 ||B||_F^2 的均值"
            ),
            "frequency_note": (
                "w 与 nu_v 是准则的零空间方向，选取结果只反映起始变换的频率与优化路径，"
                "不能作为与预设一致性的判据"
            ),
            "nu_p": {
                "computed": result.nu_p,
                "expected": expected.nu_p,
                "relative_difference": _relative(result.nu_p, expected.nu_p),
            },
            "nu_v": {
                "computed": result.nu_v,
                "expected": expected.nu_v,
                "relative_difference": _relative(result.nu_v, expected.nu_v),
            },
            "kappa": {
                "computed": result.kappa,
                "lambda0": result.lambda0,
                "research_p300": expected.kappa_p300,
                "research_full": expected.kappa_full,
                "note": (
                    "kappa 依赖规范与窗口：b1 乘 s、b2 除以 s 时 kappa 除以 s^2，"
                    "不同窗口的 kappa 不能直接比较"
                ),
            },
            "product": {
                "computed": product_rms,
                "research_p300": expected.product_p300,
                "research_full": expected.product_full,
                "note": "rms|b1| 与 rms|b2| 的乘积，与规范无关",
            },
        },
        "acceptance": [asdict(check) for check in checks],
    }
    if floquet_manifest is not None:
        inputs: dict[str, object] = {
            "floquet": input_entry(Path(floquet_manifest), "floquet_start.npz")
        }
        if orbit_manifest is not None:
            inputs["orbit"] = input_entry(Path(orbit_manifest), "reference_orbit.npz")
        sections["input"] = inputs
    return write_manifest(
        out / _MANIFEST_NAME,
        tool="long_term_b",
        sections=sections,
        files=[product],
    )


def load_products(manifest_path: str | os.PathLike[str]) -> LongTermB:
    """按 manifest 读回长期准 Floquet 变换 B(t)，先核对结果文件的校验和。

    第一版结果文件没有 ``select_window`` 字段，读回时用节点跨度补齐。第一版的乘积本来就按
    整条节点链统计，语义不变。

    Args:
        manifest_path: manifest 路径，结果文件在同一目录。

    Returns:
        长期准 Floquet 变换 B(t)。

    Raises:
        SchemaVersionError: manifest 的 schema 不是本版本接受的编号。
        ChecksumMismatchError: 结果文件缺失或校验和与 manifest 不符。
    """
    manifest_path = Path(manifest_path)
    read_manifest(manifest_path, tool="long_term_b")
    with np.load(manifest_path.parent / _PRODUCT_NAME) as data:
        values = {name: data[name] for name in data.files}
    window = None
    if "select_window" not in values:
        node_et = values["node_et"]
        window = (_years(node_et[0]), _years(node_et[-1]))
    return LongTermB.from_arrays(values, select_window=window)


def load_reference_grid(manifest_path: str | os.PathLike[str]) -> ReferenceGrid:
    """按参考轨道结果文件的 manifest 读回网格，先核对 schema 与文件校验和。

    Args:
        manifest_path: 参考轨道结果文件的 manifest 路径。

    Returns:
        节点历元、采样历元、采样状态与段内旋转系 STM。

    Raises:
        SchemaVersionError: manifest 的 schema 不是参考轨道结果文件接受的编号。
        ChecksumMismatchError: 结果文件缺失或校验和与 manifest 不符。
    """
    manifest_path = Path(manifest_path)
    read_manifest(manifest_path, tool="ephem_dro_reference")
    with np.load(manifest_path.parent / "reference_orbit.npz") as data:
        return ReferenceGrid(
            node_et=data["node_et"],
            sample_et=data["sample_et"],
            sample_states=data["sample_states"],
            stm_rotating=data["stm_rotating"],
        )


# ---------------------------------------------------------------------------
# 验收判定与报告
# ---------------------------------------------------------------------------


def evaluate_acceptance(result: LongTermB) -> tuple[AcceptanceCheck, ...]:
    """按任务要求的验收标准逐条判定长期准 Floquet 变换 B(t)。

    只判定结构层、选取收敛与时间覆盖。频率、kappa 与乘积的对照是结果性数值，写在
    报告与 manifest 的对照节里，不作判定。选取收敛看两级各自最后一次求解的终止状态，
    状态 0 表示达到函数求值上限，结果不可用。

    Args:
        result: 长期准 Floquet 变换 B(t)。

    Returns:
        逐条判定，含实测值、判据与结论。
    """
    defect = max(result.node_defect, result.sample_defect)
    continuity = float(np.max(result.continuity))
    normalized = float(np.max(result.normalized_defect))
    start, end = (_years(result.node_et[0]), _years(result.node_et[-1]))
    required_start, required_end = REQUIRED_COVERAGE_YEARS
    converged = float(result.lm_status[1] != 0) + float(result.lm_status[3] != 0)

    def within(name: str, description: str, value: float, tolerance: float) -> AcceptanceCheck:
        """实测值不超过阈值的判定，判据文案由阈值生成。"""
        return AcceptanceCheck(
            name, description, float(value), f"<= {tolerance:g}", value <= tolerance
        )

    return (
        within("b_symplectic", "B 相对 J_s 的最大元素误差", defect, SYMPLECTIC_TOLERANCE),
        within("continuity", "节点递推的相对连续性缺陷", continuity, CONTINUITY_TOLERANCE),
        within(
            "normalized_defect",
            "归一化辛缺陷的最大值",
            normalized,
            NORMALIZED_DEFECT_TOLERANCE,
        ),
        within("coverage_start", "窗口起点（年）", start, required_start),
        AcceptanceCheck(
            "coverage_end",
            "窗口终点（年）",
            float(end),
            f">= {required_end:g}",
            end >= required_end,
        ),
        AcceptanceCheck(
            "selection_converged",
            "两级选取中收敛的级数",
            converged,
            "== 2",
            converged == 2.0,
        ),
    )


def format_report(result: LongTermB, checks: Sequence[AcceptanceCheck]) -> str:
    """关键结果、与研究记录的对照与逐条验收判定的文本报告。"""
    expected = S46M_EXPECT
    start, end = _years(result.node_et[0]), _years(result.node_et[-1])
    _, _, product_rms = column_rms(result)
    window = result.select_window
    lines = [
        f"窗口 {start:.2f} 到 {end:.2f} 年，{result.node_et.size} 个节点，"
        f"{result.sample_et.size} 个 0.5 天采样",
        f"lambda0 {result.lambda0:.3f}，r {result.ratio:.4f}",
        f"选取（节点步长 {result.stride}，窗口 {window[0]:g} 到 {window[1]:g} 年）："
        f"cost 从 {result.cost0:.6g} 降到 "
        f"{result.cost_stage1:.6g} 再降到 {result.cost1:.6g}",
        f"kappa {result.kappa:.7f}，nu_p {result.nu_p:.9f}，nu_v {result.nu_v:.9f}",
        f"对照（选取窗口 {window[0]:g} 到 {window[1]:g} 年，两级 Levenberg-Marquardt，"
        f"分块对角的 D）：nu_p 相对预设 {_relative(result.nu_p, expected.nu_p):.3e}"
        f"（预设 {expected.nu_p:.9f}），"
        f"nu_v 相对预设 {_relative(result.nu_v, expected.nu_v):.3e}"
        f"（预设 {expected.nu_v:.9f}）",
        f"kappa 对照：研究 ±300 年 {expected.kappa_p300:.7f}，"
        f"全时段 {expected.kappa_full:.7f}，本次 {result.kappa:.7f}"
        f"（lambda0 {result.lambda0:.3f}），kappa 依赖规范与窗口，不能直接比较",
        f"乘积 rms|b1| rms|b2| {product_rms:.2f}"
        f"（研究 ±300 年 {expected.product_p300:g}，全时段 {expected.product_full:g}）",
        "w 与 nu_v 是准则的零空间方向，上面的 nu_p 与 nu_v 只反映起始变换的频率与优化路径，"
        "不能作为与预设一致性的判据",
        f"节点连续性 max {np.max(result.continuity):.2e}，"
        f"median {np.median(result.continuity):.2e}，"
        f"辛缺陷 max {np.max(result.symplectic):.2e}，"
        f"归一化辛缺陷 max {np.max(result.normalized_defect):.2e}",
    ]
    for check in checks:
        lines.append(
            f"{check.description}：{check.value:.6g}（判据 {check.criterion}）"
            f"{'通过' if check.passed else '失败'}"
        )
    lines.append(
        "验收结论：" + ("全部通过" if all(check.passed for check in checks) else "存在失败项")
    )
    return "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> int:
    """命令行入口：读起始变换与参考轨道结果文件，构造长期准 Floquet 变换 B(t) 并写出结果
    文件，全部验收判定通过返回 0。
    """
    parser = argparse.ArgumentParser(
        description="S46m 的长期准 Floquet 变换 B(t) 与常数标准形（#992）。"
    )
    parser.add_argument(
        "--run", action="store_true", help="构造长期准 Floquet 变换 B(t) 并写出结果文件"
    )
    parser.add_argument("--floquet", type=Path, help="#995 起始变换结果文件的 manifest 路径")
    parser.add_argument("--orbit", type=Path, help="参考轨道结果文件的 manifest 路径")
    parser.add_argument(
        "--output",
        type=Path,
        default=_ROOT / "scripts" / "research" / "output" / "long_term_b_s46m",
        help="结果文件目录",
    )
    parser.add_argument("--stride", type=int, default=DEFAULT_STRIDE, help="选取用的节点步长")
    parser.add_argument(
        "--select-window",
        type=float,
        nargs=2,
        metavar=("START_YEARS", "END_YEARS"),
        default=None,
        help="选取窗口的起止年数，缺省取整条节点链的跨度",
    )
    args = parser.parse_args(argv)
    if not args.run:
        parser.error("当前只有 --run 一项功能。")
    if args.floquet is None or args.orbit is None:
        parser.error("--run 需要 --floquet 与 --orbit。")
    if args.stride < 1:
        parser.error("--stride 必须为正整数。")

    try:
        floquet_start = load_floquet_start(args.floquet)
        grid = load_reference_grid(args.orbit)
        window = None if args.select_window is None else tuple(args.select_window)
        result = build_long_term_b(grid, floquet_start, stride=args.stride, select_window=window)
    except ValueError as error:
        print(f"构造失败：{error}")
        return 1
    checks = evaluate_acceptance(result)
    manifest = write_products(
        result,
        args.output,
        checks=checks,
        floquet_manifest=args.floquet,
        orbit_manifest=args.orbit,
    )
    try:
        load_products(manifest)
    except ValueError as error:
        print(f"结果文件校验失败：{error}")
        return 1
    print(format_report(result, checks))
    print(f"结果文件：{manifest}")
    return 0 if all(check.passed for check in checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
