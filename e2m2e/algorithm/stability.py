"""稳定性与分岔的内部谱运算（#846）。

本模块是单值矩阵乘子配对、稳定性指数 nu = lambda + 1/lambda 与临界判据在库内的
唯一实现：平凡对判别、稳定类型、到临界事件的距离，以及沿族临界点的
跟踪、判据与二分精化。它属于算法层内部能力，不进接口面、不进 ``valid_ranges``，
调用方直接 import。

谱摘要按两条路径组织：

- 分块路径。平面 CR3BP 单值矩阵的面内块（x、y、vx、vy）与法向块
  （z、vz）解耦时，nu 由辛块迹的精确等式给出：面外 ``nu_out = M[2,2] +
  M[5,5]``，面内由 ``nu^2 - tr(A_in)·nu + (m_in - 2) = 0`` 求根，其中
  ``m_in = (tr(A_in)^2 - tr(A_in^2)) / 2``。块归属即乘子对的类型，平凡对
  取面内块中 nu equiv 2 的那一对，不按乘子是否最接近 1 判别。
- 通用路径。分块不成立时按特征值倒数配对，平凡性只按特征向量对流动
  方向、族切向的投影判别。两个方向都未给出时退化为“两个成员都贴近 +1”
  的结构判据。分块不成立意味着乘子的面内与面外归属不可分，摘要不贴
  这两类标签。

沿族扫描把成员谱组织成 nu 轨迹（相邻成员按最小位移保身份，不逐成员
重新排序），检出三类穿越：nu 过 +2（+1 合并）、nu 过 -2（-1 合并）、
复对离开单位圆（|Im nu| 由零变正）。跳支区间与成员分析失败单独记录，
不产生穿越点。穿越区间可用调用方给出的采样器二分精化。

复现对照（结果性数值，按 ADR 0055 只作人工对照，不进断言）：2:1 地月 DRO
成员实测面内 -0.708538 ± 0.705673i、面外 0.100680 ± 0.994919i 与单位双根。
沿族定位的复特征值对离圆参数实测 27.114 天，论文给 27.103 天。数值来自
#846 记录的手工复现，未在自动测试中独立复算。
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from enum import Enum
from typing import TYPE_CHECKING

import numpy as np

from ..exceptions import E2M2EError
from ..status import ConvergenceState, FailureCause, ResultStatus

if TYPE_CHECKING:
    import numpy.typing as npt

__all__ = [
    "BranchJump",
    "CriticalEvent",
    "CriticalPoint",
    "FamilyCriticalScan",
    "FamilyMember",
    "MemberFailure",
    "PairKind",
    "SpectrumError",
    "SpectrumPair",
    "SpectrumSummary",
    "StabilityType",
    "locate_family_critical_points",
    "summarize_spectrum",
]

#: 平面 CR3BP 单值矩阵的面内与法向分量下标。
_PLANAR_COMPONENTS = (0, 1, 3, 4)
_NORMAL_COMPONENTS = (2, 5)

#: 平凡对 nu 与 2 的容差。自治 Hamilton 流的平凡对 nu 恒为 2，数值噪声在 1e-11 量级。
_TRIVIAL_NU_TOL = 1e-6

#: 倒数对的乘积容差，超过视为谱未组织成辛乘子对。
_PAIR_PRODUCT_TOL = 1e-2

#: 配对代价里特征向量平凡性不一致的平局惩罚。
_CLASS_MISMATCH_PENALTY = 1e-6

#: 分块路径中块内 nu 与特征对 nu 的一致性容差。
_PAIR_CONSISTENCY_TOL = 1e-6

#: 默认面内与法向块的跨块耦合门限（平面轨道两块精确解耦）。
_BLOCK_COUPLING_TOL = 1e-8

#: 默认平凡对投影门限（特征向量对流动方向或族切向的投影）。
_TRIVIAL_PROJECTION_TOL = 0.5

#: 默认平凡乘子贴近 +1 的门限，供未给投影方向的通用路径退化判据使用。
_TRIVIAL_EIGENVALUE_TOL = 1e-4

#: 默认非平凡对的单位模容差，超过视为双曲形态。
_UNIT_MODULUS_TOL = 1e-3

#: 默认判据的 |Im nu| 容差，区分实对与离圆复对。
_IMAG_TOL = 1e-6

#: 默认合并点容差：非平凡对落在 nu = ±2 的该邻域判为临界。
_MERGE_TOL = 1e-6

#: 精化默认阈值与迭代上限，与 #688 扫描器同口径。
_PARAMETER_TOL = 1e-6
_INDICATOR_TOL = 1e-6
_MAX_REFINE_ITER = 50
_REFINE_FRACTIONS = (0.5, 0.25, 0.75)

#: 跳支默认阈值：|Delta nu| > threshold·max(1, |nu_lo|, |nu_hi|)。
_JUMP_THRESHOLD = 0.3


class SpectrumError(E2M2EError, ValueError):
    """谱组织或输入结构不符合辛乘子对形态的确定性失败。"""


class PairKind(Enum):
    """乘子对的分块归属。"""

    TRIVIAL = "trivial"
    IN_PLANE = "in_plane"
    OUT_OF_PLANE = "out_of_plane"


class StabilityType(Enum):
    """单轨的线性稳定类型。"""

    STABLE = "stable"
    MARGINAL = "marginal"
    UNSTABLE = "unstable"


class CriticalEvent(Enum):
    """沿族扫描与单轨距离共用的临界事件类别。"""

    SADDLE_NODE = "saddle_node"
    PERIOD_DOUBLING = "period_doubling"
    TORUS = "torus"


#: 实轴合并判据的零点偏移：判据 = Re nu + offset，过零即合并。
_CRITERION_OFFSETS: tuple[tuple[CriticalEvent, float], ...] = (
    (CriticalEvent.SADDLE_NODE, -2.0),
    (CriticalEvent.PERIOD_DOUBLING, 2.0),
)


@dataclass(frozen=True)
class SpectrumPair:
    """单值矩阵的一对乘子及其稳定性指数。

    Attributes:
        eigenvalues: 配成一体的两个乘子。
        nu: 稳定性指数 nu = lambda + 1/lambda（两个成员的平均），实对为实数，
            离圆复对为复数。
        modulus: 两个成员中较大的模，辛对数恒不小于 1。
        is_trivial: 是否为自治流的平凡乘子对。
        kind: 分块归属，分块不成立时为 None。
        distance_to_critical: 到最近临界事件的 nu 空间距离，平凡对为 inf。
        critical_event: 最近临界事件的类别，平凡对为 None。
    """

    eigenvalues: tuple[complex, complex]
    nu: complex
    modulus: float
    is_trivial: bool
    kind: PairKind | None
    distance_to_critical: float
    critical_event: CriticalEvent | None


@dataclass(frozen=True)
class SpectrumSummary:
    """单轨谱摘要。

    Attributes:
        pairs: 三对乘子。
        stability: 线性稳定类型，平凡对不参与判定。
        distance_to_critical: 非平凡对到最近临界事件的最小距离。
        critical_event: 该最近事件的类别。
        eigenvalues: 六个特征值（分块路径按块序，通用路径按特征分解序）。
        blocks_decoupled: 面内块与法向块是否解耦。
        block_coupling: 跨块耦合的最大绝对值，供调用方组织报错。
    """

    pairs: tuple[SpectrumPair, ...]
    stability: StabilityType
    distance_to_critical: float
    critical_event: CriticalEvent | None
    eigenvalues: np.ndarray
    blocks_decoupled: bool
    block_coupling: float


def _unit_vector(vector: npt.ArrayLike, label: str) -> np.ndarray:
    array = np.asarray(vector, dtype=float)
    if array.shape != (6,):
        raise SpectrumError(f"{label}必须为 6 维，当前为 {array.shape}")
    norm = float(np.linalg.norm(array))
    if norm < 1e-12:
        raise SpectrumError(f"{label}向量为零，无法判别平凡对")
    return array / norm


def _projection(vector: np.ndarray, unit: np.ndarray) -> float:
    norm = float(np.linalg.norm(vector))
    if norm < 1e-12:
        return 0.0
    return float(abs(np.vdot(vector, unit)) / norm)


def _reciprocal_cost(first: complex, second: complex) -> float:
    if abs(first) < 1e-12 or abs(second) < 1e-12:
        return math.inf
    return abs(first - 1.0 / second) + abs(second - 1.0 / first)


def _matchings(indices: tuple[int, ...]) -> Iterator[tuple[tuple[int, int], ...]]:
    """枚举下标集合的全部完美匹配。"""
    if not indices:
        yield ()
        return
    first = indices[0]
    for position in range(1, len(indices)):
        rest = indices[1:position] + indices[position + 1 :]
        for tail in _matchings(rest):
            yield ((first, indices[position]), *tail)


def _match_eigenvalues(
    eigenvalues: np.ndarray, aligned: Sequence[bool] | None = None
) -> tuple[tuple[int, int], ...]:
    """把特征值配成倒数对，同时最小化平凡性不一致的配对。

    代价以倒数接近度 ``|lambda_1 - 1/lambda_2| + |lambda_2 - 1/lambda_1|`` 为主，特征向量平凡性
    不一致只作平局惩罚。乘子点数固定为 6 或 4，穷举完美匹配。
    """
    count = len(eigenvalues)
    if count % 2 != 0:
        raise SpectrumError(f"特征值个数须为偶数，当前为 {count}")
    flags = [False] * count if aligned is None else list(aligned)
    if len(flags) != count:
        raise SpectrumError("平凡性标记个数与特征值个数不一致")
    best: tuple[tuple[int, int], ...] | None = None
    best_cost = math.inf
    for matching in _matchings(tuple(range(count))):
        cost = 0.0
        for first, second in matching:
            cost += _reciprocal_cost(complex(eigenvalues[first]), complex(eigenvalues[second]))
            if flags[first] != flags[second]:
                cost += _CLASS_MISMATCH_PENALTY
        if cost < best_cost:
            best_cost = cost
            best = matching
    assert best is not None
    return best


def _stability_index(first: complex, second: complex) -> complex:
    """一对乘子的稳定性指数 nu = lambda + 1/lambda（两成员平均）。"""
    if abs(first) < 1e-12 or abs(second) < 1e-12:
        raise SpectrumError("乘子对包含零特征值，稳定性指数无定义")
    return complex(0.5 * ((first + 1.0 / first) + (second + 1.0 / second)))


def _pair_distance(nu: complex, *, imag_tol: float) -> tuple[float, CriticalEvent]:
    """一对非平凡乘子到最近临界事件的 nu 空间距离与类别。"""
    if abs(nu.imag) > imag_tol:
        return abs(nu.imag), CriticalEvent.TORUS
    plus = abs(nu - 2.0)
    minus = abs(nu + 2.0)
    if plus <= minus:
        return plus, CriticalEvent.SADDLE_NODE
    return minus, CriticalEvent.PERIOD_DOUBLING


def _make_pair(
    first: complex,
    second: complex,
    *,
    nu: complex,
    kind: PairKind | None,
    is_trivial: bool,
    imag_tol: float,
) -> SpectrumPair:
    if abs(first * second - 1.0) > _PAIR_PRODUCT_TOL:
        raise SpectrumError(
            f"特征值 {first:.6f} 与 {second:.6f} 未组成倒数对，单值矩阵不呈现辛乘子对形态"
        )
    modulus = max(abs(first), abs(second))
    if is_trivial:
        distance, event = math.inf, None
    else:
        distance, event = _pair_distance(nu, imag_tol=imag_tol)
    return SpectrumPair(
        eigenvalues=(first, second),
        nu=nu,
        modulus=modulus,
        is_trivial=is_trivial,
        kind=kind,
        distance_to_critical=distance,
        critical_event=event,
    )


def _classify_summary(
    pairs: Sequence[SpectrumPair],
    *,
    merge_tol: float,
    imag_tol: float,
    unit_modulus_tol: float,
) -> tuple[StabilityType, float, CriticalEvent | None]:
    """由非平凡对给出稳定类型与最近临界距离。"""
    nontrivial = [pair for pair in pairs if not pair.is_trivial]
    if not nontrivial:
        raise SpectrumError("谱摘要缺少非平凡乘子对")
    if any(abs(pair.modulus - 1.0) > unit_modulus_tol for pair in nontrivial):
        stability = StabilityType.UNSTABLE
    elif any(
        abs(pair.nu.imag) <= imag_tol and min(abs(pair.nu - 2.0), abs(pair.nu + 2.0)) <= merge_tol
        for pair in nontrivial
    ):
        stability = StabilityType.MARGINAL
    else:
        stability = StabilityType.STABLE
    nearest = min(nontrivial, key=lambda pair: pair.distance_to_critical)
    return stability, nearest.distance_to_critical, nearest.critical_event


def _block_coupling(monodromy: np.ndarray) -> float:
    """面内块与法向块跨块元素的最大绝对值。"""
    cross = monodromy[np.ix_(_NORMAL_COMPONENTS, _PLANAR_COMPONENTS)]
    transpose = monodromy[np.ix_(_PLANAR_COMPONENTS, _NORMAL_COMPONENTS)]
    return max(
        float(np.max(np.abs(cross))) if cross.size else 0.0,
        float(np.max(np.abs(transpose))) if transpose.size else 0.0,
    )


def _block_spectrum(
    monodromy: np.ndarray,
    *,
    coupling: float,
    trivial_nu_tol: float,
    imag_tol: float,
    unit_modulus_tol: float,
    merge_tol: float,
) -> SpectrumSummary:
    """分块路径：nu 由辛块迹的精确等式给出。"""
    planar_block = monodromy[np.ix_(_PLANAR_COMPONENTS, _PLANAR_COMPONENTS)]
    normal_block = monodromy[np.ix_(_NORMAL_COMPONENTS, _NORMAL_COMPONENTS)]
    planar_values = np.asarray(np.linalg.eigvals(planar_block), dtype=complex)
    normal_values = np.asarray(np.linalg.eigvals(normal_block), dtype=complex)

    trace = float(np.trace(planar_block))
    middle = 0.5 * (trace * trace - float(np.trace(planar_block @ planar_block)))
    discriminant = trace * trace - 4.0 * (middle - 2.0)
    if discriminant >= 0.0:
        root = math.sqrt(discriminant)
        roots = [complex(0.5 * (trace + root), 0.0), complex(0.5 * (trace - root), 0.0)]
    else:
        root = math.sqrt(-discriminant)
        roots = [complex(0.5 * trace, 0.5 * root), complex(0.5 * trace, -0.5 * root)]
    if min(abs(value - 2.0) for value in roots) > trivial_nu_tol:
        raise SpectrumError(
            f"面内块没有 nu equiv 2 的平凡根（根为 {roots[0]:.6f} 与 {roots[1]:.6f}），"
            "单值矩阵面内块不是标准辛块"
        )
    trivial_root = min(roots, key=lambda value: abs(value - 2.0))
    in_plane_root = roots[1] if roots[0] is trivial_root else roots[0]

    planar_groups = _match_eigenvalues(planar_values)
    planar_nus = [
        _stability_index(complex(planar_values[first]), complex(planar_values[second]))
        for first, second in planar_groups
    ]
    distances = [abs(value - trivial_root) for value in planar_nus]
    trivial_index = 0 if distances[0] <= distances[1] else 1
    in_plane_index = 1 - trivial_index
    for value in planar_nus:
        if min(abs(value - trivial_root), abs(value - in_plane_root)) > _PAIR_CONSISTENCY_TOL:
            raise SpectrumError(
                f"面内块的乘子对 nu={value:.6f} 与辛块迹等式不符，单值矩阵面内块不是标准辛块"
            )

    normal_group = _match_eigenvalues(normal_values)
    normal_nu = _stability_index(
        complex(normal_values[normal_group[0][0]]),
        complex(normal_values[normal_group[0][1]]),
    )
    normal_trace = complex(float(np.trace(normal_block)), 0.0)
    if abs(normal_nu - normal_trace) > _PAIR_CONSISTENCY_TOL:
        raise SpectrumError(
            f"法向块的乘子对 nu={normal_nu:.6f} 与块迹 {normal_trace:.6f} 不符，"
            "单值矩阵法向块不是标准辛块"
        )

    pairs: list[SpectrumPair] = []
    for group, kind, is_trivial, nu in (
        (planar_groups[trivial_index], PairKind.TRIVIAL, True, trivial_root),
        (planar_groups[in_plane_index], PairKind.IN_PLANE, False, in_plane_root),
        (normal_group[0], PairKind.OUT_OF_PLANE, False, normal_trace),
    ):
        values = planar_values if kind is not PairKind.OUT_OF_PLANE else normal_values
        first = complex(values[group[0]])
        second = complex(values[group[1]])
        pairs.append(
            _make_pair(
                first,
                second,
                nu=nu,
                kind=kind,
                is_trivial=is_trivial,
                imag_tol=imag_tol,
            )
        )

    eigenvalues = np.concatenate([planar_values, normal_values])
    stability, distance, event = _classify_summary(
        pairs, merge_tol=merge_tol, imag_tol=imag_tol, unit_modulus_tol=unit_modulus_tol
    )
    return SpectrumSummary(
        pairs=tuple(pairs),
        stability=stability,
        distance_to_critical=distance,
        critical_event=event,
        eigenvalues=eigenvalues,
        blocks_decoupled=True,
        block_coupling=coupling,
    )


def _pair_nu(values: np.ndarray, group: tuple[int, int]) -> complex:
    return _stability_index(complex(values[group[0]]), complex(values[group[1]]))


def _generic_spectrum(
    monodromy: np.ndarray,
    *,
    coupling: float,
    flow_direction: npt.ArrayLike | None,
    family_tangent: npt.ArrayLike | None,
    trivial_projection: float,
    trivial_eigenvalue_tol: float,
    imag_tol: float,
    unit_modulus_tol: float,
    merge_tol: float,
) -> SpectrumSummary:
    """通用路径：特征分解、倒数配对与投影平凡对判别。"""
    values, vectors = np.linalg.eig(monodromy)
    values = np.asarray(values, dtype=complex)
    directions = [
        _unit_vector(direction, label)
        for direction, label in (
            (flow_direction, "流动方向"),
            (family_tangent, "族切向"),
        )
        if direction is not None
    ]
    projections: list[float] | None = None
    if directions:
        projections = [
            max(_projection(vectors[:, index], unit) for unit in directions)
            for index in range(len(values))
        ]
    aligned = None if projections is None else [value > trivial_projection for value in projections]
    groups = _match_eigenvalues(values, aligned)

    if projections is not None:
        candidates = [
            index
            for index, (first, second) in enumerate(groups)
            if max(projections[first], projections[second]) > trivial_projection
        ]
        trivial_index = (
            min(candidates, key=lambda index: abs(_pair_nu(values, groups[index]) - 2.0))
            if candidates
            else None
        )
    else:
        candidates = [
            index
            for index, (first, second) in enumerate(groups)
            if abs(values[first] - 1.0) <= trivial_eigenvalue_tol
            and abs(values[second] - 1.0) <= trivial_eigenvalue_tol
        ]
        trivial_index = candidates[0] if len(candidates) == 1 else None

    pairs = tuple(
        _make_pair(
            complex(values[group[0]]),
            complex(values[group[1]]),
            nu=_pair_nu(values, group),
            kind=None,
            is_trivial=index == trivial_index,
            imag_tol=imag_tol,
        )
        for index, group in enumerate(groups)
    )
    stability, distance, event = _classify_summary(
        pairs, merge_tol=merge_tol, imag_tol=imag_tol, unit_modulus_tol=unit_modulus_tol
    )
    return SpectrumSummary(
        pairs=pairs,
        stability=stability,
        distance_to_critical=distance,
        critical_event=event,
        eigenvalues=values,
        blocks_decoupled=False,
        block_coupling=coupling,
    )


def summarize_spectrum(
    monodromy: npt.ArrayLike,
    *,
    flow_direction: npt.ArrayLike | None = None,
    family_tangent: npt.ArrayLike | None = None,
    block_coupling_tol: float = _BLOCK_COUPLING_TOL,
    trivial_projection: float = _TRIVIAL_PROJECTION_TOL,
    trivial_eigenvalue_tol: float = _TRIVIAL_EIGENVALUE_TOL,
    trivial_nu_tol: float = _TRIVIAL_NU_TOL,
    imag_tol: float = _IMAG_TOL,
    merge_tol: float = _MERGE_TOL,
    unit_modulus_tol: float = _UNIT_MODULUS_TOL,
    force_generic: bool = False,
) -> SpectrumSummary:
    """把 6×6 单值矩阵组织成三对乘子并给出稳定类型与到临界距离。

    Args:
        monodromy: 6×6 单值矩阵。
        flow_direction: 参考状态处的流动方向，通用路径据此判别平凡对。
        family_tangent: 族切向，通用路径据此判别平凡对。
        block_coupling_tol: 面内块与法向块的跨块耦合门限。
        trivial_projection: 特征向量对流动方向或族切向的投影门限。
        trivial_eigenvalue_tol: 两个成员都贴近 +1 时的平凡对结构判据门限。
        trivial_nu_tol: 分块路径中平凡根与 2 的容差。
        imag_tol: 判据的 |Im nu| 容差。
        merge_tol: 非平凡对判为临界合并的 nu 距离容差。
        unit_modulus_tol: 非平凡对偏离单位模的不稳定门限。
        force_generic: 分块成立时仍走通用路径，供要求按特征向量投影判别
            平凡对的调用方使用。

    Returns:
        :class:`SpectrumSummary`。

    Raises:
        SpectrumError: 矩阵不是 6×6、含非有限值、特征值未组成三对倒数对、
            或分块路径的乘子对 nu 与辛块迹等式不符。
    """
    matrix = np.asarray(monodromy, dtype=float)
    if matrix.shape != (6, 6):
        raise SpectrumError(f"monodromy 必须为 6×6，当前为 {matrix.shape}")
    if not np.all(np.isfinite(matrix)):
        raise SpectrumError("monodromy 含非有限值，无法组织谱")

    coupling = _block_coupling(matrix)
    if not force_generic and coupling <= block_coupling_tol:
        return _block_spectrum(
            matrix,
            coupling=coupling,
            trivial_nu_tol=trivial_nu_tol,
            imag_tol=imag_tol,
            unit_modulus_tol=unit_modulus_tol,
            merge_tol=merge_tol,
        )
    return _generic_spectrum(
        matrix,
        coupling=coupling,
        flow_direction=flow_direction,
        family_tangent=family_tangent,
        trivial_projection=trivial_projection,
        trivial_eigenvalue_tol=trivial_eigenvalue_tol,
        imag_tol=imag_tol,
        unit_modulus_tol=unit_modulus_tol,
        merge_tol=merge_tol,
    )


@dataclass(frozen=True)
class FamilyMember:
    """沿族扫描的一个成员。

    Attributes:
        parameter: 族参数，成员序列须严格递增。
        monodromy: 该成员的 6×6 单值矩阵。
        flow_direction: 参考状态处的流动方向，通用路径判别平凡对用。
        family_tangent: 族切向，通用路径判别平凡对用。
        payload: 调用方要随事件拿回的成员对象（如轨道）。
        error: 单值矩阵无法求值时的错误描述，扫描记为失败成员。
    """

    parameter: float
    monodromy: npt.ArrayLike | None
    flow_direction: npt.ArrayLike | None = None
    family_tangent: npt.ArrayLike | None = None
    payload: object | None = None
    error: str | None = None


@dataclass(frozen=True)
class CriticalPoint:
    """沿族定位到的一次临界穿越。

    Attributes:
        kind: 穿越类别。
        low_index: 检出区间低端成员下标。
        high_index: 检出区间高端成员下标。
        parameter: 穿越处的族参数（精化后或线性插值）。
        residual: 判据绝对值，精化后不超过 indicator_tol。
        refined: 是否达到精化容差（经采样器二分或端点精确命中）。
        member: 穿越处的成员（精化后的采样成员或区间端点成员）。
    """

    kind: CriticalEvent
    low_index: int
    high_index: int
    parameter: float
    residual: float
    refined: bool
    member: FamilyMember


@dataclass(frozen=True)
class BranchJump:
    """相邻成员间的跳支区间：乘子位移超阈，不产生穿越点。"""

    parameter_lo: float
    parameter_hi: float
    max_displacement: float


@dataclass(frozen=True)
class MemberFailure:
    """成员谱分析失败的记录，相邻区间不参与跟踪与判据。"""

    parameter: float
    message: str


@dataclass(frozen=True)
class FamilyCriticalScan:
    """沿族临界点扫描结果。

    Attributes:
        status: 最终状态，定位到穿越为 CONVERGED，否则 INFEASIBLE。
        cause: 失败原因码。
        message: 扫描区间、事件数、跳支与失败的摘要。
        points: 按族参数升序的穿越点。
        branch_jumps: 跳支区间。
        failures: 成员分析失败记录。
        parameters: 扫描覆盖的族参数区间。
    """

    status: ConvergenceState
    cause: FailureCause
    message: str
    points: tuple[CriticalPoint, ...]
    branch_jumps: tuple[BranchJump, ...]
    failures: tuple[MemberFailure, ...]
    parameters: tuple[float, float]

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)


def _indicator(kind: CriticalEvent, nu: complex, imag_tol: float) -> float:
    """穿越判据的标量形式，过零即穿越。

    环面判据取 |Im nu| 减去容差：单位圆上为负，离圆超过容差后为正。
    实轴判据按 Re nu 加零点偏移。
    """
    if kind is CriticalEvent.TORUS:
        return abs(nu.imag) - imag_tol
    offset = -2.0 if kind is CriticalEvent.SADDLE_NODE else 2.0
    return nu.real + offset


def _crossing_kind(
    nu_lo: complex,
    nu_hi: complex,
    imag_tol: float,
    *,
    nu_before: complex | None = None,
) -> CriticalEvent | None:
    """单区间、单条 nu 轨迹上的穿越判据。

    实轴穿越要求判据在两端严格异号，或判据恰为零的左端点成员确为符号
    变化点（``nu_before`` 与右端点异号）。复对离圆的判据是 |Im nu| 由
    容差内升到容差外。
    """
    if abs(nu_lo.imag) <= imag_tol and abs(nu_hi.imag) <= imag_tol:
        for kind, offset in _CRITERION_OFFSETS:
            lower = nu_lo.real + offset
            upper = nu_hi.real + offset
            if (lower < 0.0 < upper) or (upper < 0.0 < lower):
                return kind
            if lower == 0.0 and upper != 0.0 and nu_before is not None:
                before = nu_before.real + offset
                if before != 0.0 and (before < 0.0) != (upper < 0.0):
                    return kind
    if abs(nu_lo.imag) <= imag_tol < abs(nu_hi.imag):
        return CriticalEvent.TORUS
    return None


def _nontrivial(summary: SpectrumSummary) -> list[SpectrumPair]:
    return [pair for pair in summary.pairs if not pair.is_trivial]


def _select_pair(
    pairs: Sequence[SpectrumPair], pair_kind: PairKind | None, reference: complex
) -> SpectrumPair:
    """在成员的非平凡对中认领被跟踪的那一对：优先同类，其后按 nu 最近。"""
    if pair_kind is not None and pair_kind is not PairKind.TRIVIAL:
        matching = [pair for pair in pairs if pair.kind is pair_kind]
        if matching:
            return min(matching, key=lambda pair: abs(pair.nu - reference))
    return min(pairs, key=lambda pair: abs(pair.nu - reference))


def _assign_tracks(
    tracks: list[dict[int, complex]],
    track_kinds: list[PairKind | None],
    previous: Sequence[int],
    index: int,
    pairs: Sequence[SpectrumPair],
) -> list[int | None]:
    """把当前成员的非平凡对分配到上一成员的轨迹，未分配者另起新轨迹。"""
    count = min(len(previous), len(pairs))
    best: tuple[int, ...] | None = None
    best_cost = math.inf
    for chosen in itertools.permutations(range(len(pairs)), count):
        cost = 0.0
        for position, pair_index in enumerate(chosen):
            slot = previous[position]
            pair = pairs[pair_index]
            kind = track_kinds[slot]
            if kind is not None and pair.kind is not None and kind is not pair.kind:
                cost = math.inf
                break
            cost += abs(pair.nu - tracks[slot][index - 1])
        if cost < best_cost:
            best_cost = cost
            best = chosen
    slots: list[int | None] = [None] * len(pairs)
    if best is not None and math.isfinite(best_cost):
        for position, pair_index in enumerate(best):
            slots[pair_index] = previous[position]
    return slots


def _refine(
    *,
    kind: CriticalEvent,
    pair_kind: PairKind | None,
    low_parameter: float,
    high_parameter: float,
    nu_lo: complex,
    nu_hi: complex,
    sample_at: Callable[[float], FamilyMember],
    summarize: Callable[[FamilyMember], SpectrumSummary],
    parameter_tol: float,
    indicator_tol: float,
    imag_tol: float,
    max_refine_iter: int,
) -> tuple[FamilyMember, SpectrumPair, float, bool] | None:
    """在区间内二分精化穿越，返回 (成员, 跟踪对, 残余, 是否达标)。

    实轴穿越保留判据变号子区间。环面穿越是单侧的：单位圆一侧判据恒为
    零，只保留离圆一侧的样本，区间宽收敛即达标。区间宽已不大于
    ``parameter_tol`` 或迭代预算为零时仍尝试一次中点采样，避免把已检出
    的穿越误记为精化失败。环面判据只接受离圆样本，``best`` 为空时即使
    区间宽已收敛也继续采样，直到找到离圆一侧或迭代预算耗尽。
    """
    torus = kind is CriticalEvent.TORUS
    indicator_lo = _indicator(kind, nu_lo, imag_tol)
    reference = 0.5 * (nu_lo + nu_hi)
    low, high = low_parameter, high_parameter
    best: tuple[FamilyMember, SpectrumPair, float] | None = None
    for _ in range(max(1, max_refine_iter)):
        sampled = False
        for fraction in _REFINE_FRACTIONS:
            parameter = low + fraction * (high - low)
            try:
                member = sample_at(parameter)
                pair = _select_pair(_nontrivial(summarize(member)), pair_kind, reference)
            except Exception:  # noqa: BLE001 - 分点修正失败即换分点，全部失败由调用方记录
                continue
            sampled = True
            indicator = _indicator(kind, pair.nu, imag_tol)
            residual = indicator if torus else abs(indicator)
            candidate = (not torus) or indicator > 0.0
            if candidate and (best is None or residual < best[2]):
                best = (member, pair, residual)
                if residual <= indicator_tol:
                    return (*best, True)
            if torus:
                if indicator <= 0.0:
                    low = parameter
                else:
                    high = parameter
            elif (indicator > 0.0) == (indicator_lo > 0.0):
                low, indicator_lo = parameter, indicator
            else:
                high = parameter
            break
        if not sampled:
            return None
        if best is not None and high - low <= parameter_tol:
            break
    if best is None:
        return None
    converged = (high - low) <= parameter_tol or best[2] <= indicator_tol
    return (*best, converged)


def _claim_endpoints(
    members: Sequence[FamilyMember],
    summaries: Sequence[SpectrumSummary | None],
    imag_tol: float,
) -> list[CriticalPoint]:
    """认领族参数域端点上的零判据成员。

    域首端没有前一个成员可比，域末端只有左邻，区间判据都不认领它们。
    这里按判据恰为零的精确等式认领，不用容差，避免把只是接近临界的
    端点成员误报为穿越。平凡对不参与，块结构已把物理对与平凡对分开。
    """
    claimed: list[CriticalPoint] = []
    for index in (0, len(members) - 1):
        summary = summaries[index]
        if summary is None:
            continue
        for pair in summary.pairs:
            if pair.is_trivial or abs(pair.nu.imag) > imag_tol:
                continue
            for kind, _ in _CRITERION_OFFSETS:
                if _indicator(kind, pair.nu, imag_tol) == 0.0:
                    claimed.append(
                        CriticalPoint(
                            kind=kind,
                            low_index=index,
                            high_index=index,
                            parameter=members[index].parameter,
                            residual=0.0,
                            refined=True,
                            member=members[index],
                        )
                    )
    return claimed


def locate_family_critical_points(
    members: Sequence[FamilyMember],
    *,
    sample_at: Callable[[float], FamilyMember] | None = None,
    parameter_tol: float = _PARAMETER_TOL,
    indicator_tol: float = _INDICATOR_TOL,
    imag_tol: float = _IMAG_TOL,
    jump_threshold: float = _JUMP_THRESHOLD,
    max_refine_iter: int = _MAX_REFINE_ITER,
    block_coupling_tol: float = _BLOCK_COUPLING_TOL,
    trivial_projection: float = _TRIVIAL_PROJECTION_TOL,
) -> FamilyCriticalScan:
    """沿有序族成员定位三类临界穿越并精化族参数。

    Args:
        members: 族成员序列，``parameter`` 须严格递增。
        sample_at: 给定族参数返回已修正成员，用于二分精化。缺省时按区间
            两端判据线性插值给出参数，不做精化。
        parameter_tol: 精化结束的族参数区间宽阈值。
        indicator_tol: 精化结束的判据绝对值阈值。
        imag_tol: 判据的 |Im nu| 容差。
        jump_threshold: 跳支判据的 |Delta nu| 阈值，按 nu 量级缩放。
        max_refine_iter: 二分精化迭代上限。
        block_coupling_tol: 面内块与法向块的跨块耦合门限。
        trivial_projection: 通用路径的平凡对投影门限。

    Returns:
        :class:`FamilyCriticalScan`，``points`` 按族参数升序。

    Raises:
        ValueError: 成员少于 2 或族参数非严格递增。
    """
    if len(members) < 2:
        raise ValueError("族临界点扫描至少需要 2 个族成员")
    parameters = [float(member.parameter) for member in members]
    for lower, upper in zip(parameters[:-1], parameters[1:], strict=True):
        if not upper > lower:
            raise ValueError(f"族参数必须严格递增，实际出现 {lower} -> {upper}")

    def summarize(member: FamilyMember) -> SpectrumSummary:
        if member.monodromy is None:
            raise SpectrumError(member.error or "缺少单值矩阵")
        return summarize_spectrum(
            member.monodromy,
            flow_direction=member.flow_direction,
            family_tangent=member.family_tangent,
            block_coupling_tol=block_coupling_tol,
            trivial_projection=trivial_projection,
            imag_tol=imag_tol,
        )

    failures: list[MemberFailure] = []
    summaries: list[SpectrumSummary | None] = []
    for member in members:
        if member.monodromy is None:
            summaries.append(None)
            failures.append(
                MemberFailure(
                    parameter=member.parameter,
                    message=member.error or "缺少单值矩阵",
                )
            )
            continue
        try:
            summaries.append(summarize(member))
        except Exception as exc:  # noqa: BLE001 - 单成员失败记入 failures，不中断扫描
            summaries.append(None)
            failures.append(
                MemberFailure(
                    parameter=member.parameter,
                    message=f"{type(exc).__name__}: {exc}",
                )
            )

    tracks: list[dict[int, complex]] = []
    track_kinds: list[PairKind | None] = []
    track_of: list[list[int] | None] = []
    previous: list[int] | None = None
    for index, summary in enumerate(summaries):
        if summary is None:
            track_of.append(None)
            previous = None
            continue
        pairs = _nontrivial(summary)
        if previous is None:
            slots: list[int | None] = []
            for pair in pairs:
                tracks.append({index: pair.nu})
                track_kinds.append(pair.kind)
                slots.append(len(tracks) - 1)
        else:
            assigned = _assign_tracks(tracks, track_kinds, previous, index, pairs)
            slots = []
            for pair, slot in zip(pairs, assigned, strict=True):
                if slot is None:
                    tracks.append({index: pair.nu})
                    track_kinds.append(pair.kind)
                    slots.append(len(tracks) - 1)
                else:
                    tracks[slot][index] = pair.nu
                    if pair.kind is not None:
                        track_kinds[slot] = pair.kind
                    slots.append(slot)
        track_of.append([slot for slot in slots if slot is not None])
        previous = track_of[-1]

    detections: list[tuple[int, int, CriticalEvent, complex, complex]] = []
    branch_jumps: list[BranchJump] = []
    for index in range(len(parameters) - 1):
        slots_lo = track_of[index]
        slots_hi = track_of[index + 1]
        if slots_lo is None or slots_hi is None:
            continue
        shared = [slot for slot in dict.fromkeys(slots_lo) if slot in set(slots_hi)]
        displacements = [
            (slot, abs(tracks[slot][index + 1] - tracks[slot][index])) for slot in shared
        ]
        jumps = [
            (slot, displacement)
            for slot, displacement in displacements
            if displacement
            > jump_threshold * max(1.0, abs(tracks[slot][index]), abs(tracks[slot][index + 1]))
        ]
        if jumps:
            branch_jumps.append(
                BranchJump(
                    parameter_lo=parameters[index],
                    parameter_hi=parameters[index + 1],
                    max_displacement=float(max(displacement for _, displacement in jumps)),
                )
            )
            continue
        for slot in shared:
            kind = _crossing_kind(
                tracks[slot][index],
                tracks[slot][index + 1],
                imag_tol,
                nu_before=tracks[slot].get(index - 1),
            )
            if kind is not None:
                detections.append((index, slot, kind, tracks[slot][index], tracks[slot][index + 1]))

    points: list[CriticalPoint] = []
    for index, slot, kind, nu_lo, nu_hi in detections:
        if sample_at is None:
            indicator_lo = _indicator(kind, nu_lo, imag_tol)
            indicator_hi = _indicator(kind, nu_hi, imag_tol)
            span = indicator_lo - indicator_hi
            weight = 0.5 if span == 0.0 else indicator_lo / span
            near = index if abs(indicator_lo) <= abs(indicator_hi) else index + 1
            points.append(
                CriticalPoint(
                    kind=kind,
                    low_index=index,
                    high_index=index + 1,
                    parameter=parameters[index]
                    + weight * (parameters[index + 1] - parameters[index]),
                    residual=min(abs(indicator_lo), abs(indicator_hi)),
                    refined=False,
                    member=members[near],
                )
            )
            continue
        refined = _refine(
            kind=kind,
            pair_kind=track_kinds[slot],
            low_parameter=parameters[index],
            high_parameter=parameters[index + 1],
            nu_lo=nu_lo,
            nu_hi=nu_hi,
            sample_at=sample_at,
            summarize=summarize,
            parameter_tol=parameter_tol,
            indicator_tol=indicator_tol,
            imag_tol=imag_tol,
            max_refine_iter=max_refine_iter,
        )
        if refined is None:
            failures.append(
                MemberFailure(
                    parameter=0.5 * (parameters[index] + parameters[index + 1]),
                    message=(
                        f"分岔精化区间 [{parameters[index]}, {parameters[index + 1]}] "
                        "内成员修正均失败"
                    ),
                )
            )
            continue
        member, _, residual, converged = refined
        points.append(
            CriticalPoint(
                kind=kind,
                low_index=index,
                high_index=index + 1,
                parameter=member.parameter,
                residual=residual,
                refined=converged,
                member=member,
            )
        )

    points.extend(_claim_endpoints(members, summaries, imag_tol))
    points.sort(key=lambda point: (point.parameter, point.kind.value))
    deduped: list[CriticalPoint] = []
    for point in points:
        if deduped and deduped[-1].parameter == point.parameter and deduped[-1].kind is point.kind:
            if point.residual < deduped[-1].residual:
                deduped[-1] = point
            continue
        deduped.append(point)

    message = (
        f"沿族扫描 {len(parameters)} 个成员（参数区间 "
        f"[{parameters[0]:.6f}, {parameters[-1]:.6f}]），{len(deduped)} 个候选穿越、"
        f"{len(branch_jumps)} 个跳支区间、{len(failures)} 个失败点"
    )
    return FamilyCriticalScan(
        status=ConvergenceState.CONVERGED if deduped else ConvergenceState.INFEASIBLE,
        cause=FailureCause.NONE if deduped else FailureCause.NO_INTERSECTION,
        message=message,
        points=tuple(deduped),
        branch_jumps=tuple(branch_jumps),
        failures=tuple(failures),
        parameters=(parameters[0], parameters[-1]),
    )
