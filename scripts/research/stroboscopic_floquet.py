#!/usr/bin/env python
"""频闪单值矩阵与 Floquet 模态漂移研究（#955）。

高保真参考取 #954 的决定 A：把 #948 的拟 DRO 种子状态在历元 et0 映射到
地心 J2000，用全模型开环传播十个频闪周期，不要求一周期闭合。沿这条
轨迹逐周期取会合系相对 STM，组成频闪单值矩阵

    M_k = Phi_syn(t_{k+1}, t_0) @ inv(Phi_syn(t_k, t_0))

其中 ``t_k = et0 + k T``，``T`` 取种子频闪周期按当拍地月距缩放的倍率。
CR3BP 对照取种子状态在 CR3BP 下传播一个频闪周期的末端 STM。脚本输出
``M_k`` 的特征值模与幅角、与 CR3BP 乘子的匹配与模相对误差、特征子空间的
principal angle、选定初始相对状态的模态系数，以及参考轨迹在周期边界的
相空间漂移。

口径
----

参考轨迹是开环传播，不是严格周期解。``M_k`` 是沿开环轨迹从 ``t_k`` 到
``t_{k+1}`` 的线性化映射，特征分解只是局部 Floquet 近似，不能当作全局
周期轨道的 Floquet 定理。CR3BP 对照同样沿拟 DRO 环面的频闪截面取单值
矩阵，不是周期轨道的单值矩阵，六个乘子都在单位圆上。

会合系相对 STM 由 #953 的 ``SynodicFrame`` 共轭得到。会合系长度尺度随
瞬时地月距脉动，共轭不是辛变换，因此高保真频闪矩阵的特征值不必成
倒数对出现，也不保证模乘积为一。

模态系数在单位化、相位对齐后的特征基上计算。高保真状态按当拍
``l_c(t_k) / l_ref`` 换算到 CR3BP 特征长度单位后再分解，消除瞬时地月距
尺度差。相位对齐以 CR3BP 特征向量为基准，特征向量的整体相位不影响
子空间。

用法
----

    .venv/bin/python scripts/research/stroboscopic_floquet.py \\
        --output /tmp/stroboscopic_floquet.md

默认一个历元与十个频闪周期。``--quick`` 把网格降到 9 点、振幅降到 0.001、
周期数降到 2，用于分钟级冒烟。``--json`` 把结果 JSON 打到标准输出。
两个历元可加 ``--epochs 2026-01-01T00:00:00,2026-04-01T00:00:00``，
脚本串行执行，每个历元独立传播。
"""

from __future__ import annotations

import argparse
import importlib
import itertools
import json
import math
import sys
import time
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.optimize import linear_sum_assignment

__all__ = [
    "DEFAULT_EPOCHS",
    "EIGENVALUE_PAIR_TOL",
    "align_eigenvectors",
    "canonicalize_eigenvectors",
    "candidate_group_positions",
    "conjugate_groups",
    "eigen_order",
    "group_subspace",
    "match_eigenvalue_groups",
    "modal_coefficients",
    "principal_angles",
    "radial_probe_synodic",
    "stroboscopic_matrices",
    "synodic_drift",
]

FloatArray = npt.NDArray[np.floating]
ComplexArray = npt.NDArray[np.complexfloating]

#: 默认历元，单位 UTC。
DEFAULT_EPOCHS = ("2026-01-01T00:00:00",)

#: 默认频闪周期数与拟 DRO 代表成员。
DEFAULT_PERIODS = 10
DEFAULT_GRID = 33
DEFAULT_AMPLITUDE = 0.0255
DEFAULT_SECTION_PHASE_Z = 1.5 * math.pi

#: 默认力模型。#948 实测 DRO 距离上月球 10 阶与 60 阶的差低于双精度分辨，
#: 这里取 10 阶把十周期运行压到分钟级。``--moon-degree 360`` 复刻 #954 口径。
DEFAULT_EARTH_DEGREE = 10
DEFAULT_MOON_DEGREE = 10
DEFAULT_SRP_AREA = 5.0
DEFAULT_SRP_MASS = 500.0
DEFAULT_SRP_CR = 1.5

#: 传播参数。
DEFAULT_RTOL = 1e-12
DEFAULT_ATOL = 1e-12
DEFAULT_MAX_STEP = 1800.0
DEFAULT_MAX_STEPS = 400_000

#: 探针相对目标的径向偏移，单位 km。
DEFAULT_PROBE_KM = 1.0

#: ``--quick`` 的替代参数。
QUICK_GRID = 9
QUICK_AMPLITUDE = 0.001
QUICK_MOON_DEGREE = 10
QUICK_PERIODS = 2
QUICK_MAX_STEP = 3600.0

#: 判定一对共轭乘子的相对容差。
EIGENVALUE_PAIR_TOL = 1e-6

#: 判定特征向量实部与虚部的相对容差。
_EIGENVECTOR_REAL_TOL = 1e-8

#: 子空间秩判定的相对容差。
_SUBSPACE_RANK_TOL = 1e-10


def stroboscopic_matrices(boundary_stms: npt.ArrayLike) -> FloatArray:
    """由同一批边界上的 STM 组合逐周期频闪单值矩阵。

    ``boundary_stms[k] = Phi(t_k, t_0)``，返回
    ``M_k = Phi(t_{k+1}, t_0) @ inv(Phi(t_k, t_0))``。用转置后的线性方程
    求解，不显式求逆。

    Args:
        boundary_stms: 边界 STM，形状 ``(n, 6, 6)``，``n`` 至少为 2。

    Returns:
        频闪单值矩阵，形状 ``(n - 1, 6, 6)``。

    Raises:
        ValueError: 形状不是 ``(n, 6, 6)`` 或边界点少于 2 个。
    """
    phi = np.asarray(boundary_stms, dtype=float)
    if phi.ndim != 3 or phi.shape[1:] != (6, 6):
        raise ValueError(f"boundary_stms 形状须为 (n, 6, 6)，当前 {phi.shape}")
    if phi.shape[0] < 2:
        raise ValueError("boundary_stms 至少需要 2 个边界点")
    matrices = np.empty((phi.shape[0] - 1, 6, 6))
    for index in range(phi.shape[0] - 1):
        matrices[index] = np.linalg.solve(phi[index].T, phi[index + 1].T).T
    return matrices


def eigen_order(eigenvalues: npt.ArrayLike) -> FloatArray:
    """按幅角从大到小排序，共轭对相邻，便于固定模式编号。

    Args:
        eigenvalues: 单值矩阵特征值，形状 ``(6,)``。

    Returns:
        排序下标，形状 ``(6,)``。
    """
    values = np.asarray(eigenvalues, dtype=complex)
    return np.argsort(-np.angle(values), kind="stable")


def _iter_partitions(
    items: tuple[int, ...], sizes: tuple[int, ...]
) -> Iterator[tuple[tuple[int, ...], ...]]:
    """递归枚举把 ``items`` 分成给定大小组的全部方式。"""
    if not sizes:
        if not items:
            yield ()
        return
    size = sizes[0]
    if size < 0 or size > len(items):
        return
    for group in itertools.combinations(items, size):
        remaining = tuple(item for item in items if item not in group)
        for rest in _iter_partitions(remaining, sizes[1:]):
            yield (group,) + rest


def _set_partitions(
    items: Sequence[int], sizes: Sequence[int]
) -> Iterator[tuple[tuple[int, ...], ...]]:
    """枚举分组方式并去掉组顺序不同造成的重复。"""
    seen: set[tuple[tuple[int, ...], ...]] = set()
    for partition in _iter_partitions(tuple(items), tuple(sizes)):
        key = tuple(sorted(tuple(sorted(group)) for group in partition))
        if key in seen:
            continue
        seen.add(key)
        yield partition


def _group_distance(reference: Sequence[complex], candidate: Sequence[complex]) -> float:
    """两组特征值在最优配对下的距离和。"""
    if len(reference) != len(candidate):
        return math.inf
    best = math.inf
    for permutation in itertools.permutations(range(len(candidate))):
        cost = sum(
            abs(reference[index] - candidate[permutation[index]]) for index in range(len(reference))
        )
        best = min(best, float(cost))
    return best


def _assign_blocks(
    block_sizes: Sequence[int], group_sizes: Sequence[int]
) -> Iterator[tuple[tuple[int, ...], ...]]:
    """把候选块分配到参考组，块大小之和须等于组大小。

    复共轭对作为整体块，不能拆开。实根为单元素块，可以两两组合成
    二维实对。参考组按给定顺序依次分配。
    """
    blocks = tuple(range(len(block_sizes)))

    def recurse(
        remaining: tuple[int, ...],
        group_index: int,
        current: tuple[tuple[int, ...], ...],
    ) -> Iterator[tuple[tuple[int, ...], ...]]:
        if group_index == len(group_sizes):
            if not remaining:
                yield current
            return
        target = group_sizes[group_index]
        for count in range(1, len(remaining) + 1):
            for subset in itertools.combinations(remaining, count):
                if sum(block_sizes[block] for block in subset) != target:
                    continue
                rest = tuple(block for block in remaining if block not in subset)
                yield from recurse(rest, group_index + 1, current + (subset,))

    yield from recurse(blocks, 0, ())


def match_eigenvalue_groups(
    reference: npt.ArrayLike,
    reference_groups: Sequence[Sequence[int]],
    candidate: npt.ArrayLike,
    *,
    reference_eigenvectors: npt.ArrayLike | None = None,
    candidate_eigenvectors: npt.ArrayLike | None = None,
    eigenvalue_weight: float = 1e-6,
) -> tuple[np.ndarray, FloatArray, tuple[tuple[int, ...], ...]]:
    """按共轭对或实根组匹配特征值，保持组的维度。

    逐个特征值做最近距离匹配会在谱拓扑变化时把一对共轭乘子拆到不同
    的组里。这里先把候选复共轭对作为不可拆的块，实根作为可两两组合的
    单元素块，再按参考组大小枚举块分配。给出特征向量时，组间代价取
    特征子空间最大 principal angle，并以特征值距离作小权重次判据，按
    不变子空间连续跟踪模态。没有特征向量时只按特征值距离匹配。找不到
    块分配时退回任意分组，允许复根单独匹配实根。

    Args:
        reference: 参考特征值，形状 ``(n,)``。
        reference_groups: 参考分组，来自 :func:`conjugate_groups`。
        candidate: 候选特征值，形状 ``(n,)``。
        reference_eigenvectors: 参考特征向量，形状 ``(n, n)``，可选。
        candidate_eigenvectors: 候选特征向量，形状 ``(n, n)``，可选。
        eigenvalue_weight: 特征值距离在混合代价中的权重。

    Returns:
        ``(order, distances, candidate_groups)``。``order[i]`` 是参考第
        ``i`` 个特征值对应的候选下标，``distances[i]`` 是该对的复平面
        距离，``candidate_groups`` 与 ``reference_groups`` 一一对应。

    Raises:
        ValueError: 形状不一致，或参考分组没有覆盖全部特征值。
    """
    ref = np.asarray(reference, dtype=complex)
    cand = np.asarray(candidate, dtype=complex)
    if ref.ndim != 1 or cand.ndim != 1 or ref.shape != cand.shape:
        raise ValueError(f"特征值形状须一致且为一维，当前 {ref.shape} 与 {cand.shape}")
    groups = tuple(tuple(int(index) for index in group) for group in reference_groups)
    covered = sorted(index for group in groups for index in group)
    if covered != list(range(ref.size)):
        raise ValueError("reference_groups 须恰好覆盖全部参考特征值")
    sizes = tuple(len(group) for group in groups)

    ref_vectors = (
        None
        if reference_eigenvectors is None
        else np.asarray(reference_eigenvectors, dtype=complex)
    )
    cand_vectors = (
        None
        if candidate_eigenvectors is None
        else np.asarray(candidate_eigenvectors, dtype=complex)
    )
    if (ref_vectors is None) != (cand_vectors is None):
        raise ValueError("reference_eigenvectors 与 candidate_eigenvectors 须同时给出")
    if ref_vectors is not None and (
        ref_vectors.shape != (ref.size, ref.size) or cand_vectors.shape != (cand.size, cand.size)
    ):
        raise ValueError("特征向量矩阵形状须与特征值数量一致")

    candidate_blocks = conjugate_groups(cand)
    block_sizes = tuple(len(block) for block in candidate_blocks)
    structured: list[tuple[tuple[int, ...], ...]] = []
    for assignment in _assign_blocks(block_sizes, sizes):
        structured.append(
            tuple(
                tuple(index for block in group_blocks for index in candidate_blocks[block])
                for group_blocks in assignment
            )
        )
    partitions = structured if structured else list(_set_partitions(range(cand.size), sizes))

    best_cost = math.inf
    best_groups: tuple[tuple[int, ...], ...] | None = None
    for partition in partitions:
        cost = np.empty((len(groups), len(partition)))
        for row, reference_group in enumerate(groups):
            for column, candidate_group in enumerate(partition):
                distance = _group_distance(ref[list(reference_group)], cand[list(candidate_group)])
                if ref_vectors is not None and cand_vectors is not None:
                    reference_subspace = group_subspace(ref, ref_vectors, reference_group)
                    candidate_subspace = group_subspace(cand, cand_vectors, candidate_group)
                    angle = float(np.max(principal_angles(reference_subspace, candidate_subspace)))
                    distance = angle + float(eigenvalue_weight) * distance
                cost[row, column] = distance
        rows, columns = linear_sum_assignment(cost)
        total = float(cost[rows, columns].sum())
        if total < best_cost - 1e-12:
            best_cost = total
            assignment = np.empty(len(groups), dtype=int)
            assignment[rows] = columns
            best_groups = tuple(
                tuple(int(index) for index in partition[assignment[row]])
                for row in range(len(groups))
            )
    if best_groups is None:
        raise ValueError("找不到可行的特征值分组")

    order = np.zeros(ref.size, dtype=int)
    distances = np.zeros(ref.size)
    for reference_group, candidate_group in zip(groups, best_groups, strict=True):
        best_permutation = min(
            itertools.permutations(candidate_group),
            key=lambda permutation: sum(
                abs(ref[reference_group[position]] - cand[permutation[position]])
                for position in range(len(reference_group))
            ),
        )
        for position, candidate_index in enumerate(best_permutation):
            reference_index = reference_group[position]
            order[reference_index] = candidate_index
            distances[reference_index] = float(abs(ref[reference_index] - cand[candidate_index]))
    return order, distances, best_groups


def candidate_group_positions(
    candidate_order: npt.ArrayLike, candidate_group: Sequence[int]
) -> tuple[int, ...]:
    """把候选原始下标映射到按匹配顺序重排后的位置。

    ``candidate_order`` 是参考下标到候选原始下标的映射，重排后的数组满足
    ``candidate_values[position] = values[candidate_order[position]]``。候选
    分组保存的是原始下标，直接用于重排后的数组会取错列，必须先经过本映射。

    Args:
        candidate_order: 参考下标到候选原始下标的映射，形状 ``(n,)``。
        candidate_group: 候选原始下标组。

    Returns:
        重排后数组中的位置，顺序与 ``candidate_group`` 一致。

    Raises:
        ValueError: 原始下标重复或不在 ``candidate_order`` 中。
    """
    order = np.asarray(candidate_order, dtype=int)
    if order.ndim != 1 or sorted(order.tolist()) != list(range(order.size)):
        raise ValueError("candidate_order 须是 0 到 n-1 的排列")
    positions = {int(raw): position for position, raw in enumerate(order)}
    result: list[int] = []
    for raw in candidate_group:
        index = int(raw)
        if index not in positions:
            raise ValueError(f"候选下标 {index} 不在 candidate_order 中")
        result.append(positions[index])
    return tuple(result)


def conjugate_groups(
    eigenvalues: npt.ArrayLike, tolerance: float = EIGENVALUE_PAIR_TOL
) -> tuple[tuple[int, ...], ...]:
    """把特征值分成共轭对与实单根组。

    Args:
        eigenvalues: 已排序特征值，形状 ``(6,)``。
        tolerance: 判定共轭对的相对容差。

    Returns:
        下标组元组，复数共轭对为二元组，实根为单元组。若某个复根找不到
        共轭伙伴，仍按单元组返回，后续子空间按二维复结构处理。

    Raises:
        ValueError: 输入不是一维。
    """
    values = np.asarray(eigenvalues, dtype=complex)
    if values.ndim != 1:
        raise ValueError("eigenvalues 须为一维")
    remaining = list(range(values.size))
    groups: list[tuple[int, ...]] = []
    while remaining:
        index = remaining[0]
        value = values[index]
        if abs(value.imag) > 1e-12:
            conjugates = [
                other
                for other in remaining[1:]
                if abs(values[other] - np.conj(value)) <= tolerance * max(1.0, abs(value))
            ]
            if conjugates:
                partner = conjugates[0]
                groups.append((index, partner))
                remaining.remove(index)
                remaining.remove(partner)
                continue
        groups.append((index,))
        remaining.remove(index)
    return tuple(groups)


def group_subspace(
    eigenvalues: npt.ArrayLike,
    eigenvectors: npt.ArrayLike,
    indices: Sequence[int],
    *,
    real_tolerance: float = _EIGENVECTOR_REAL_TOL,
    rank_tolerance: float = _SUBSPACE_RANK_TOL,
) -> FloatArray:
    """返回一组特征值对应的实不变子空间正交基。

    复共轭对取正虚部特征向量的实部与虚部，张成二维实子空间。实特征值取
    特征向量本身。混入多个复向量时只取虚部非负的一个，避免子空间维度
    重复。

    Args:
        eigenvalues: 特征值数组，形状 ``(6,)``。
        eigenvectors: 对应特征向量矩阵，形状 ``(6, 6)``，列为特征向量。
        indices: 组内下标。
        real_tolerance: 判定特征向量为实的相对容差。
        rank_tolerance: 子空间秩判定的相对容差。

    Returns:
        正交基，形状 ``(6, d)``，``d`` 为子空间维数。

    Raises:
        ValueError: 形状不匹配或组为空。
    """
    values = np.asarray(eigenvalues, dtype=complex)
    vectors = np.asarray(eigenvectors, dtype=complex)
    members = list(indices)
    if not members:
        raise ValueError("indices 不能为空")
    if vectors.shape != (values.size, values.size):
        raise ValueError(f"eigenvectors 形状须为 ({values.size}, {values.size})")

    columns: list[np.ndarray] = []
    complex_members = [index for index in members if abs(values[index].imag) > 1e-12]
    if complex_members:
        representative = max(complex_members, key=lambda index: values[index].imag)
        vector = vectors[:, representative]
        columns.extend([vector.real, vector.imag])
    for index in members:
        if index in complex_members:
            continue
        vector = vectors[:, index]
        if np.max(np.abs(vector.imag)) <= real_tolerance * max(1.0, np.max(np.abs(vector))):
            columns.append(vector.real)
        else:
            columns.extend([vector.real, vector.imag])

    matrix = np.column_stack(columns)
    left, singular, _ = np.linalg.svd(matrix, full_matrices=False)
    if singular.size == 0 or singular[0] <= 0.0:
        raise ValueError("特征向量退化，无法构造不变子空间")
    rank = int(np.count_nonzero(singular > singular[0] * rank_tolerance))
    if rank == 0:
        raise ValueError("特征向量退化，无法构造不变子空间")
    return left[:, :rank]


def principal_angles(first: npt.ArrayLike, second: npt.ArrayLike) -> FloatArray:
    """返回两个子空间之间的 principal angle。

    子空间基须列正交。返回角按升序排列，长度为两个子空间维数的较小值。

    Args:
        first: 第一个子空间正交基，形状 ``(6, d1)``。
        second: 第二个子空间正交基，形状 ``(6, d2)``。

    Returns:
        principal angle 数组，单位 rad，按升序排列。

    Raises:
        ValueError: 行数不一致或某个基为空。
    """
    left = np.asarray(first, dtype=float)
    right = np.asarray(second, dtype=float)
    if left.ndim != 2 or right.ndim != 2 or left.shape[0] != right.shape[0]:
        raise ValueError("子空间基须为二维数组且行数一致")
    if left.shape[1] == 0 or right.shape[1] == 0:
        raise ValueError("子空间基不能为空")
    singular = np.linalg.svd(left.T @ right, compute_uv=False)
    return np.arccos(np.clip(singular, -1.0, 1.0))


def canonicalize_eigenvectors(eigenvectors: npt.ArrayLike) -> ComplexArray:
    """逐列单位化并固定相位，使最大模分量为正实数。

    Args:
        eigenvectors: 特征向量矩阵，形状 ``(6, n)``。

    Returns:
        处理后的复特征向量矩阵，形状与输入相同。

    Raises:
        ValueError: 出现零列或输入不是二维。
    """
    vectors = np.asarray(eigenvectors, dtype=complex)
    if vectors.ndim != 2:
        raise ValueError("eigenvectors 须为二维数组")
    result = np.empty_like(vectors)
    for index in range(vectors.shape[1]):
        vector = vectors[:, index]
        norm = float(np.linalg.norm(vector))
        if norm <= 0.0:
            raise ValueError(f"第 {index} 列特征向量为零")
        vector = vector / norm
        pivot = int(np.argmax(np.abs(vector)))
        vector = vector * np.exp(-1j * np.angle(vector[pivot]))
        result[:, index] = vector
    return result


def align_eigenvectors(reference: npt.ArrayLike, candidate: npt.ArrayLike) -> ComplexArray:
    """把候选特征向量的整体相位对齐到参考特征向量。

    复向量乘相位使 ``v_ref^H v_candidate`` 为非负实数。实向量只做符号
    对齐，避免把实模态变成复向量。

    Args:
        reference: 参考特征向量矩阵，形状 ``(6, n)``。
        candidate: 候选特征向量矩阵，形状 ``(6, n)``。

    Returns:
        对齐后的候选特征向量，形状与输入相同。

    Raises:
        ValueError: 两个输入形状不一致。
    """
    left = np.asarray(reference, dtype=complex)
    right = np.asarray(candidate, dtype=complex)
    if left.shape != right.shape:
        raise ValueError(f"特征向量形状须一致，当前 {left.shape} 与 {right.shape}")
    result = right.copy()
    for index in range(right.shape[1]):
        vector = result[:, index]
        overlap = np.vdot(left[:, index], vector)
        if abs(overlap) <= 1e-14:
            continue
        if np.max(np.abs(vector.imag)) <= _EIGENVECTOR_REAL_TOL * max(1.0, np.max(np.abs(vector))):
            if overlap.real < 0.0:
                result[:, index] = -vector.real
        else:
            result[:, index] = vector * np.exp(-1j * np.angle(overlap))
    return result


def modal_coefficients(eigenvectors: npt.ArrayLike, state: npt.ArrayLike) -> ComplexArray:
    """把状态分解到特征基，返回 ``V^-1 x``。

    Args:
        eigenvectors: 特征向量矩阵，形状 ``(6, 6)``，列为特征向量。
        state: 状态向量，形状 ``(6,)``。

    Returns:
        模态系数，形状 ``(6,)``，复数。

    Raises:
        ValueError: 形状不匹配。
        numpy.linalg.LinAlgError: 特征基奇异。
    """
    vectors = np.asarray(eigenvectors, dtype=complex)
    values = np.asarray(state, dtype=float)
    if vectors.ndim != 2 or vectors.shape[0] != vectors.shape[1]:
        raise ValueError(f"eigenvectors 须为方阵，当前 {vectors.shape}")
    if values.shape != (vectors.shape[0],):
        raise ValueError(f"state 形状须为 ({vectors.shape[0]},)，当前 {values.shape}")
    return np.linalg.solve(vectors, values.astype(complex))


def radial_probe_synodic(
    from_j2000_matrix: npt.ArrayLike,
    target_j2000: npt.ArrayLike,
    moon_j2000: npt.ArrayLike,
    probe_km: float,
) -> FloatArray:
    """构造目标径向偏移的会合系相对状态。

    偏移方向取目标相对月球的径向，大小 ``probe_km``，速度偏移为零。先
    在 J2000 形成相对状态，再用给定历元的 ``d x_syn / d x_j2000`` 线性
    部分换到会合系。

    Args:
        from_j2000_matrix: 会合系对 J2000 的 6x6 线性映射，形状 ``(6, 6)``。
        target_j2000: 目标 J2000 状态，形状 ``(6,)``，位置单位 km。
        moon_j2000: 月球 J2000 状态，形状 ``(6,)``，位置单位 km。
        probe_km: 径向偏移，单位 km。

    Returns:
        会合系相对状态，形状 ``(6,)``，无量纲。

    Raises:
        ValueError: 形状不匹配或目标与月球位置重合。
    """
    target = np.asarray(target_j2000, dtype=float)
    moon = np.asarray(moon_j2000, dtype=float)
    matrix = np.asarray(from_j2000_matrix, dtype=float)
    if target.shape != (6,) or moon.shape != (6,):
        raise ValueError("target_j2000 与 moon_j2000 形状须为 (6,)")
    if matrix.shape != (6, 6):
        raise ValueError(f"from_j2000_matrix 形状须为 (6, 6)，当前 {matrix.shape}")
    radial = target[:3] - moon[:3]
    norm = float(np.linalg.norm(radial))
    if norm <= 0.0:
        raise ValueError("目标与月球位置重合，径向方向退化")
    delta = np.zeros(6)
    delta[:3] = float(probe_km) * radial / norm
    return matrix @ delta


def synodic_drift(
    initial_synodic: npt.ArrayLike,
    current_synodic: npt.ArrayLike,
    length_km: float,
    time_unit_s: float,
) -> tuple[FloatArray, FloatArray, float, float]:
    """把会合系状态差换算到位置 km 与速度 m/s。

    Args:
        initial_synodic: 初始会合系状态，形状 ``(6,)``，无量纲。
        current_synodic: 当前会合系状态，形状 ``(6,)``，无量纲。
        length_km: 当前会合系长度尺度，单位 km。
        time_unit_s: 一个 TU 对应的秒数。

    Returns:
        ``(position_vector_km, velocity_vector_m_s, position_norm_km,
        velocity_norm_m_s)``。

    Raises:
        ValueError: 形状不匹配或长度尺度、时间单位非正。
    """
    initial = np.asarray(initial_synodic, dtype=float)
    current = np.asarray(current_synodic, dtype=float)
    if initial.shape != (6,) or current.shape != (6,):
        raise ValueError("状态形状须为 (6,)")
    if length_km <= 0.0 or time_unit_s <= 0.0:
        raise ValueError("length_km 与 time_unit_s 须为正数")
    delta = current - initial
    position = delta[:3] * float(length_km)
    velocity = delta[3:] * float(length_km) / float(time_unit_s) * 1000.0
    return (
        position,
        velocity,
        float(np.linalg.norm(position)),
        float(np.linalg.norm(velocity)),
    )


def _wrap_angle(value: float) -> float:
    """把角度差折到 [-pi, pi)。"""
    return float((float(value) + math.pi) % (2.0 * math.pi) - math.pi)


@dataclass(frozen=True)
class EigenvalueMatch:
    """单个特征值与 CR3BP 乘子的匹配结果。"""

    reference_index: int
    candidate_index: int
    reference_eigenvalue: complex
    candidate_eigenvalue: complex
    modulus_relative_error: float
    argument_difference: float
    eigenvalue_distance: float


@dataclass(frozen=True)
class ModeGroupMatch:
    """一组特征子空间的匹配结果。"""

    reference_indices: tuple[int, ...]
    candidate_indices: tuple[int, ...]
    reference_eigenvalues: tuple[complex, ...]
    candidate_eigenvalues: tuple[complex, ...]
    principal_angles: tuple[float, ...]
    reference_dimension: int
    candidate_dimension: int


@dataclass(frozen=True)
class PeriodResult:
    """一个频闪周期的分析结果。"""

    index: int
    et_start: float
    et_end: float
    elapsed_tu_start: float
    elapsed_tu_end: float
    reference_synodic: FloatArray
    drift_position_km: float
    drift_velocity_m_s: float
    drift_position_km_vector: FloatArray
    drift_velocity_m_s_vector: FloatArray
    monodromy: FloatArray
    eigenvalues: ComplexArray
    eigenvectors: ComplexArray
    eigenvector_condition: float
    eigenvalue_matches: tuple[EigenvalueMatch, ...]
    group_matches: tuple[ModeGroupMatch, ...]
    modal_coefficients_hf: ComplexArray
    modal_coefficients_cr3bp: ComplexArray
    modal_group_amplitudes_hf: tuple[float, ...]
    modal_group_amplitudes_cr3bp: tuple[float, ...]
    modal_group_shares_hf: tuple[float, ...]
    modal_group_shares_cr3bp: tuple[float, ...]
    modal_vector_relative_drift: float
    modal_share_vector_drift: float
    modal_share_drift_from_initial: float


@dataclass(frozen=True)
class EpochResult:
    """一个历元的完整结果。"""

    epoch: str
    et0: float
    period_tu_cr3bp: float
    period_tu_hf: float
    period_seconds: float
    period_days: float
    time_unit_s: float
    characteristic_length_km: float
    reference_length_km: float
    seed_synodic: FloatArray
    seed_j2000: FloatArray
    cr3bp_monodromy: FloatArray
    cr3bp_eigenvalues: ComplexArray
    cr3bp_eigenvectors: ComplexArray
    cr3bp_condition: float
    probe_km: float
    probe_synodic: FloatArray
    periods: tuple[PeriodResult, ...]
    elapsed_s: float


def _reference_modules() -> tuple[Any, Any]:
    """按运行方式导入 #954 与 #953 的研究模块。"""
    if __package__:
        reference = importlib.import_module(f"{__package__}.high_fidelity_reference")
        relative = importlib.import_module(f"{__package__}.high_fidelity_relative")
    else:
        reference = importlib.import_module("high_fidelity_reference")
        relative = importlib.import_module("high_fidelity_relative")
    return reference, relative


def _build_seed(dynamics: Any, args: argparse.Namespace) -> Any:
    """构造拟 DRO 种子。"""
    reference, _ = _reference_modules()
    return reference.build_quasi_dro_seed(
        grid=args.grid,
        amplitude=args.amplitude,
        phase_z=args.section_phase_z,
        dynamics=dynamics,
    )


def _run_epoch(
    spice: Any,
    dynamics: Any,
    seed: Any,
    epoch: str,
    args: argparse.Namespace,
) -> EpochResult:
    """运行一个历元的开环参考传播与逐周期模态分析。"""
    from e2m2e.algorithm.coordinate.synodic_j2000 import SynodicJ2000System

    reference, relative = _reference_modules()
    started = time.perf_counter()
    et0 = float(spice.utc_to_et(epoch))
    synodic = SynodicJ2000System(dynamics.system, spice)
    frame = reference._synodic_frame(synodic, et0)
    scale = float(reference._period_scaling(frame, dynamics))
    period_tu_hf = float(seed.period_tu) * scale
    period_seconds = period_tu_hf * float(frame.time_unit)
    # 多传播一个周期，用于在第十个周期边界给出局部特征基。参考轨迹本身
    # 仍只取 periods 个周期，漂移表只到 t_periods。
    boundaries = et0 + np.arange(int(args.periods) + 2, dtype=float) * period_seconds

    seed_synodic = np.asarray(seed.section_synodic, dtype=float)
    seed_j2000 = frame.to_j2000(seed_synodic, et0)
    model = reference.build_reference_model(
        spice,
        earth_degree=int(args.earth_degree),
        moon_degree=int(args.moon_degree),
        srp_area=None if args.no_srp else float(args.srp_area),
        srp_mass=float(args.srp_mass),
        srp_cr=float(args.srp_cr),
        rtol=float(args.rtol),
        atol=float(args.atol),
        max_step=float(args.max_step),
    )

    stm = relative.propagate_relative_stm(
        model,
        frame,
        seed_j2000,
        (et0, float(boundaries[-1])),
        t_eval=boundaries,
        max_steps=int(args.max_steps),
    )
    if len(stm.et) != int(args.periods) + 2:
        raise RuntimeError(f"边界 STM 数量为 {len(stm.et)}，期望 {int(args.periods) + 2}")
    matrices = stroboscopic_matrices(stm.stm_synodic)

    cr3bp = dynamics.propagate(
        seed_synodic,
        (0.0, float(seed.period_tu)),
        t_eval=[float(seed.period_tu)],
        with_stm=True,
    )
    cr3bp_monodromy = np.asarray(cr3bp["stm"], dtype=float)[-1]
    cr3bp_values, cr3bp_vectors = np.linalg.eig(cr3bp_monodromy)
    order = eigen_order(cr3bp_values)
    cr3bp_values = cr3bp_values[order]
    cr3bp_vectors = canonicalize_eigenvectors(cr3bp_vectors[:, order])
    groups = conjugate_groups(cr3bp_values)
    reference_length = float(dynamics.system.characteristic_length)
    if reference_length <= 0.0:
        raise ValueError("CR3BP 特征长度须为正数")

    moon0 = np.asarray(spice.get_body_state("MOON", et0, "J2000", "EARTH"), dtype=float)
    probe = radial_probe_synodic(
        frame.from_j2000_matrix(et0),
        seed_j2000,
        moon0,
        float(args.probe_km),
    )
    scale0 = float(frame.characteristic_length(et0)) / reference_length
    initial_cr3bp = scale0 * probe
    coefficients_cr3bp_initial = modal_coefficients(cr3bp_vectors, initial_cr3bp)

    period_results: list[PeriodResult] = []
    initial_shares_hf = np.zeros(len(groups))
    for index in range(int(args.periods) + 1):
        et_start = float(boundaries[index])
        et_end = float(boundaries[index + 1])
        if index == 0:
            reference_synodic = seed_synodic.copy()
            position_vector = np.zeros(3)
            velocity_vector = np.zeros(3)
            position_km = 0.0
            velocity_m_s = 0.0
        else:
            reference_synodic = frame.from_j2000(stm.target_j2000[index], et_start)
            position_vector, velocity_vector, position_km, velocity_m_s = synodic_drift(
                seed_synodic,
                reference_synodic,
                float(frame.characteristic_length(et_start)),
                float(frame.time_unit),
            )
        values, vectors = np.linalg.eig(matrices[index])
        candidate_order, distances, candidate_groups = match_eigenvalue_groups(
            cr3bp_values,
            groups,
            values,
            reference_eigenvectors=cr3bp_vectors,
            candidate_eigenvectors=vectors,
        )
        candidate_values = values[candidate_order]
        candidate_vectors = vectors[:, candidate_order]
        candidate_vectors = canonicalize_eigenvectors(candidate_vectors)
        candidate_vectors = align_eigenvectors(cr3bp_vectors, candidate_vectors)
        condition = float(np.linalg.cond(candidate_vectors))

        eigenvalue_matches = tuple(
            EigenvalueMatch(
                reference_index=position,
                candidate_index=int(candidate_order[position]),
                reference_eigenvalue=complex(cr3bp_values[position]),
                candidate_eigenvalue=complex(candidate_values[position]),
                modulus_relative_error=float(
                    abs(abs(candidate_values[position]) - abs(cr3bp_values[position]))
                    / abs(cr3bp_values[position])
                ),
                argument_difference=_wrap_angle(
                    float(np.angle(candidate_values[position]))
                    - float(np.angle(cr3bp_values[position]))
                ),
                eigenvalue_distance=float(distances[position]),
            )
            for position in range(cr3bp_values.size)
        )

        group_matches: list[ModeGroupMatch] = []
        for group_index, group in enumerate(groups):
            candidate_group = candidate_groups[group_index]
            candidate_positions = candidate_group_positions(candidate_order, candidate_group)
            reference_subspace = group_subspace(cr3bp_values, cr3bp_vectors, group)
            candidate_subspace = group_subspace(
                candidate_values, candidate_vectors, candidate_positions
            )
            group_matches.append(
                ModeGroupMatch(
                    reference_indices=tuple(int(index) for index in group),
                    candidate_indices=candidate_group,
                    reference_eigenvalues=tuple(complex(cr3bp_values[index]) for index in group),
                    candidate_eigenvalues=tuple(
                        complex(candidate_values[position]) for position in candidate_positions
                    ),
                    principal_angles=tuple(
                        float(angle)
                        for angle in principal_angles(reference_subspace, candidate_subspace)
                    ),
                    reference_dimension=int(reference_subspace.shape[1]),
                    candidate_dimension=int(candidate_subspace.shape[1]),
                )
            )

        state_hf = np.asarray(stm.stm_synodic[index], dtype=float) @ probe
        scale_k = float(frame.characteristic_length(et_start)) / reference_length
        coefficients_hf = scale_k * modal_coefficients(candidate_vectors, state_hf)
        coefficients_cr3bp = (cr3bp_values**index) * coefficients_cr3bp_initial
        amplitudes_hf = np.array(
            [float(np.linalg.norm(coefficients_hf[list(group)])) for group in groups]
        )
        amplitudes_cr3bp = np.array(
            [float(np.linalg.norm(coefficients_cr3bp[list(group)])) for group in groups]
        )
        total_hf = float(np.linalg.norm(coefficients_hf))
        total_cr3bp = float(np.linalg.norm(coefficients_cr3bp))
        shares_hf = amplitudes_hf / total_hf if total_hf > 0.0 else amplitudes_hf
        shares_cr3bp = amplitudes_cr3bp / total_cr3bp if total_cr3bp > 0.0 else amplitudes_cr3bp
        if index == 0:
            initial_shares_hf = shares_hf
            share_drift_from_initial = 0.0
        else:
            share_drift_from_initial = float(np.linalg.norm(shares_hf - initial_shares_hf))

        period_results.append(
            PeriodResult(
                index=index,
                et_start=et_start,
                et_end=et_end,
                elapsed_tu_start=float((et_start - et0) / frame.time_unit),
                elapsed_tu_end=float((et_end - et0) / frame.time_unit),
                reference_synodic=np.asarray(reference_synodic, dtype=float),
                drift_position_km=position_km,
                drift_velocity_m_s=velocity_m_s,
                drift_position_km_vector=np.asarray(position_vector, dtype=float),
                drift_velocity_m_s_vector=np.asarray(velocity_vector, dtype=float),
                monodromy=np.asarray(matrices[index], dtype=float),
                eigenvalues=np.asarray(candidate_values, dtype=complex),
                eigenvectors=np.asarray(candidate_vectors, dtype=complex),
                eigenvector_condition=condition,
                eigenvalue_matches=eigenvalue_matches,
                group_matches=tuple(group_matches),
                modal_coefficients_hf=np.asarray(coefficients_hf, dtype=complex),
                modal_coefficients_cr3bp=np.asarray(coefficients_cr3bp, dtype=complex),
                modal_group_amplitudes_hf=tuple(float(value) for value in amplitudes_hf),
                modal_group_amplitudes_cr3bp=tuple(float(value) for value in amplitudes_cr3bp),
                modal_group_shares_hf=tuple(float(value) for value in shares_hf),
                modal_group_shares_cr3bp=tuple(float(value) for value in shares_cr3bp),
                modal_vector_relative_drift=float(
                    np.linalg.norm(coefficients_hf - coefficients_cr3bp)
                    / max(np.linalg.norm(coefficients_cr3bp), 1e-300)
                ),
                modal_share_vector_drift=float(np.linalg.norm(shares_hf - shares_cr3bp)),
                modal_share_drift_from_initial=share_drift_from_initial,
            )
        )

    return EpochResult(
        epoch=epoch,
        et0=et0,
        period_tu_cr3bp=float(seed.period_tu),
        period_tu_hf=period_tu_hf,
        period_seconds=period_seconds,
        period_days=period_seconds / 86400.0,
        time_unit_s=float(frame.time_unit),
        characteristic_length_km=float(frame.characteristic_length(et0)),
        reference_length_km=reference_length,
        seed_synodic=np.asarray(seed_synodic, dtype=float),
        seed_j2000=np.asarray(seed_j2000, dtype=float),
        cr3bp_monodromy=np.asarray(cr3bp_monodromy, dtype=float),
        cr3bp_eigenvalues=np.asarray(cr3bp_values, dtype=complex),
        cr3bp_eigenvectors=np.asarray(cr3bp_vectors, dtype=complex),
        cr3bp_condition=float(np.linalg.cond(cr3bp_vectors)),
        probe_km=float(args.probe_km),
        probe_synodic=np.asarray(probe, dtype=float),
        periods=tuple(period_results),
        elapsed_s=time.perf_counter() - started,
    )


def _complex_payload(value: complex) -> dict[str, float]:
    """把复数拆成可序列化字段。"""
    return {
        "real": float(value.real),
        "imag": float(value.imag),
        "modulus": float(abs(value)),
        "argument": float(np.angle(value)),
    }


def _json_payload(results: Sequence[EpochResult], config: dict[str, Any]) -> dict[str, Any]:
    """组装 JSON 结果。"""
    epochs = []
    for result in results:
        periods = []
        for period in result.periods:
            periods.append(
                {
                    "index": period.index,
                    "et_start": period.et_start,
                    "et_end": period.et_end,
                    "elapsed_tu_start": period.elapsed_tu_start,
                    "elapsed_tu_end": period.elapsed_tu_end,
                    "reference_synodic": period.reference_synodic.tolist(),
                    "drift_position_km": period.drift_position_km,
                    "drift_velocity_m_s": period.drift_velocity_m_s,
                    "drift_position_km_vector": period.drift_position_km_vector.tolist(),
                    "drift_velocity_m_s_vector": period.drift_velocity_m_s_vector.tolist(),
                    "monodromy": period.monodromy.tolist(),
                    "eigenvalues": [_complex_payload(value) for value in period.eigenvalues],
                    "eigenvectors_real": period.eigenvectors.real.tolist(),
                    "eigenvectors_imag": period.eigenvectors.imag.tolist(),
                    "eigenvector_condition": period.eigenvector_condition,
                    "eigenvalue_matches": [
                        {
                            "reference_index": match.reference_index,
                            "candidate_index": match.candidate_index,
                            "reference_eigenvalue": _complex_payload(match.reference_eigenvalue),
                            "candidate_eigenvalue": _complex_payload(match.candidate_eigenvalue),
                            "modulus_relative_error": match.modulus_relative_error,
                            "argument_difference": match.argument_difference,
                            "eigenvalue_distance": match.eigenvalue_distance,
                        }
                        for match in period.eigenvalue_matches
                    ],
                    "group_matches": [
                        {
                            "reference_indices": list(match.reference_indices),
                            "candidate_indices": list(match.candidate_indices),
                            "reference_eigenvalues": [
                                _complex_payload(value) for value in match.reference_eigenvalues
                            ],
                            "candidate_eigenvalues": [
                                _complex_payload(value) for value in match.candidate_eigenvalues
                            ],
                            "principal_angles": list(match.principal_angles),
                            "reference_dimension": match.reference_dimension,
                            "candidate_dimension": match.candidate_dimension,
                        }
                        for match in period.group_matches
                    ],
                    "modal_coefficients_hf": [
                        _complex_payload(value) for value in period.modal_coefficients_hf
                    ],
                    "modal_coefficients_cr3bp": [
                        _complex_payload(value) for value in period.modal_coefficients_cr3bp
                    ],
                    "modal_group_amplitudes_hf": list(period.modal_group_amplitudes_hf),
                    "modal_group_amplitudes_cr3bp": list(period.modal_group_amplitudes_cr3bp),
                    "modal_group_shares_hf": list(period.modal_group_shares_hf),
                    "modal_group_shares_cr3bp": list(period.modal_group_shares_cr3bp),
                    "modal_vector_relative_drift": period.modal_vector_relative_drift,
                    "modal_share_vector_drift": period.modal_share_vector_drift,
                    "modal_share_drift_from_initial": period.modal_share_drift_from_initial,
                }
            )
        epochs.append(
            {
                "epoch": result.epoch,
                "et0": result.et0,
                "period_tu_cr3bp": result.period_tu_cr3bp,
                "period_tu_hf": result.period_tu_hf,
                "period_seconds": result.period_seconds,
                "period_days": result.period_days,
                "time_unit_s": result.time_unit_s,
                "characteristic_length_km": result.characteristic_length_km,
                "reference_length_km": result.reference_length_km,
                "seed_synodic": result.seed_synodic.tolist(),
                "seed_j2000": result.seed_j2000.tolist(),
                "cr3bp_monodromy": result.cr3bp_monodromy.tolist(),
                "cr3bp_eigenvalues": [
                    _complex_payload(value) for value in result.cr3bp_eigenvalues
                ],
                "cr3bp_eigenvectors_real": result.cr3bp_eigenvectors.real.tolist(),
                "cr3bp_eigenvectors_imag": result.cr3bp_eigenvectors.imag.tolist(),
                "cr3bp_condition": result.cr3bp_condition,
                "probe_km": result.probe_km,
                "probe_synodic": result.probe_synodic.tolist(),
                "elapsed_s": result.elapsed_s,
                "periods": periods,
            }
        )
    return {"config": config, "epochs": epochs}


def _format_markdown(results: Sequence[EpochResult], config: dict[str, Any]) -> str:
    """生成 Markdown 结果表。"""
    lines: list[str] = ["# 频闪单值矩阵与 Floquet 模态漂移（#955）", ""]
    lines.append(
        f"- 拟 DRO 成员：{config['grid']} 点，振幅 {config['amplitude']:.6f}，"
        f"截面相位 {config['section_phase_z'] / math.pi:.3f} pi"
    )
    lines.append(
        f"- 力模型：地球 EGM96 {config['earth_degree']} 阶，月球 GRGM900C "
        f"{config['moon_degree']} 阶，月球与地球固体潮，太阳、金星、木星，"
        + (
            f"光压 {config['srp_area']} m2、{config['srp_mass']:.0f} kg、"
            f"Cr {config['srp_cr']}，地球与月球圆锥阴影"
            if not config["no_srp"]
            else "不含光压"
        )
    )
    lines.append(f"- 频闪周期数：{config['periods']}，探针：目标径向 {config['probe_km']} km 偏移")
    lines.append("- 参考轨迹：种子在 et0 映射到地心 J2000，用全模型开环传播，不要求一周期闭合")
    lines.append(
        "- 说明：高保真频闪矩阵的特征分解只是沿开环轨迹的局部 Floquet 近似，"
        "参考轨迹本身不是严格周期解"
    )
    lines.append("")
    if any(period.eigenvector_condition > 1e8 for result in results for period in result.periods):
        lines.append(
            "至少一个周期的特征向量条件数超过 1e8，模态系数对特征基扰动敏感，"
            "读表时以 principal angle 与特征值为主。"
        )
        lines.append("")

    for result in results:
        lines.append(f"## 历元 {result.epoch}")
        lines.append("")
        lines.append(f"- SPICE et0 = {result.et0:.3f} s")
        lines.append(f"- CR3BP 频闪周期 = {result.period_tu_cr3bp:.9f} TU")
        lines.append(
            f"- 高保真频闪周期 = {result.period_tu_hf:.9f} TU = "
            f"{result.period_seconds:.1f} s = {result.period_days:.6f} d"
        )
        lines.append(
            f"- 历元处瞬时地月距 = {result.characteristic_length_km:.3f} km，"
            f"CR3BP 特征长度 = {result.reference_length_km:.3f} km"
        )
        lines.append(f"- CR3BP 单值矩阵特征向量条件数 = {result.cr3bp_condition:.3e}")
        lines.append(f"- 本历元耗时 = {result.elapsed_s:.1f} s")
        lines.append("")

        lines.append("### 参考轨迹相空间漂移")
        lines.append("")
        header = ["边界 k", "会合系时间 TU", "位置漂移 km", "速度漂移 m/s"]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        for period in result.periods:
            lines.append(
                "| "
                + " | ".join(
                    [
                        str(period.index),
                        f"{period.elapsed_tu_start:.6f}",
                        f"{period.drift_position_km:.6e}",
                        f"{period.drift_velocity_m_s:.6e}",
                    ]
                )
                + " |"
            )
        lines.append("")
        lines.append(
            f"边界 k = 0 为种子截面，k = {config['periods']} 为 "
            f"{config['periods']} 个频闪周期后。"
            f"k = {config['periods']} 的局部特征基由 t_{config['periods']} 到 "
            f"t_{config['periods'] + 1} 的矩阵给出，参考轨迹只到 "
            f"t_{config['periods']}。漂移包含环面截面上的慢相位推进，"
            "不是一周期闭合残差。"
        )
        lines.append("")

        lines.append("### CR3BP 单值矩阵乘子")
        lines.append("")
        header = ["模式", "实部", "虚部", "模", "幅角 rad"]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        for index, value in enumerate(result.cr3bp_eigenvalues):
            lines.append(
                "| "
                + " | ".join(
                    [
                        f"M{index + 1}",
                        f"{value.real:+.9e}",
                        f"{value.imag:+.9e}",
                        f"{abs(value):.9f}",
                        f"{np.angle(value):+.9f}",
                    ]
                )
                + " |"
            )
        lines.append("")

        lines.append("### 高保真频闪矩阵特征值与 CR3BP 匹配")
        lines.append("")
        header = [
            "边界 k",
            "模式",
            "abs(lambda_HF)",
            "arg lambda_HF rad",
            "abs(lambda_CR3BP)",
            "arg lambda_CR3BP rad",
            "模相对误差",
            "幅角差 rad",
            "dlambda",
        ]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        for period in result.periods:
            for match in period.eigenvalue_matches:
                lines.append(
                    "| "
                    + " | ".join(
                        [
                            str(period.index),
                            f"M{match.reference_index + 1}",
                            f"{abs(match.candidate_eigenvalue):.9e}",
                            f"{np.angle(match.candidate_eigenvalue):+.9f}",
                            f"{abs(match.reference_eigenvalue):.9e}",
                            f"{np.angle(match.reference_eigenvalue):+.9f}",
                            f"{match.modulus_relative_error:.6e}",
                            f"{match.argument_difference:+.6e}",
                            f"{match.eigenvalue_distance:.6e}",
                        ]
                    )
                    + " |"
                )
        lines.append("")

        lines.append("### 特征子空间 principal angle")
        lines.append("")
        header = [
            "边界 k",
            "模式组",
            "CR3BP 乘子",
            "HF 乘子",
            "维数",
            "最小角 rad",
            "最大角 rad",
        ]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        for period in result.periods:
            for match in period.group_matches:
                cr3bp_text = ", ".join(
                    f"{value.real:+.6f}{value.imag:+.6f}i" for value in match.reference_eigenvalues
                )
                hf_text = ", ".join(
                    f"{value.real:+.6f}{value.imag:+.6f}i" for value in match.candidate_eigenvalues
                )
                angles = match.principal_angles
                lines.append(
                    "| "
                    + " | ".join(
                        [
                            str(period.index),
                            "/".join(f"M{index + 1}" for index in match.reference_indices),
                            cr3bp_text,
                            hf_text,
                            f"{match.reference_dimension}/{match.candidate_dimension}",
                            f"{min(angles):.6e}",
                            f"{max(angles):.6e}",
                        ]
                    )
                    + " |"
                )
        lines.append("")

        lines.append("### 模态系数")
        lines.append("")
        lines.append(
            f"探针为 {result.probe_km} km 径向偏移。系数取 CR3BP 特征长度单位，"
            "特征向量已单位化并按 CR3BP 相位对齐。"
        )
        lines.append("")
        header = [
            "边界 k",
            "模式",
            "abs(c_HF)",
            "arg c_HF rad",
            "abs(c_CR3BP)",
            "arg c_CR3BP rad",
            "模相对差",
        ]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        selected = [
            period for period in result.periods if period.index in (0, 1, config["periods"])
        ]
        if not selected:
            selected = list(result.periods[:2])
        for period in selected:
            for index in range(result.cr3bp_eigenvalues.size):
                hf_value = complex(period.modal_coefficients_hf[index])
                cr_value = complex(period.modal_coefficients_cr3bp[index])
                relative = (
                    abs(abs(hf_value) - abs(cr_value)) / abs(cr_value)
                    if abs(cr_value) > 0.0
                    else float("nan")
                )
                lines.append(
                    "| "
                    + " | ".join(
                        [
                            str(period.index),
                            f"M{index + 1}",
                            f"{abs(hf_value):.6e}",
                            f"{np.angle(hf_value):+.6f}",
                            f"{abs(cr_value):.6e}",
                            f"{np.angle(cr_value):+.6f}",
                            f"{relative:.6e}",
                        ]
                    )
                    + " |"
                )
        lines.append("")

        lines.append("### 模态组幅值与份额")
        lines.append("")
        header = [
            "边界 k",
            "模式组",
            "abs(c_HF)",
            "abs(c_CR3BP)",
            "HF 份额",
            "CR3BP 份额",
        ]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        for period in result.periods:
            for group_index, group in enumerate(period.group_matches):
                lines.append(
                    "| "
                    + " | ".join(
                        [
                            str(period.index),
                            "/".join(f"M{index + 1}" for index in group.reference_indices),
                            f"{period.modal_group_amplitudes_hf[group_index]:.6e}",
                            f"{period.modal_group_amplitudes_cr3bp[group_index]:.6e}",
                            f"{period.modal_group_shares_hf[group_index]:.6f}",
                            f"{period.modal_group_shares_cr3bp[group_index]:.6f}",
                        ]
                    )
                    + " |"
                )
        lines.append("")

        lines.append("### 模态系数总体漂移")
        lines.append("")
        header = [
            "边界 k",
            "全体系数相对 CR3BP 漂移",
            "份额向量相对 CR3BP 差",
            "份额向量相对 k=0 漂移",
            "HF 主导组",
        ]
        lines.append("| " + " | ".join(header) + " |")
        lines.append("| " + " | ".join(["---"] * len(header)) + " |")
        for period in result.periods:
            dominant = int(np.argmax(period.modal_group_shares_hf))
            dominant_name = "/".join(
                f"M{index + 1}" for index in period.group_matches[dominant].reference_indices
            )
            lines.append(
                "| "
                + " | ".join(
                    [
                        str(period.index),
                        f"{period.modal_vector_relative_drift:.6e}",
                        f"{period.modal_share_vector_drift:.6e}",
                        f"{period.modal_share_drift_from_initial:.6e}",
                        dominant_name,
                    ]
                )
                + " |"
            )
        lines.append("")

    lines.append("## 判读")
    lines.append("")
    lines.append(
        "参考轨迹不闭合，表里的相空间漂移是开环传播相对种子截面的差。"
        "频闪矩阵特征值模偏离一表示局部线性化在该周期上具有双曲放大或"
        "收缩，幅角差反映模态旋转率漂移。匹配以特征子空间 principal angle "
        "为主，特征值距离为次，避免谱拓扑变化时把一对共轭乘子拆到不同组。"
        "principal angle 衡量 CR3BP 与高保真特征子空间的夹角，模相对误差与"
        "幅角差衡量乘子本身的漂移。模态系数在 CR3BP 特征长度单位下比较，"
        "份额是各组幅值占六维系数范数的比例。高保真会合系 STM 的共轭含"
        "瞬时地月距脉动，不是辛变换，特征值不必成倒数对。"
    )
    lines.append("")
    return "\n".join(lines)


def _parse_epochs(value: str) -> list[str]:
    """解析逗号分隔的历元列表。"""
    epochs = [item.strip() for item in value.split(",") if item.strip()]
    if not epochs:
        raise ValueError("--epochs 不能为空")
    return epochs


def _apply_quick(args: argparse.Namespace) -> None:
    """把默认参数替换成低成本的冒烟配置，显式给出的非默认值保持不变。"""
    if args.grid == DEFAULT_GRID:
        args.grid = QUICK_GRID
    if args.amplitude == DEFAULT_AMPLITUDE:
        args.amplitude = QUICK_AMPLITUDE
    if args.moon_degree == DEFAULT_MOON_DEGREE:
        args.moon_degree = QUICK_MOON_DEGREE
    if args.periods == DEFAULT_PERIODS:
        args.periods = QUICK_PERIODS
    if args.max_step == DEFAULT_MAX_STEP:
        args.max_step = QUICK_MAX_STEP


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--epochs",
        default=",".join(DEFAULT_EPOCHS),
        help="逗号分隔的起始历元 UTC，默认一个历元",
    )
    parser.add_argument("--periods", type=int, default=DEFAULT_PERIODS, help="频闪周期数")
    parser.add_argument("--grid", type=int, default=DEFAULT_GRID, help="拟 DRO 相位网格点数")
    parser.add_argument(
        "--amplitude", type=float, default=DEFAULT_AMPLITUDE, help="拟 DRO 法向振幅"
    )
    parser.add_argument(
        "--section-phase-z",
        type=float,
        default=DEFAULT_SECTION_PHASE_Z,
        help="截面处调用方法向初相，单位 rad",
    )
    parser.add_argument("--earth-degree", type=int, default=DEFAULT_EARTH_DEGREE)
    parser.add_argument("--moon-degree", type=int, default=DEFAULT_MOON_DEGREE)
    parser.add_argument("--srp-area", type=float, default=DEFAULT_SRP_AREA)
    parser.add_argument("--srp-mass", type=float, default=DEFAULT_SRP_MASS)
    parser.add_argument("--srp-cr", type=float, default=DEFAULT_SRP_CR)
    parser.add_argument("--no-srp", action="store_true", help="关闭太阳光压")
    parser.add_argument("--rtol", type=float, default=DEFAULT_RTOL)
    parser.add_argument("--atol", type=float, default=DEFAULT_ATOL)
    parser.add_argument("--max-step", type=float, default=DEFAULT_MAX_STEP)
    parser.add_argument("--max-steps", type=int, default=DEFAULT_MAX_STEPS)
    parser.add_argument("--probe-km", type=float, default=DEFAULT_PROBE_KM)
    parser.add_argument("--quick", action="store_true", help="使用低成本冒烟配置")
    parser.add_argument("--json", action="store_true", help="把 JSON 打到标准输出")
    parser.add_argument("--output", default=None, help="Markdown 输出路径")
    parser.add_argument("--json-output", default=None, help="JSON 输出路径")
    args = parser.parse_args(argv)

    if args.quick:
        _apply_quick(args)
    try:
        epochs = _parse_epochs(args.epochs)
    except ValueError as error:
        parser.error(str(error))
    if args.periods < 1:
        parser.error("--periods 须为正")
    if args.earth_degree < 2 or args.moon_degree < 2:
        parser.error("--earth-degree 与 --moon-degree 须不小于 2，固体潮需要球谐场")
    if args.probe_km <= 0.0:
        parser.error("--probe-km 须为正")
    if args.max_step <= 0.0 or args.max_steps < 1:
        parser.error("--max-step 与 --max-steps 须为正")

    from e2m2e.algorithm.design.design_orbit import load_design_kernels
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family.orbits.walk import earth_moon_system
    from e2m2e.data.kernels.manager import SPICEManager

    started = time.perf_counter()
    spice = SPICEManager()
    load_design_kernels(spice)
    dynamics = CR3BPDynamics(earth_moon_system())
    print("构造拟 DRO 种子", file=sys.stderr, flush=True)
    seed = _build_seed(dynamics, args)
    print(
        f"种子周期 {seed.period_tu:.9f} TU，旋转数 {seed.rotation_number:.9f}",
        file=sys.stderr,
        flush=True,
    )
    results = [_run_epoch(spice, dynamics, seed, epoch, args) for epoch in epochs]
    config = {
        "epochs": epochs,
        "periods": int(args.periods),
        "grid": int(seed.grid),
        "amplitude": float(seed.amplitude),
        "section_phase_z": float(args.section_phase_z),
        "rotation_number": float(seed.rotation_number),
        "earth_degree": int(args.earth_degree),
        "moon_degree": int(args.moon_degree),
        "no_srp": bool(args.no_srp),
        "srp_area": float(args.srp_area),
        "srp_mass": float(args.srp_mass),
        "srp_cr": float(args.srp_cr),
        "rtol": float(args.rtol),
        "atol": float(args.atol),
        "max_step": float(args.max_step),
        "probe_km": float(args.probe_km),
        "quick": bool(args.quick),
        "total_elapsed_s": time.perf_counter() - started,
    }
    payload = _json_payload(results, config)
    text = _format_markdown(results, config)

    if args.output:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text + "\n", encoding="utf-8")
        json_path = Path(args.json_output) if args.json_output else output.with_suffix(".json")
        json_path.write_text(
            json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
        print(f"写入 {output} 与 {json_path}", file=sys.stderr)
    elif args.json:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
    else:
        print(text)
    if args.json_output and not args.output:
        Path(args.json_output).write_text(
            json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
    print(f"总耗时 {config['total_elapsed_s']:.1f} s", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
