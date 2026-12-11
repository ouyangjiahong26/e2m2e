"""研究脚本的多进程并行（#995）。

分块锚定多重打靶把长窗口的传播拆成时间块，各块在独立进程里用 #990 的
``BatchIntegrator`` 逐格积分，块间的连续性缺陷用块末 STM 做锚定牛顿修正。
锚点是零时刻的初值，第一块不修正，所以窗口中心与顺序单次打靶逐位一致。

块首状态的初值由一个较粗的种子积分器串行给出。种子只提供牛顿迭代的起点，
不进入输出。轨道在星历模型里不稳定，误差在 ±60 年窗口上放大约 1e6，种子在远端
偏出约 1e-4 LU，所以不能把窗口切开各自积分后直接拼接，必须把连续性缺陷修正到
舍入量级。修正量在远端最大，块内流映射的非线性随块长增长，块太长时牛顿迭代发散，
所以每块只放几步。缺陷或修正量出现非有限值时按未收敛处理，不会当成已经收敛。

种子链必须串行执行，总耗时主要由它决定。块按批推进，上一批的细网格修正与下一段的种子链并行执行。
模块另提供 ``parallel_map``，把彼此独立的计算（多路 NAFF）分到多个进程。
进程池用 spawn 上下文，工作进程自己打开内核，不依赖父进程的内存状态。调用方的
脚本要把入口放在 ``if __name__ == "__main__":`` 下。
"""

from __future__ import annotations

import multiprocessing as mp
import os
import sys
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_dro_kernel import (  # noqa: E402
    EXTERNAL_MU,
    MU_EARTH,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
)

__all__ = [
    "BATCHES",
    "CONTINUITY_TOLERANCE",
    "MAX_BLOCK_STEPS",
    "MAX_PASSES",
    "MIN_PARALLEL_STEPS",
    "SEED_MACRO_DAYS",
    "SEED_SEQUENCE",
    "ShootingError",
    "ShootingResult",
    "block_count",
    "integrate_steps",
    "parallel_map",
    "shoot_grid",
    "sweep_correction",
]

#: 一个时间块的最大步数。块长决定两件事。种子链每块一次调用，块越短种子积分器的
#: 宏步长越短、远端误差越小。块内流映射的二阶项也随块长增长。±60 年窗口上 131 步的块
#: 发散，13 步收敛极慢，2 步两三轮收敛。
MAX_BLOCK_STEPS = 2
#: 每个方向分几批做细网格修正。批次让上一批的修正与下一段种子链并行。批内的修正量按
#: 块末 STM 向外扫掠，不稳定方向上的缺陷在批内被放大，批越长放大越多。±60 年窗口上
#: 4 批时批内放大约 60 倍，种子误差 1e-4 LU 就让迭代在 1e-6 量级振荡。32 批时批内
#: 放大约 1.7 倍，两三轮收敛。
BATCHES = 32
#: 每侧网格步数达到这个值才分块并行。短窗口的顺序传播只需几秒，进程启动的开销更大。
MIN_PARALLEL_STEPS = 200
#: 种子积分器的宏步长，天。
SEED_MACRO_DAYS = 1.0
#: 种子积分器的子步序列，12 阶。
SEED_SEQUENCE = (2, 4, 6, 8, 10, 12)
#: 连续性缺陷的收敛判据，6 维状态的 2 范数，单位 LU 与 LU/TU 混合。
CONTINUITY_TOLERANCE = 1e-12
#: 牛顿修正的最大轮数。
MAX_PASSES = 8


class ShootingError(RuntimeError):
    """打靶没有收敛，或传播结果含非有限值。"""


@dataclass(frozen=True, eq=False)
class ShootingResult:
    """分块锚定多重打靶的结果。

    Attributes:
        states: 网格上的状态，形状 ``(2n+1, 6)``，下标 0 是 ``-n*dt``。
        stms: 相对零时刻的 STM，形状 ``(2n+1, 6, 6)``。
        blocks: 每个方向的时间块数。
        workers: 进程池大小。
        passes: 各批牛顿修正轮数的最大值。
        max_defect: 收敛后块间连续性缺陷的最大 2 范数。
        history: 各批每轮修正前的最大缺陷，按批依次排列。
    """

    states: np.ndarray
    stms: np.ndarray
    blocks: int
    workers: int
    passes: int
    max_defect: float
    history: tuple[float, ...]


def block_count(n: int) -> int:
    """每个方向的时间块数：每块不超过 :data:`MAX_BLOCK_STEPS` 步，网格太短时不分块。"""
    if n < MIN_PARALLEL_STEPS:
        return 1
    return -(-n // MAX_BLOCK_STEPS)


def parallel_map(function: Callable[[Any], Any], tasks: Sequence[Any], workers: int) -> list[Any]:
    """对彼此独立的任务做映射，进程数大于一时用 spawn 进程池，否则顺序执行。

    Args:
        function: 模块级函数，接收一个可序列化参数。
        tasks: 任务参数。
        workers: 进程数上限。

    Returns:
        与 ``tasks`` 同序的结果。
    """
    if workers <= 1 or len(tasks) <= 1:
        return [function(task) for task in tasks]
    context = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks)), mp_context=context) as pool:
        return list(pool.map(function, tasks))


_WORKER_INTEGRATORS: dict[str, tuple[BatchIntegrator, BatchIntegrator]] = {}


def _worker_integrators(kernel_path: str) -> tuple[BatchIntegrator, BatchIntegrator]:
    """工作进程内的积分器缓存，每个进程只打开一次内核。"""
    if kernel_path not in _WORKER_INTEGRATORS:
        ephemeris = De430Ephemeris.from_file(kernel_path)
        force = PointMassForceModel(MU_EARTH, EXTERNAL_MU)
        _WORKER_INTEGRATORS[kernel_path] = (
            BatchIntegrator(force, ephemeris),
            BatchIntegrator(force, ephemeris, macro_days=SEED_MACRO_DAYS, sequence=SEED_SEQUENCE),
        )
    return _WORKER_INTEGRATORS[kernel_path]


def integrate_steps(
    integrator: BatchIntegrator,
    x_start: np.ndarray,
    side: int,
    first: int,
    steps: int,
    dt_tu: float,
) -> tuple[np.ndarray, np.ndarray]:
    """从 ``side * first * dt`` 时刻的状态出发逐格积分 ``steps`` 步。

    返回各格状态与相对起点的 STM。积分器每步从单位阵起算，STM 是各步 STM 的连乘。
    分块锚定多重打靶的块与顺序单次打靶都由这个函数积分，两种情形的积分调用逐位相同。

    Args:
        integrator: 批量积分器。
        x_start: 起点状态，形状 ``(6,)``。
        side: 时间方向，1 为前向，-1 为后向。
        first: 起点在网格上的步号。
        steps: 积分步数。
        dt_tu: 网格步长，TU。

    Returns:
        形状 ``(steps + 1, 6)`` 的状态与形状 ``(steps + 1, 6, 6)`` 的 STM。
    """
    states = np.empty((steps + 1, 6))
    stms = np.empty((steps + 1, 6, 6))
    states[0] = x_start
    stms[0] = np.eye(6)
    for i in range(1, steps + 1):
        state, step_stm = integrator.integrate(
            states[i - 1], side * (first + i - 1) * dt_tu, side * (first + i) * dt_tu, with_stm=True
        )
        assert step_stm is not None
        states[i] = state[0]
        stms[i] = step_stm[0] @ stms[i - 1]
    return states, stms


def _fine_block(
    task: tuple[str, int, int, int, float, np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    """细网格块：从块首状态出发逐格积分，返回各格状态与相对块首的 STM。

    与顺序单次打靶调用同一个 :func:`integrate_steps`，所以第一块（从初值出发）与顺序
    结果逐位一致。
    """
    kernel_path, side, first, steps, dt_tu, x_start = task
    integrator, _ = _worker_integrators(kernel_path)
    return integrate_steps(integrator, x_start, side, first, steps, dt_tu)


def _seed_chain(task: tuple[str, int, np.ndarray, float, np.ndarray]) -> np.ndarray:
    """种子链：从块首状态出发，用种子积分器逐块推进，返回各块首状态。"""
    kernel_path, side, edges, dt_tu, x_start = task
    _, seed = _worker_integrators(kernel_path)
    starts = np.empty((edges.size, 6))
    starts[0] = x_start
    for j in range(edges.size - 1):
        state, _ = seed.integrate(starts[j], side * edges[j] * dt_tu, side * edges[j + 1] * dt_tu)
        starts[j + 1] = state[0]
    return starts


def _defect_norm(defect: np.ndarray) -> float:
    """连续性缺陷的 2 范数，非有限值记为无穷大。

    内建的 ``max`` 遇到 NaN 会返回另一个操作数，非有限缺陷会被当成 0 而误判为收敛。
    """
    value = float(np.linalg.norm(defect))
    return value if np.isfinite(value) else np.inf


def sweep_correction(
    results: Sequence[tuple[np.ndarray, np.ndarray]], starts: np.ndarray
) -> tuple[float, np.ndarray]:
    """一轮锚定牛顿修正：返回修正前的最大缺陷与修正后的各块首状态。

    块按离锚点由近到远编号，锚点不修正。修正量按 ``delta[j+1] = H[j] delta[j] + d[j]``
    向外扫掠，``H[j]`` 是块末相对块首的 STM，``d[j]`` 是块末状态与下一块首状态之差。
    块数是 ``len(results)``，``starts`` 含各块首状态。

    Args:
        results: 各块的状态与 STM。
        starts: 各块首状态，形状 ``(blocks + 1, 6)``。

    Returns:
        修正前的最大缺陷与修正后的块首状态。
    """
    blocks = len(results)
    updated = starts.copy()
    delta = np.zeros(6)
    worst = 0.0
    for j in range(blocks - 1):
        states, stms = results[j]
        defect = states[-1] - starts[j + 1]
        worst = max(worst, _defect_norm(defect))
        delta = stms[-1] @ delta + defect
        updated[j + 1] = starts[j + 1] + delta
    return worst, updated


def _integrate_batch(
    pool: ProcessPoolExecutor,
    path: str,
    sides: tuple[int, int],
    edges: np.ndarray,
    lo: int,
    hi: int,
    starts: dict[int, np.ndarray],
    dt_tu: float,
) -> dict[tuple[int, int], tuple[np.ndarray, np.ndarray]]:
    """并行积分一批块，返回各块的状态与 STM。"""
    futures = {
        (side, j): pool.submit(
            _fine_block,
            (path, side, int(edges[j]), int(edges[j + 1] - edges[j]), dt_tu, starts[side][j]),
        )
        for side in sides
        for j in range(lo, hi)
    }
    return {key: future.result() for key, future in futures.items()}


def _batch_defects(
    batch: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]],
    sides: tuple[int, int],
    lo: int,
    hi: int,
    starts: dict[int, np.ndarray],
) -> tuple[float, dict[int, np.ndarray]]:
    """一批块的最大连续性缺陷与修正后的块首状态。"""
    worst = 0.0
    corrections = {}
    for side in sides:
        side_worst, side_starts = sweep_correction(
            [batch[(side, j)] for j in range(lo, hi)], starts[side][lo : hi + 1]
        )
        worst = max(worst, side_worst)
        corrections[side] = side_starts
    return worst, corrections


def _newton_batch(
    pool: ProcessPoolExecutor,
    path: str,
    sides: tuple[int, int],
    edges: np.ndarray,
    lo: int,
    hi: int,
    starts: dict[int, np.ndarray],
    dt_tu: float,
    results: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]],
    history: list[float],
    tolerance: float = CONTINUITY_TOLERANCE,
) -> tuple[float, int]:
    """一批块的细网格牛顿修正，锚点是本批首块的状态。

    每轮并行积分本批各块，用 :func:`sweep_correction` 修正块间缺陷，直到最大缺陷
    不超过 ``tolerance``（缺省 :data:`CONTINUITY_TOLERANCE`）。收敛后再应用一次修正
    并重新积分，输出的块与修正后的块首状态对应，重积分后的缺陷同样要满足判据。
    本批末块的状态写回 ``starts``，作为下一批的锚点。

    Returns:
        收敛后的最大缺陷与本批的修正轮数。

    Raises:
        ShootingError: 本批缺陷在 :data:`MAX_PASSES` 轮修正后仍超过判据，或重积分后的
            缺陷超过判据。
    """
    passes = 0
    for _ in range(MAX_PASSES):
        batch = _integrate_batch(pool, path, sides, edges, lo, hi, starts, dt_tu)
        worst, corrections = _batch_defects(batch, sides, lo, hi, starts)
        history.append(worst)
        passes += 1
        if worst <= tolerance:
            if hi - lo > 1:
                for side in sides:
                    starts[side][lo + 1 : hi + 1] = corrections[side][1:]
                batch = _integrate_batch(pool, path, sides, edges, lo, hi, starts, dt_tu)
                worst, _ = _batch_defects(batch, sides, lo, hi, starts)
                history.append(worst)
                passes += 1
                if worst > tolerance:
                    raise ShootingError(
                        f"第 {lo} 到 {hi} 块在重积分后的连续性缺陷为 {worst:.3e}，"
                        f"超过 {tolerance:g}。"
                    )
            results.update(batch)
            for side in sides:
                starts[side][hi] = batch[(side, hi - 1)][0][-1]
            return worst, passes
        for side in sides:
            starts[side][lo + 1 : hi + 1] = corrections[side][1:]
    history_text = " ".join(f"{value:.2e}" for value in history[-passes:])
    raise ShootingError(
        f"第 {lo} 到 {hi} 块的连续性缺陷在 {MAX_PASSES} 轮修正后仍为 {worst:.3e}，"
        f"超过 {tolerance:g}。各轮缺陷：{history_text}"
    )


def shoot_grid(
    x0: np.ndarray,
    n: int,
    dt_tu: float,
    kernel_path: str | os.PathLike[str],
    *,
    blocks: int,
    workers: int,
    batches: int = BATCHES,
    tolerance: float = CONTINUITY_TOLERANCE,
) -> ShootingResult:
    """在 ``t_k = k*dt``（k 从 -n 到 n）的网格上做分块锚定多重打靶。

    前向与后向各分成 ``blocks`` 个时间块，同时推进。块首状态的初值由种子积分器
    逐批给出，上一批的细网格修正与下一段种子链并行。每批用
    :func:`_newton_batch` 把连续性缺陷修正到 ``tolerance`` 以下。

    Args:
        x0: 零时刻的初值，形状 ``(6,)``，各分量有限。
        n: 每个方向的网格步数。
        dt_tu: 网格步长，TU。
        kernel_path: DE430 内核路径。
        blocks: 每个方向的时间块数。
        workers: 进程池大小。
        batches: 每个方向分几批，缺省 :data:`BATCHES`。
        tolerance: 块间连续性缺陷的判据，缺省 :data:`CONTINUITY_TOLERANCE`。

    Returns:
        网格上的状态、相对零时刻的 STM 与收敛诊断。

    Raises:
        ShootingError: 某一批的连续性缺陷在 :data:`MAX_PASSES` 轮修正后仍超过判据。
    """
    path = str(kernel_path)
    x0 = np.asarray(x0, dtype=float)
    if not np.isfinite(x0).all():
        raise ValueError("初值必须有限。")
    edges = np.linspace(0, n, blocks + 1).round().astype(int)
    if blocks < 2 or np.any(np.diff(edges) < 1):
        raise ValueError(f"{blocks} 个时间块无法覆盖每侧 {n} 步网格。")
    if batches < 1:
        raise ValueError("批数必须为正。")
    sides = (1, -1)
    # 每批至少两块，批数不超过块数的一半。
    bounds = np.linspace(0, blocks, min(batches, max(1, blocks // 2)) + 1).round().astype(int)
    starts = {side: np.empty((blocks + 1, 6)) for side in sides}
    for side in sides:
        starts[side][0] = x0
    results: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]] = {}
    history: list[float] = []
    max_defect = 0.0
    passes = 0
    context = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=context) as pool:
        seed_state = {side: x0 for side in sides}
        previous: tuple[int, int] | None = None
        for lo, hi in zip(bounds[:-1], bounds[1:], strict=True):
            lo, hi = int(lo), int(hi)
            seed_futures = {
                side: pool.submit(
                    _seed_chain, (path, side, edges[lo : hi + 1], dt_tu, seed_state[side])
                )
                for side in sides
            }
            if previous is not None:
                defect, batch_passes = _newton_batch(
                    pool,
                    path,
                    sides,
                    edges,
                    *previous,
                    starts,
                    dt_tu,
                    results,
                    history,
                    tolerance,
                )
                max_defect, passes = max(max_defect, defect), max(passes, batch_passes)
            for side, future in seed_futures.items():
                seed_starts = future.result()
                starts[side][lo + 1 : hi + 1] = seed_starts[1:]
                seed_state[side] = seed_starts[-1]
            previous = (lo, hi)
        assert previous is not None
        defect, batch_passes = _newton_batch(
            pool, path, sides, edges, *previous, starts, dt_tu, results, history
        )
        max_defect, passes = max(max_defect, defect), max(passes, batch_passes)

    states = np.empty((2 * n + 1, 6))
    stms = np.empty((2 * n + 1, 6, 6))
    for side in sides:
        side_states = np.empty((n + 1, 6))
        side_stms = np.empty((n + 1, 6, 6))
        chain = np.eye(6)
        for j in range(blocks):
            block_states, block_stms = results[(side, j)]
            lo, hi = int(edges[j]), int(edges[j + 1])
            stop = hi + 1 if j + 1 == blocks else hi
            side_states[lo:stop] = block_states[: stop - lo]
            side_stms[lo:stop] = block_stms[: stop - lo] @ chain
            chain = block_stms[-1] @ chain
        if side > 0:
            states[n:] = side_states
            stms[n:] = side_stms
        else:
            states[: n + 1] = side_states[::-1]
            stms[: n + 1] = side_stms[::-1]
    return ShootingResult(
        states=states,
        stms=stms,
        blocks=blocks,
        workers=workers,
        passes=passes,
        max_defect=max_defect,
        history=tuple(history),
    )
