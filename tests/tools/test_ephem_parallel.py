"""分块锚定多重打靶与并行映射的回归（#995）。

扫掠修正与并行映射不读内核。带内核的用例在 ±0.01 年的小窗口上核对并行结果与顺序
单次打靶一致，并核对进程数不影响结果。±60 年长弧不在默认 pytest 里。
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

import scripts.research.ephem_parallel as ephem_parallel  # noqa: E402
from scripts.research.ephem_dro_kernel import DAY_S, S46M_X0, TU, De430Ephemeris  # noqa: E402
from scripts.research.ephem_dro_reference import rotating_axes, to_rotating  # noqa: E402
from scripts.research.ephem_parallel import (  # noqa: E402
    CONTINUITY_TOLERANCE,
    MAX_BLOCK_STEPS,
    ShootingError,
    block_count,
    parallel_map,
    shoot_grid,
    sweep_correction,
)
from scripts.research.floquet_start import SymmetricWindow, propagate_symmetric_window  # noqa: E402

#: 小窗口：±0.01 年、步长 0.2 TU，每侧 4 步。
HALF_YEARS = 0.01
DT_TU = 0.2
N_STEPS = 4


def _square(value: int) -> int:
    """并行映射用的模块级函数。"""
    return value * value


@pytest.fixture(scope="module")
def sequential(kernel_path: str) -> SymmetricWindow:
    """小窗口上的顺序单次打靶结果。"""
    return propagate_symmetric_window(
        S46M_X0, half_years=HALF_YEARS, dt_tu=DT_TU, kernel_path=kernel_path
    )


@pytest.mark.aux
def test_parallel_map_matches_sequential() -> None:
    """并行映射与顺序执行的结果相同，顺序保持。"""
    tasks = [1, 2, 3, 4]

    assert parallel_map(_square, tasks, 2) == [1, 4, 9, 16]
    assert parallel_map(_square, tasks, 1) == [1, 4, 9, 16]


@pytest.mark.aux
def test_block_count_keeps_blocks_short_and_skips_short_windows() -> None:
    """每块不超过 2 步，每侧不足 200 步的窗口不分块。"""
    assert block_count(25199) == 12600
    assert block_count(200) == 100
    assert block_count(199) == 1
    assert block_count(20) == 1
    for n in (200, 1000, 25199):
        edges = np.linspace(0, n, block_count(n) + 1).round().astype(int)
        assert np.diff(edges).max() <= MAX_BLOCK_STEPS


@pytest.mark.theory
def test_sweep_correction_clears_defects_of_a_linear_flow() -> None:
    """线性流下一次扫掠把连续性缺陷清零，锚点不动。"""
    rng = np.random.default_rng(995)
    flow = np.eye(6) + 0.3 * rng.standard_normal((6, 6))
    shift = rng.standard_normal(6)
    starts = rng.standard_normal((5, 6))
    results = [(np.array([flow @ start + shift]), np.array([flow])) for start in starts[:4]]

    worst, updated = sweep_correction(results, starts)

    initial = [np.linalg.norm(flow @ starts[j] + shift - starts[j + 1]) for j in range(3)]
    assert worst == pytest.approx(max(initial))
    assert np.array_equal(updated[0], starts[0])
    remaining = [np.linalg.norm(flow @ updated[j] + shift - updated[j + 1]) for j in range(3)]
    assert max(remaining) < 1e-13


@pytest.mark.theory
def test_sweep_correction_reports_non_finite_defects() -> None:
    """缺陷为 NaN 时按无穷大报告，不会被当成 0 而误判为收敛。"""
    starts = np.zeros((3, 6))
    results = [
        (np.array([np.ones(6)]), np.array([np.eye(6)])),
        (np.array([np.full(6, np.nan)]), np.array([np.eye(6)])),
        (np.array([np.ones(6)]), np.array([np.eye(6)])),
    ]

    worst, updated = sweep_correction(results, starts)

    assert worst == np.inf
    assert np.isnan(updated[2]).all()


@pytest.mark.aux
def test_shoot_grid_rejects_invalid_blocks_batches_or_state() -> None:
    """块数多于网格步数、批数不为正或初值非有限时报错，不读内核。"""
    with pytest.raises(ValueError, match="时间块"):
        shoot_grid(S46M_X0, 2, DT_TU, "/nonexistent/de430.bsp", blocks=5, workers=2)
    with pytest.raises(ValueError, match="批数"):
        shoot_grid(S46M_X0, 4, DT_TU, "/nonexistent/de430.bsp", blocks=2, workers=2, batches=0)
    with pytest.raises(ValueError, match="有限"):
        shoot_grid(
            np.full(6, np.nan), 4, DT_TU, "/nonexistent/de430.bsp", blocks=2, workers=2, batches=1
        )


@pytest.mark.integrator
def test_parallel_shooting_matches_sequential(
    sequential: SymmetricWindow, kernel_path: str
) -> None:
    """分块打靶与顺序单次打靶一致：第一块逐位相同，状态与旋转系 STM 差在舍入量级。"""
    shot = shoot_grid(S46M_X0, N_STEPS, DT_TU, kernel_path, blocks=4, workers=2, batches=1)

    assert shot.passes >= 2
    assert shot.max_defect <= CONTINUITY_TOLERANCE
    k0 = sequential.k0
    assert np.array_equal(shot.states[k0 : k0 + 2], sequential.x[k0 : k0 + 2])
    assert np.max(np.abs(shot.states - sequential.x)) < 1e-12

    ephemeris = De430Ephemeris.from_file(kernel_path)
    moon = ephemeris.evaluate_double(sequential.t * TU)
    axes = rotating_axes(moon.positions[:, 0], moon.velocities[:, 0])
    rotated = to_rotating(shot.stms, axes, axes[k0])
    assert np.max(np.abs(rotated - sequential.phi_rot)) < 1e-10


@pytest.mark.integrator
def test_batches_give_the_same_result_as_one_batch(kernel_path: str) -> None:
    """分批推进与单批的结果一致，每批的锚点接上上一批的末块状态。"""
    n = 32
    half_years = n * DT_TU * TU / (365.25 * DAY_S)
    sequential = propagate_symmetric_window(
        S46M_X0, half_years=half_years, dt_tu=DT_TU, kernel_path=kernel_path
    )
    assert sequential.t.size == 2 * n + 1

    one = shoot_grid(S46M_X0, n, DT_TU, kernel_path, blocks=16, workers=2, batches=1)
    two = shoot_grid(S46M_X0, n, DT_TU, kernel_path, blocks=16, workers=2, batches=2)
    many = shoot_grid(S46M_X0, n, DT_TU, kernel_path, blocks=16, workers=2, batches=8)

    for shot in (one, two, many):
        assert shot.max_defect <= CONTINUITY_TOLERANCE
        assert np.max(np.abs(shot.states - sequential.x)) < 1e-12
    # 分批确实发生：每批至少记下一轮修正与一次重积分的缺陷，条数随批数增加。
    assert len(one.history) < len(two.history) < len(many.history)
    # 分批改变锚点接续的位置，结果在连续性缺陷的量级内一致。状态差取判据的 5 倍，
    # STM 的差再乘上 STM 的最大元素，因为块首状态的差按 STM 传播。
    scale = 5 * CONTINUITY_TOLERANCE
    assert np.max(np.abs(one.states - two.states)) < scale
    assert np.max(np.abs(one.states - many.states)) < scale
    assert np.max(np.abs(one.stms - two.stms)) < scale * np.max(np.abs(one.stms))


@pytest.mark.integrator
def test_newton_raises_when_the_passes_run_out(kernel_path: str, monkeypatch) -> None:
    """修正轮数用尽仍超过判据时抛 ShootingError，不返回不连续的网格。"""
    monkeypatch.setattr(ephem_parallel, "MAX_PASSES", 1)

    with pytest.raises(ShootingError, match="连续性缺陷"):
        shoot_grid(S46M_X0, N_STEPS, DT_TU, kernel_path, blocks=4, workers=2, batches=1)


@pytest.mark.integrator
def test_newton_checks_the_defect_after_reintegration(kernel_path: str, monkeypatch) -> None:
    """重积分把缺陷抬高到判据以上时抛 ShootingError，不带着超容差的结果返回。"""
    real_integrate = ephem_parallel._integrate_batch
    real_defects = ephem_parallel._batch_defects
    converged = {"flag": False}

    def defects(*args, **kwargs):
        worst, corrections = real_defects(*args, **kwargs)
        converged["flag"] = worst <= ephem_parallel.CONTINUITY_TOLERANCE
        return worst, corrections

    def integrate(*args, **kwargs):
        batch = real_integrate(*args, **kwargs)
        if converged["flag"]:
            converged["flag"] = False
            key = min(key for key in batch if key[0] == 1)
            states, stms = batch[key]
            states = states.copy()
            states[-1] += 1e-6
            batch[key] = (states, stms)
        return batch

    monkeypatch.setattr(ephem_parallel, "_batch_defects", defects)
    monkeypatch.setattr(ephem_parallel, "_integrate_batch", integrate)

    with pytest.raises(ShootingError, match="重积分"):
        shoot_grid(S46M_X0, N_STEPS, DT_TU, kernel_path, blocks=4, workers=2, batches=1)


@pytest.mark.integrator
def test_propagate_symmetric_window_runs_the_block_branch(
    sequential: SymmetricWindow, kernel_path: str
) -> None:
    """指定块数与进程数时走分块打靶，结果与顺序单次打靶一致，摘要记录实际设置。"""
    parallel = propagate_symmetric_window(
        S46M_X0, half_years=HALF_YEARS, dt_tu=DT_TU, kernel_path=kernel_path, processes=2, blocks=4
    )

    assert sequential.blocks == 1
    assert sequential.processes == 1
    assert parallel.blocks == 4
    assert parallel.processes == 2
    assert parallel.passes >= 2
    assert parallel.continuity_defect <= CONTINUITY_TOLERANCE
    assert np.max(np.abs(parallel.x - sequential.x)) < 1e-12
    assert np.max(np.abs(parallel.phi_rot - sequential.phi_rot)) < 1e-10


@pytest.mark.integrator
def test_worker_count_does_not_change_the_result(kernel_path: str) -> None:
    """同一分块下进程数只影响调度，网格状态与 STM 逐元素相等。"""
    one = shoot_grid(S46M_X0, N_STEPS, DT_TU, kernel_path, blocks=2, workers=1, batches=1)
    two = shoot_grid(S46M_X0, N_STEPS, DT_TU, kernel_path, blocks=2, workers=2, batches=1)

    assert np.array_equal(one.states, two.states)
    assert np.array_equal(one.stms, two.stms)
    assert one.max_defect == two.max_defect
