"""并行网格搜索的工作单元失败记录约定。

工作单元抛异常时不得静默丢弃该出发点的结果：除扩展缺失上抛外，其余异常
产出一条 ``FAILED`` 候选，携带出发索引与异常类型（ADR 0020 决策 1）。
"""

from __future__ import annotations

from concurrent.futures import Future

import numpy as np
import pytest

from e2m2e.algorithm.dynamics import CR3BPDynamics, CR3BPSystem
from e2m2e.algorithm.transfer import TransferSearch, search_parallel
from e2m2e.data.constants import Datum
from e2m2e.data.types.orbit import Orbit
from e2m2e.exceptions import RustExtensionUnavailableError
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.orchestration

MU = Datum.DE421.mu


@pytest.fixture
def searcher() -> TransferSearch:
    system = CR3BPSystem(mu=MU, primary="earth", secondary="moon")
    dynamics = CR3BPDynamics(system)
    dynamics.integrator = "DOP853"
    dynamics.rtol = dynamics.atol = 1e-9
    dynamics.max_step = 0.05
    s = TransferSearch(dynamics)
    s.alpha_min = 0.9
    s.alpha_max = 1.1
    s.n_alpha = 3
    s.n_departure = 2
    s.max_transfer_time = 0.5
    s.intersection_threshold = 1e-3
    s.min_distance_threshold = 0.05
    s.collision_earth_radius = 5e-4
    s.collision_moon_radius = 3e-4
    s.integration_dt = 0.02
    return s


@pytest.fixture
def departure_samples() -> tuple[np.ndarray, np.ndarray]:
    times = np.array([0.0, 0.1])
    states = np.tile(np.array([0.9, 0.0, 0.0, 0.0, 0.05, 0.0]), (2, 1))
    return states, times


@pytest.fixture
def arrival_orbit() -> Orbit:
    t = np.linspace(0.0, 6.28, 20)
    states = np.zeros((20, 6))
    states[:, 0] = 0.7 + 0.12 * np.cos(t)
    states[:, 1] = 0.12 * np.sin(t)
    states[:, 3] = -0.12 * np.sin(t)
    states[:, 4] = 0.12 * np.cos(t)
    return Orbit(states, t)


def test_threads_record_failed_departure(
    searcher, departure_samples, arrival_orbit, monkeypatch: pytest.MonkeyPatch
) -> None:
    """线程后端的工作单元异常变成 FAILED 候选，而不是消失。"""
    states, times = departure_samples

    def _boom(*args, **kwargs):
        raise TypeError("simulated worker crash")

    monkeypatch.setattr(searcher, "_search_single_departure", _boom)

    results = search_parallel.grid_search_parallel_threads(
        searcher, states, times, arrival_orbit, "DEP", "ARR", False, 2
    )

    assert len(results) == len(states)
    by_index = {candidate.departure_time_index: candidate for candidate in results}
    assert set(by_index) == set(range(len(states)))
    for idx, candidate in by_index.items():
        assert candidate.status is ConvergenceState.FAILED
        assert candidate.cause is FailureCause.BACKEND_FAILURE
        assert str(idx) in candidate.message
        assert "TypeError" in candidate.message
        assert candidate.departure_time_index == idx
        assert candidate.departure_orbit_name == "DEP"
        assert candidate.arrival_orbit_name == "ARR"


def test_threads_propagate_extension_unavailable(
    searcher, departure_samples, arrival_orbit, monkeypatch: pytest.MonkeyPatch
) -> None:
    """线程后端不把扩展缺失折成候选。"""
    states, times = departure_samples

    def _boom(*args, **kwargs):
        raise RustExtensionUnavailableError("请先构建：make dev")

    monkeypatch.setattr(searcher, "_search_single_departure", _boom)

    with pytest.raises(RustExtensionUnavailableError, match="make dev"):
        search_parallel.grid_search_parallel_threads(
            searcher, states, times, arrival_orbit, "DEP", "ARR", False, 2
        )


class _FakeExecutor:
    """替代 ``ProcessPoolExecutor``：每个任务立即以给定异常结束。"""

    def __init__(self, exc: BaseException) -> None:
        self._exc = exc

    def __enter__(self) -> _FakeExecutor:
        return self

    def __exit__(self, *args) -> bool:
        return False

    def submit(self, fn, packed):
        future: Future = Future()
        future.set_exception(self._exc)
        return future


def test_processes_record_failed_departure(
    searcher, departure_samples, arrival_orbit, monkeypatch: pytest.MonkeyPatch
) -> None:
    """进程后端的工作单元异常变成 FAILED 候选。"""
    states, times = departure_samples
    exc = TypeError("simulated worker crash")
    monkeypatch.setattr(
        search_parallel, "ProcessPoolExecutor", lambda *args, **kwargs: _FakeExecutor(exc)
    )

    results = search_parallel.grid_search_parallel_processes(
        searcher, states, times, arrival_orbit, "DEP", "ARR", False, 2
    )

    assert len(results) == len(states)
    by_index = {candidate.departure_time_index: candidate for candidate in results}
    assert set(by_index) == set(range(len(states)))
    for idx, candidate in by_index.items():
        assert candidate.status is ConvergenceState.FAILED
        assert candidate.cause is FailureCause.BACKEND_FAILURE
        assert str(idx) in candidate.message
        assert "TypeError" in candidate.message


def test_processes_propagate_extension_unavailable(
    searcher, departure_samples, arrival_orbit, monkeypatch: pytest.MonkeyPatch
) -> None:
    """进程后端不把扩展缺失折成候选。"""
    states, times = departure_samples
    exc = RustExtensionUnavailableError("请先构建：make dev")
    monkeypatch.setattr(
        search_parallel, "ProcessPoolExecutor", lambda *args, **kwargs: _FakeExecutor(exc)
    )

    with pytest.raises(RustExtensionUnavailableError, match="make dev"):
        search_parallel.grid_search_parallel_processes(
            searcher, states, times, arrival_orbit, "DEP", "ARR", False, 2
        )


def _search_single(searcher, departure_samples, arrival_orbit):
    states, times = departure_samples
    return search_parallel.search_single_departure(
        searcher,
        departure_state=states[0],
        departure_time=float(times[0]),
        arrival_orbit=arrival_orbit,
        verbose=False,
    )


def test_single_departure_records_expected_integration_failure(
    searcher, departure_samples, arrival_orbit, monkeypatch: pytest.MonkeyPatch
) -> None:
    """预期积分失败按每个 alpha 登记一条 FAILED 候选。"""

    def _boom(*args, **kwargs):
        raise RuntimeError("step size collapsed")

    monkeypatch.setattr(searcher, "_forward_integrate", _boom)

    results = _search_single(searcher, departure_samples, arrival_orbit)

    assert len(results) == int(searcher.n_alpha)
    assert all(r.status is ConvergenceState.FAILED for r in results)
    assert all(r.cause is FailureCause.INTEGRATION_FAILED for r in results)


def test_single_departure_propagates_programming_error(
    searcher, departure_samples, arrival_orbit, monkeypatch: pytest.MonkeyPatch
) -> None:
    """积分调用的编程错误上抛，不被当成积分失败。"""

    def _boom(*args, **kwargs):
        raise TypeError("simulated programming error")

    monkeypatch.setattr(searcher, "_forward_integrate", _boom)

    with pytest.raises(TypeError, match="simulated programming error"):
        _search_single(searcher, departure_samples, arrival_orbit)


def test_single_departure_propagates_extension_unavailable(
    searcher, departure_samples, arrival_orbit, monkeypatch: pytest.MonkeyPatch
) -> None:
    """扩展缺失上抛，不被当成积分失败。"""

    def _boom(*args, **kwargs):
        raise RustExtensionUnavailableError("请先构建：make dev")

    monkeypatch.setattr(searcher, "_forward_integrate", _boom)

    with pytest.raises(RustExtensionUnavailableError, match="make dev"):
        _search_single(searcher, departure_samples, arrival_orbit)


def test_optimize_refuses_search_with_only_failed_departures(
    searcher, departure_samples, arrival_orbit
) -> None:
    """全部出发点失败的搜索不能当作“没有可行解”继续优化。"""
    from e2m2e.algorithm.results import TransferCandidateResult

    searcher._departure_orbit = arrival_orbit
    searcher._arrival_orbit = arrival_orbit
    searcher._search_results = [
        TransferCandidateResult(
            status=ConvergenceState.FAILED,
            cause=FailureCause.BACKEND_FAILURE,
            message="出发点 0 处理失败（TypeError）：boom",
            departure_state=np.zeros(6),
            departure_time=0.0,
        )
    ]

    with pytest.raises(ValueError, match="全部出发点处理失败"):
        searcher.optimize()


def test_optimize_accepts_expected_integration_failures(
    searcher, arrival_orbit, monkeypatch: pytest.MonkeyPatch
) -> None:
    """逐 alpha 积分失败属预期搜索结果，仍提供出发状态作为初猜。"""
    import e2m2e.algorithm.transfer.transfer_search as ts
    from e2m2e.algorithm.results import TransferCandidateResult

    captured: dict[str, np.ndarray] = {}

    class _FakeOptimizer:
        def __init__(self, **kwargs):
            captured["departure_state"] = kwargs["departure_state"]

        def optimize(self, **kwargs):
            return "optimized"

    monkeypatch.setattr(ts, "DROTRONLPOptimizer", _FakeOptimizer)
    searcher._departure_orbit = arrival_orbit
    searcher._arrival_orbit = arrival_orbit
    departure_state = np.array([0.9, 0.0, 0.0, 0.0, 0.05, 0.0])
    searcher._search_results = [
        TransferCandidateResult(
            status=ConvergenceState.FAILED,
            cause=FailureCause.INTEGRATION_FAILED,
            message="转移轨迹积分失败",
            departure_state=departure_state,
            departure_time=0.0,
        )
    ]

    assert searcher.optimize() == "optimized"
    np.testing.assert_array_equal(captured["departure_state"], departure_state)
