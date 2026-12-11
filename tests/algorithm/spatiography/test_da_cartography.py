"""DA 制图路径的行为测试（issue #788）。

覆盖三类事实：叶子元数据与面积覆盖、点查询与叶内 MEGNO 求值、参数与域外
查询的错误路径。短窗小网格只做筛选级验证，长时对照实验归 scripts/。
"""

from __future__ import annotations

import math

import pytest
from kernel_helpers import requires_native_symbols

from e2m2e.algorithm.spatiography.da_cartography import DaMapResult, da_dynamical_map
from e2m2e.algorithm.spatiography.fate import FATE_CLASSES
from e2m2e.status import ConvergenceState

pytestmark = [
    pytest.mark.theory,
    requires_native_symbols(
        "da_ads_split",
        "da_init_py",
        "propagate_geocentric_fate_da_with_initial_py",
        "evaluate_geocentric_fate_da_at_py",
        "geocentric_fate_criteria_py",
    ),
]


@pytest.fixture(scope="module")
def small_map() -> DaMapResult:
    """secular_cislunar 区短窗小网格：2×2 基础格，边界格与内部格都能出现。"""
    return da_dynamical_map(
        "secular_cislunar",
        n_a=2,
        n_e=2,
        e_max=0.2,
        span_years=0.005,
        tolerance=1e-2,
        max_splits_per_var=2,
        max_leaves=8,
        order=2,
        step_seconds=1800.0,
        t_eval_points=5,
    )


def test_leaf_metadata_and_area_coverage(small_map):
    """叶子带宿命、深度、判据状态与 MEGNO 包围，且逐格拼满基础格。"""
    assert isinstance(small_map, DaMapResult)
    assert small_map.cells == 4
    assert small_map.status is ConvergenceState.CONVERGED
    assert small_map.leaves

    for leaf in small_map.leaves:
        assert leaf.error is None, leaf.error
        assert leaf.fate in FATE_CLASSES
        assert leaf.depth[0] >= 0 and leaf.depth[1] >= 0
        assert leaf.a_half_width > 0.0 and leaf.e_half_width > 0.0
        assert all(status in ("met", "unmet", "mixed") for status in leaf.criteria)
        assert leaf.met == (not leaf.unmet_targets)

    for i in range(2):
        for j in range(2):
            leaves = small_map.leaves_of((i, j))
            area = sum(4.0 * leaf.a_half_width * leaf.e_half_width for leaf in leaves)
            expect = (small_map.a_over_a_moon[i + 1] - small_map.a_over_a_moon[i]) * (
                small_map.e_grid[j + 1] - small_map.e_grid[j]
            )
            assert area == pytest.approx(expect, rel=1e-12)


def test_reentry_short_circuit_point_queries_match_point_grid():
    """再入边界格：mixed 叶与包围可读，短路点查询与点网格按同一套定义判定。

    用 e_max=0.9 的高偏心率缘触发再入判据跨零与短路两个分支，断言
    mixed_fate 与 criteria 的 mixed 标注同时出现，MEGNO 包围包含格心值，
    未达标下标落在声明的布局内。
    """
    result = da_dynamical_map(
        "secular_cislunar",
        n_a=2,
        n_e=2,
        e_max=0.9,
        span_years=0.005,
        tolerance=1e-2,
        max_splits_per_var=1,
        max_leaves=2,
        order=2,
        step_seconds=1800.0,
        t_eval_points=3,
    )
    # 高偏心率缘的再入判据在部分叶内跨零，mixed 标注与包围是本路径
    # 声称要给出的不可信区域输出。
    mixed_leaves = [leaf for leaf in result.leaves if leaf.mixed_fate]
    assert mixed_leaves
    for leaf in mixed_leaves:
        assert "mixed" in leaf.criteria
    for leaf in result.leaves:
        if math.isfinite(leaf.ybar) and leaf.error is None:
            assert leaf.ybar_bounds[0] <= leaf.ybar <= leaf.ybar_bounds[1]
        if not leaf.met:
            assert leaf.unmet_targets
            # 布局：前 n_times 个是 MEGNO 均值，其后每时刻三个判据。
            n_times = len(result.t_eval_seconds)
            for index in leaf.unmet_targets:
                if index >= n_times:
                    k, c = divmod(index - n_times, 3)
                    assert 0 <= k < n_times and c in (0, 1, 2)
    # secular_cislunar 区下缘 a approx 0.135 a_moon、e approx 0.9：近点约 5 176 km，低于地表。
    a_ratio = float(result.a_over_a_moon[0])
    e_ratio = float(result.e_grid[-1])
    assert a_ratio * result.moon_a_km * (1.0 - e_ratio) < result.earth_radius_km
    assert math.isnan(result.ybar_at(a_ratio, e_ratio))
    assert result.fate_pointwise_at(a_ratio, e_ratio) == "earth_reentry"


def test_absolute_tolerance_kind_splits_differently():
    """绝对容差可用，叶达标标记与下标互补，松紧容差的分裂不同。"""
    kwargs = dict(
        n_a=1,
        n_e=1,
        e_max=0.2,
        span_years=0.005,
        max_splits_per_var=2,
        max_leaves=8,
        order=2,
        step_seconds=1800.0,
        t_eval_points=5,
    )
    loose = da_dynamical_map(
        "secular_cislunar", tolerance=1.0e6, tolerance_kind="absolute", **kwargs
    )
    tight = da_dynamical_map(
        "secular_cislunar", tolerance=1e-3, tolerance_kind="absolute", **kwargs
    )

    assert loose.tolerance_kind == "absolute" and tight.tolerance_kind == "absolute"
    for result in (loose, tight):
        assert result.leaves
        for leaf in result.leaves:
            assert leaf.met == (not leaf.unmet_targets)
    # 1e6 km 的绝对容差宽于一切判据宽度，不再分裂。1e-3 km 远紧于
    # 判据函数的量级，必然分裂到预算上限。两组叶子几何不同，说明
    # tolerance 与 tolerance_kind 都真正传入了分裂。
    geometry = lambda result: {  # noqa: E731
        (leaf.a_center, leaf.e_center, leaf.a_half_width, leaf.e_half_width)
        for leaf in result.leaves
    }
    assert len(loose.leaves) < len(tight.leaves)
    assert geometry(loose) != geometry(tight)


def test_point_lookup_matches_leaf_center(small_map):
    """叶心查询返回该叶，MEGNO 求值等于叶记录的格心值。"""
    for leaf in small_map.leaves:
        if not math.isfinite(leaf.ybar):
            continue
        found = small_map.leaf_at(leaf.a_center, leaf.e_center)
        assert found is leaf
        assert small_map.fate_at(leaf.a_center, leaf.e_center) == leaf.fate
        assert small_map.ybar_at(leaf.a_center, leaf.e_center) == pytest.approx(
            leaf.ybar, rel=1e-9, abs=1e-9
        )

    fractions = small_map.fate_fractions()
    assert set(fractions) == set(FATE_CLASSES)
    assert sum(fractions.values()) == pytest.approx(1.0)


def test_pointwise_verdict_matches_leaf_center(small_map):
    """叶心处的叶内多项式求值与叶记录的宿命、MEGNO 一致。"""
    for leaf in small_map.leaves:
        if leaf.fate is None:
            continue
        verdict = small_map.verdict_at(leaf.a_center, leaf.e_center)
        if math.isfinite(leaf.ybar):
            assert verdict["megno_mean"][-1] == pytest.approx(leaf.ybar, rel=1e-9, abs=1e-9)
        assert small_map.fate_pointwise_at(leaf.a_center, leaf.e_center) == leaf.fate


def test_ems_model_runs_and_uses_sun_terms():
    """EMS 模型能经制图入口完成计算，分派配置包含太阳项。"""
    result = da_dynamical_map(
        "secular_cislunar",
        model="ems",
        n_a=1,
        n_e=1,
        e_max=0.2,
        span_years=0.005,
        tolerance=1e-2,
        max_splits_per_var=1,
        max_leaves=2,
        order=2,
        step_seconds=1800.0,
        t_eval_points=5,
    )
    assert result.status is ConvergenceState.CONVERGED
    assert result.leaves
    assert all(leaf.fate in FATE_CLASSES for leaf in result.leaves if leaf.fate is not None)
    assert result.dispatch_config[3] > 0.0
    assert result.dispatch_config[4] is not None


def test_failed_cell_is_preserved(monkeypatch):
    """单格传播失败时保留占位叶与错误，并把结果置为 FAILED。"""
    from e2m2e.algorithm.spatiography import da_cartography
    from e2m2e.status import FailureCause

    def boom(*args, **kwargs):
        raise RuntimeError("人工注入的传播失败")

    monkeypatch.setattr(da_cartography, "propagate_geocentric_fate_da_with_initial_py", boom)
    result = da_cartography.da_dynamical_map(
        "secular_cislunar",
        n_a=1,
        n_e=1,
        e_max=0.2,
        span_years=0.005,
        max_leaves=1,
        order=2,
        step_seconds=1800.0,
        t_eval_points=3,
    )
    assert result.status is ConvergenceState.FAILED
    assert result.cause is FailureCause.INTEGRATION_FAILED
    assert result.propagations == 1
    assert len(result.leaves) == 1
    leaf = result.leaves[0]
    assert leaf.error is not None
    assert leaf.fate is None
    assert leaf.mixed_fate is False


def test_tight_tolerance_forces_split_and_budget_metadata():
    """紧容差下必然分裂，深度、传播次数与未达标下标布局可观察。"""
    result = da_dynamical_map(
        "secular_cislunar",
        n_a=1,
        n_e=1,
        e_max=0.2,
        span_years=0.005,
        tolerance=1e-9,
        tolerance_kind="relative",
        max_splits_per_var=3,
        max_leaves=8,
        order=2,
        step_seconds=1800.0,
        t_eval_points=5,
    )
    assert result.cells == 1
    assert result.propagations > result.cells
    assert any(max(leaf.depth) > 0 for leaf in result.leaves)
    unmet = [leaf for leaf in result.leaves if not leaf.met]
    assert unmet
    n_targets = len(result.t_eval_seconds) * 4
    for leaf in unmet:
        assert leaf.unmet_targets
        assert all(0 <= index < n_targets for index in leaf.unmet_targets)


def test_parameter_and_domain_errors(small_map):
    """非法参数与域外点明确报错，不静默返回。"""
    with pytest.raises(ValueError, match="model"):
        da_dynamical_map("secular_cislunar", model="mars")
    with pytest.raises(ValueError, match="tolerance"):
        da_dynamical_map("secular_cislunar", tolerance=0.0)
    with pytest.raises(ValueError, match="max_leaves"):
        da_dynamical_map("secular_cislunar", max_leaves=0)
    with pytest.raises(ValueError, match="t_eval_points"):
        da_dynamical_map("secular_cislunar", t_eval_points=1)
    with pytest.raises(ValueError, match="偏心率"):
        da_dynamical_map("secular_cislunar", e_min=0.2, e_max=0.2)
    with pytest.raises(ValueError, match="偏心率"):
        da_dynamical_map("secular_cislunar", e_max=1.0)
    with pytest.raises(ValueError, match="zone"):
        da_dynamical_map("XX")
    with pytest.raises(ValueError, match="zone"):
        da_dynamical_map("SC")

    with pytest.raises(ValueError, match="不在制图域"):
        small_map.fate_at(float(small_map.a_over_a_moon[0]) - 0.1, 0.1)
