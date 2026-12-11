"""地心 EM/EMS 宿命 DA 多项式流的绑定行为测试（issue #826）。

覆盖五类事实：返回值约定与零偏差求值一致，格心状态与 MEGNO 对直接积分在传播
容差量级，格内采样点的多项式求值对逐点直接积分一致且宿命标签相同，判据
保守包围在阈值附近的 met/unmet/mixed 三种状态，判据求值与参数错误路径。

DA 上下文是进程级全局状态，模块级 fixture 只初始化一次并复用同一个流，
错误路径用例不重新初始化，避免跨代次对象混用。
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from kernel_helpers import requires_native_symbols

from e2m2e.algorithm.spatiography.cartography import (
    ECLIPSE_EPOCH_SCENARIO,
    elements_to_state,
)
from e2m2e.algorithm.spatiography.constants import PRIMER_DEFAULTS as C
from e2m2e.algorithm.spatiography.scales import hill_radius_earth, hill_radius_moon
from e2m2e.integrators import (
    da_init_py,
    evaluate_geocentric_fate_da_py,
    propagate_geocentric_fate_da_py,
    propagate_geocentric_fate_map_py,
)

pytestmark = [
    pytest.mark.integrator,
    requires_native_symbols(
        "propagate_geocentric_fate_da_py",
        "evaluate_geocentric_fate_da_py",
        "da_init_py",
    ),
]

MOON_ELEMENTS = list(ECLIPSE_EPOCH_SCENARIO.moon_elements)
HILL_EARTH = hill_radius_earth(C)
HILL_MOON = hill_radius_moon(C)
SPAN_S = 6.0 * 3600.0
STEP_S = 30.0
ORDER = 3


def _circular_state(a_km: float, ecc: float = 0.0, mean_anom_deg: float = 0.0) -> list[float]:
    """命名场景截面下的初态（km / km/s）。"""
    state = elements_to_state(
        a_km,
        ecc,
        math.radians(C.moon_inc_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.raan_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.argp_deg),
        math.radians(mean_anom_deg),
        C.earth_gm,
    )
    return [float(v) for v in state]


def _direct(
    state: list[float],
    span_s: float,
    *,
    hill_earth_km: float = HILL_EARTH,
    moon_radius_km: float = C.moon_radius_km,
):
    """逐点直接积分（PD78，rtol 1e-11）。"""
    return propagate_geocentric_fate_map_py(
        C.earth_gm,
        C.moon_gm,
        MOON_ELEMENTS,
        0.0,
        None,
        C.earth_ref_radius_km,
        moon_radius_km,
        hill_earth_km,
        HILL_MOON,
        span_s,
        False,
        2,
        state,
        1e-11,
        3600.0,
        None,
    )


def _propagate(
    state: list[float],
    *,
    span_s: float = SPAN_S,
    step_s: float = STEP_S,
    order: int = ORDER,
    hill_earth_km: float = HILL_EARTH,
    moon_radius_km: float = C.moon_radius_km,
    cell_half_widths: list[float] | None = None,
    t_eval: list[float] | None = None,
):
    return propagate_geocentric_fate_da_py(
        C.earth_gm,
        C.moon_gm,
        MOON_ELEMENTS,
        0.0,
        None,
        C.earth_ref_radius_km,
        moon_radius_km,
        hill_earth_km,
        HILL_MOON,
        span_s,
        [0.0, span_s] if t_eval is None else t_eval,
        state,
        order,
        step_s,
        cell_half_widths=cell_half_widths,
    )


def _evaluate(
    result,
    deviation: list[float],
    *,
    hill_earth_km: float = HILL_EARTH,
    moon_radius_km: float = C.moon_radius_km,
):
    return evaluate_geocentric_fate_da_py(
        C.earth_gm,
        C.moon_gm,
        MOON_ELEMENTS,
        0.0,
        None,
        C.earth_ref_radius_km,
        moon_radius_km,
        hill_earth_km,
        HILL_MOON,
        result["times"],
        result["flows"],
        result["megno"],
        result["megno_mean"],
        deviation,
    )


@pytest.fixture(scope="module")
def baseline():
    """低倾圆轨（0.2 a_moon）6 小时弧的 DA 流，模块内复用。"""
    da_init_py(ORDER, 6)
    state = _circular_state(0.2 * C.moon_a_km)
    return state, _propagate(state)


def test_result_contract_and_zero_deviation(baseline):
    """dict 七键齐全，flows 逐时刻 6 个 Da，零偏差求值等于名义状态。"""
    _, result = baseline
    assert set(result) == {
        "times",
        "states",
        "flows",
        "megno",
        "megno_mean",
        "n_steps",
        "cell",
    }
    assert result["times"] == [0.0, SPAN_S]
    assert result["n_steps"] == int(SPAN_S / STEP_S)
    assert result["cell"] is None
    for k, flow in enumerate(result["flows"]):
        assert len(flow) == 6
        for poly, nominal in zip(flow, result["states"][k], strict=True):
            assert poly.eval([0.0] * 6) == pytest.approx(nominal)
        assert result["megno"][k].eval([0.0] * 6) == pytest.approx(result["megno"][k].cons())
        assert result["megno_mean"][k].eval([0.0] * 6) == pytest.approx(
            result["megno_mean"][k].cons()
        )
    assert result["megno"][0].cons() == 0.0
    assert result["megno_mean"][0].cons() == 0.0


def test_nominal_matches_direct_integration(baseline):
    """格心终态与直接积分的残差在传播容差量级，MEGNO 均值一致到 1e-8。"""
    state, result = baseline
    direct = _direct(state, SPAN_S)
    da_state = np.asarray(result["states"][-1])
    ref_state = np.asarray(direct["states"][-1])
    rel = np.abs(da_state - ref_state) / np.maximum(np.abs(ref_state), 1.0)
    assert rel.max() < 1e-8, f"格心状态最大相对残差 {rel.max():.3e} 超过 1e-8"
    da_ybar = float(result["megno_mean"][-1].cons())
    assert abs(da_ybar - direct["ybar"]) < 1e-8


def test_cell_points_match_direct_integration(baseline):
    """格内采样点的多项式求值与逐点直接积分一致，宿命标签相同。"""
    state, result = baseline
    deviations = [
        [5.0, -3.0, 2.0, 1.0e-4, -2.0e-4, 5.0e-5],
        [-8.0, 4.0, -1.0, -3.0e-4, 1.5e-4, -2.0e-4],
    ]
    for deviation in deviations:
        poly_state = np.array([poly.eval(deviation) for poly in result["flows"][-1]])
        direct = _direct([s + d for s, d in zip(state, deviation, strict=True)], SPAN_S)
        ref_state = np.asarray(direct["states"][-1])
        rel = np.abs(poly_state - ref_state) / np.maximum(np.abs(ref_state), 1.0)
        assert rel.max() < 1e-7, f"格内采样状态最大相对残差 {rel.max():.3e} 超过 1e-7"
        assert abs(result["megno_mean"][-1].eval(deviation) - direct["ybar"]) < 1e-6
        verdict = _evaluate(result, deviation)
        assert (
            verdict["reentry"],
            verdict["impact"],
            verdict["escaped"],
        ) == (direct["reentry"], direct["impact"], direct["escaped"])


def test_cell_bounds_report_status(baseline):
    """判据包围在阈值附近给出 mixed，远离阈值给出 met/unmet。"""
    state, _ = baseline
    radius = float(np.linalg.norm(state[:3]))
    half_widths = [10.0, 10.0, 10.0, 1.0e-3, 1.0e-3, 1.0e-3]

    mixed = _propagate(state, hill_earth_km=radius + 5.0, cell_half_widths=half_widths)
    escape = mixed["cell"][0]["escape"]
    assert escape["status"] == "mixed"
    assert escape["lo"] < 0.0 < escape["hi"]

    unmet = _propagate(state, hill_earth_km=radius + 100.0, cell_half_widths=half_widths)
    assert unmet["cell"][0]["escape"]["status"] == "unmet"

    met = _propagate(state, hill_earth_km=radius - 100.0, cell_half_widths=half_widths)
    assert met["cell"][0]["escape"]["status"] == "met"


def test_terminal_verdict_matches_direct(baseline):
    """合成 Hill 阈值使偏心率轨道在窗内逃逸，判定与直接积分一致。

    请求 ``baseline`` 只为保证模块级 DA 上下文已初始化，单独运行本用例
    时不会因缺少 ``da_init_py`` 而失败。
    """
    a_km = 0.2 * C.moon_a_km
    state = _circular_state(a_km, ecc=0.2)
    radius = float(np.linalg.norm(state[:3]))
    hill = radius + 2000.0
    span = 5.0 * 3600.0
    t_eval = [span * i / 60.0 for i in range(61)]
    result = _propagate(state, span_s=span, step_s=30.0, order=2, hill_earth_km=hill, t_eval=t_eval)
    verdict = _evaluate(result, [0.0] * 6, hill_earth_km=hill)
    direct = _direct(state, span, hill_earth_km=hill)

    assert direct["escaped"] is True
    assert verdict["escaped"] is True
    assert verdict["terminal"] == 2
    assert abs(verdict["t_escape_s"] - direct["t_escape_s"]) < 1200.0

    # 格内采样点：逃逸标签与逃逸时刻一致。
    for deviation in (
        [10.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [-10.0, 5.0, 0.0, 1.0e-4, 0.0, 0.0],
    ):
        cell_verdict = _evaluate(result, deviation, hill_earth_km=hill)
        shifted = [s + d for s, d in zip(state, deviation, strict=True)]
        cell_direct = _direct(shifted, span, hill_earth_km=hill)
        assert cell_verdict["escaped"] == cell_direct["escaped"]
        assert cell_verdict["terminal"] == cell_direct["terminal"]
        assert abs(cell_verdict["t_escape_s"] - cell_direct["t_escape_s"]) < 1200.0


def test_impact_verdict_matches_direct(baseline):
    """放大月球半径使轨道穿过月面球，撞月判定与直接积分一致。"""
    moon_state = np.asarray(
        elements_to_state(
            C.moon_a_km,
            C.moon_ecc,
            math.radians(C.moon_inc_deg),
            ECLIPSE_EPOCH_SCENARIO.moon_elements[3],
            ECLIPSE_EPOCH_SCENARIO.moon_elements[4],
            ECLIPSE_EPOCH_SCENARIO.moon_elements[5],
            C.earth_gm,
        )
    )
    radial = moon_state[:3] / np.linalg.norm(moon_state[:3])
    state = [float(v) for v in moon_state + np.concatenate((5000.0 * radial, -0.5 * radial))]
    moon_radius = 3000.0
    span = 3600.0
    t_eval = [span * i / 60.0 for i in range(61)]
    half_widths = [10.0, 10.0, 10.0, 1.0e-3, 1.0e-3, 1.0e-3]
    result = _propagate(
        state,
        span_s=span,
        step_s=30.0,
        order=2,
        t_eval=t_eval,
        moon_radius_km=moon_radius,
        cell_half_widths=half_widths,
    )
    verdict = _evaluate(result, [0.0] * 6, moon_radius_km=moon_radius)
    direct = _direct(state, span, moon_radius_km=moon_radius)

    assert direct["impact"] is True
    assert verdict["impact"] is True
    assert verdict["terminal"] == 1
    assert abs(verdict["t_impact_s"] - direct["t_impact_s"]) < 1200.0
    assert result["cell"][0]["impact"]["status"] == "unmet"
    assert result["cell"][-1]["impact"]["status"] in {"met", "mixed"}


def test_t_eval_not_starting_at_zero(baseline):
    """求值时刻不从 0 起算时，输出点数与末点名义状态仍正确。"""
    state, _ = baseline
    t_eval = [600.0, 1800.0, SPAN_S]
    result = _propagate(state, t_eval=t_eval)
    assert result["times"] == t_eval
    direct = _direct(state, SPAN_S)
    rel = np.abs(np.asarray(result["states"][-1]) - np.asarray(direct["states"][-1])) / np.maximum(
        np.abs(np.asarray(direct["states"][-1])), 1.0
    )
    assert rel.max() < 1e-8
    assert abs(result["megno_mean"][-1].cons() - direct["ybar"]) < 1e-8


def test_ems_model_matches_direct_integration(baseline):
    """EMS 模型（加太阳点质量）的格心状态与 MEGNO 对直接积分一致。"""
    state, _ = baseline
    span = 6.0 * 3600.0
    sun_elements = list(ECLIPSE_EPOCH_SCENARIO.sun_elements)
    da = propagate_geocentric_fate_da_py(
        C.earth_gm,
        C.moon_gm,
        MOON_ELEMENTS,
        C.sun_gm,
        sun_elements,
        C.earth_ref_radius_km,
        C.moon_radius_km,
        HILL_EARTH,
        HILL_MOON,
        span,
        [0.0, span],
        state,
        2,
        60.0,
    )
    direct = propagate_geocentric_fate_map_py(
        C.earth_gm,
        C.moon_gm,
        MOON_ELEMENTS,
        C.sun_gm,
        sun_elements,
        C.earth_ref_radius_km,
        C.moon_radius_km,
        HILL_EARTH,
        HILL_MOON,
        span,
        False,
        2,
        state,
        1e-11,
        3600.0,
        None,
    )
    rel = np.abs(np.asarray(da["states"][-1]) - np.asarray(direct["states"][-1])) / np.maximum(
        np.abs(np.asarray(direct["states"][-1])), 1.0
    )
    assert rel.max() < 1e-8, f"EMS 格心状态最大相对残差 {rel.max():.3e} 超过 1e-8"
    assert abs(da["megno_mean"][-1].cons() - direct["ybar"]) < 1e-8


def test_validation_error_paths(baseline):
    """长度、步长、阶数、求值时刻与求值偏差的错误路径抛 ValueError。"""
    state, result = baseline
    common = (
        C.earth_gm,
        C.moon_gm,
        MOON_ELEMENTS,
        0.0,
        None,
        C.earth_ref_radius_km,
        C.moon_radius_km,
        HILL_EARTH,
        HILL_MOON,
    )
    with pytest.raises(ValueError, match="initial_state"):
        propagate_geocentric_fate_da_py(*common, 600.0, [0.0], state[:5], 2, 60.0)
    with pytest.raises(ValueError, match="t_eval"):
        propagate_geocentric_fate_da_py(*common, 600.0, [], state, 2, 60.0)
    with pytest.raises(ValueError, match="t_eval"):
        propagate_geocentric_fate_da_py(*common, 600.0, [0.0, 1200.0], state, 2, 60.0)
    with pytest.raises(ValueError, match="step"):
        propagate_geocentric_fate_da_py(*common, 600.0, [0.0], state, 2, 0.0)
    with pytest.raises(ValueError, match="截断阶"):
        propagate_geocentric_fate_da_py(*common, 600.0, [0.0], state, 9, 60.0)
    with pytest.raises(ValueError, match="cell_half_widths"):
        propagate_geocentric_fate_da_py(
            *common, 600.0, [0.0], state, 2, 60.0, cell_half_widths=[1.0] * 5
        )
    with pytest.raises(ValueError, match="cell_half_widths"):
        propagate_geocentric_fate_da_py(
            *common, 600.0, [0.0], state, 2, 60.0, cell_half_widths=[-1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        )
    with pytest.raises(ValueError, match="deviation"):
        evaluate_geocentric_fate_da_py(
            *common,
            result["times"],
            result["flows"],
            result["megno"],
            result["megno_mean"],
            [0.0] * 5,
        )
    with pytest.raises(ValueError, match="长度"):
        evaluate_geocentric_fate_da_py(
            *common,
            result["times"],
            result["flows"][:1],
            result["megno"],
            result["megno_mean"],
            [0.0] * 6,
        )
    with pytest.raises(ValueError, match="严格递增"):
        evaluate_geocentric_fate_da_py(
            *common,
            list(reversed(result["times"])),
            list(reversed(result["flows"])),
            list(reversed(result["megno"])),
            list(reversed(result["megno_mean"])),
            [0.0] * 6,
        )
