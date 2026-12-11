"""地心宿命 DA 流的调用方多项式初值与判据多项式绑定测试（issue #788）。

覆盖三类事实：多项式初值入口与数值恒等映射入口逐点一致，两变量 (a, e)
初值下的元素到态转换与判据多项式对浮点计算一致，参数错误路径。

DA 上下文是进程级全局状态，每个用例开头按需重建，不跨用例持对象。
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
from e2m2e.algorithm.spatiography.da_cartography import elements_to_state_da
from e2m2e.algorithm.spatiography.scales import hill_radius_earth, hill_radius_moon
from e2m2e.integrators import (
    Da,
    da_init_py,
    evaluate_geocentric_fate_da_at_py,
    geocentric_fate_criteria_py,
    propagate_geocentric_fate_da_py,
    propagate_geocentric_fate_da_with_initial_py,
)

pytestmark = [
    pytest.mark.integrator,
    requires_native_symbols(
        "propagate_geocentric_fate_da_with_initial_py",
        "evaluate_geocentric_fate_da_at_py",
        "geocentric_fate_criteria_py",
        "propagate_geocentric_fate_da_py",
        "da_init_py",
    ),
]

MOON_ELEMENTS = list(ECLIPSE_EPOCH_SCENARIO.moon_elements)
HILL_EARTH = hill_radius_earth(C)
HILL_MOON = hill_radius_moon(C)
SPAN_S = 6.0 * 3600.0
STEP_S = 60.0
ORDER = 2


def _map_config() -> tuple:
    """判据与求值入口的九个制图参数（不含积分窗）。"""
    return (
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


def _config(span_s: float = SPAN_S) -> tuple:
    return (*_map_config(), span_s)


def _circular_state(a_km: float, ecc: float = 0.0) -> list[float]:
    state = elements_to_state(
        a_km,
        ecc,
        math.radians(C.moon_inc_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.raan_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.argp_deg),
        0.0,
        C.earth_gm,
    )
    return [float(v) for v in state]


def test_polynomial_initial_matches_numeric_entry():
    """恒等映射的多项式初值与数值初值入口给出同一组多项式流。"""
    da_init_py(ORDER, 6)
    state = _circular_state(0.2 * C.moon_a_km)
    t_eval = [0.0, 600.0, 1800.0, SPAN_S]
    numeric = propagate_geocentric_fate_da_py(*_config(), t_eval, state, ORDER, STEP_S)
    initial = [Da.constant(v) + Da.variable(i + 1) for i, v in enumerate(state)]
    poly = propagate_geocentric_fate_da_with_initial_py(*_config(), t_eval, initial, ORDER, STEP_S)

    assert poly["times"] == numeric["times"]
    assert poly["states"] == numeric["states"]
    probe = [0.1, -0.05, 0.02, 0.01, -0.002, 0.003]
    for row_poly, row_numeric in zip(poly["flows"], numeric["flows"], strict=True):
        for got, want in zip(row_poly, row_numeric, strict=True):
            assert got.eval(probe) == pytest.approx(want.eval(probe), rel=1e-10, abs=1e-10)
    assert poly["megno_mean"][-1].cons() == pytest.approx(
        numeric["megno_mean"][-1].cons(), rel=1e-12, abs=1e-14
    )


def test_two_variable_elements_to_state_matches_float():
    """(a, e) 两变量的元素到态多项式在格心与格内点上都等于浮点计算结果。"""
    da_init_py(ORDER, 2)
    a0, e0 = 0.2 * C.moon_a_km, 0.3
    a_poly = Da.constant(a0) + Da.variable(1) * 500.0
    e_poly = Da.constant(e0) + Da.variable(2) * 0.01
    angles = (
        math.radians(C.moon_inc_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.raan_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.argp_deg),
        0.0,
    )
    state_polys = elements_to_state_da(a_poly, e_poly, *angles, C.earth_gm)

    center = np.array([poly.eval([0.0, 0.0]) for poly in state_polys])
    reference = elements_to_state(a0, e0, *angles, C.earth_gm)
    assert np.allclose(center, reference, rtol=1e-10, atol=1e-9)

    corner = np.array([poly.eval([0.5, -0.25]) for poly in state_polys])
    expected = elements_to_state(a0 + 250.0, e0 - 0.0025, *angles, C.earth_gm)
    assert np.allclose(corner, expected, rtol=1e-8, atol=1e-6)


def test_two_variable_flow_and_criteria_match_point_calls():
    """两变量流的格内点求值等于从该点初态直接传播，判据多项式常数为点判据值。"""
    da_init_py(ORDER, 2)
    a0, e0 = 0.2 * C.moon_a_km, 0.15
    angles = (
        math.radians(C.moon_inc_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.raan_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.argp_deg),
        0.0,
    )
    a_poly = Da.constant(a0) + Da.variable(1) * 200.0
    e_poly = Da.constant(e0) + Da.variable(2) * 0.01
    state_polys = elements_to_state_da(a_poly, e_poly, *angles, C.earth_gm)
    t_eval = [0.0, 900.0, SPAN_S]
    flow = propagate_geocentric_fate_da_with_initial_py(
        *_config(), t_eval, list(state_polys), ORDER, STEP_S
    )
    criteria = geocentric_fate_criteria_py(*_map_config(), t_eval, flow["flows"], ORDER)
    assert len(criteria) == len(t_eval)

    corner = [0.5, -0.5]
    corner_state = elements_to_state(a0 + 100.0, e0 - 0.005, *angles, C.earth_gm)
    verdict = evaluate_geocentric_fate_da_at_py(
        *_map_config(),
        t_eval,
        flow["flows"],
        flow["megno"],
        flow["megno_mean"],
        corner,
    )
    criteria_cons = [[poly.cons() for poly in row] for row in criteria]
    center_state = [float(poly.cons()) for poly in state_polys]

    # 换到六变量上下文做逐点数值比对，两变量对象在上面已取出所需标量。
    da_init_py(ORDER, 6)
    direct = propagate_geocentric_fate_da_py(
        *_config(), t_eval, [float(v) for v in corner_state], ORDER, STEP_S
    )
    assert np.allclose(verdict["states"][-1], direct["states"][-1], rtol=1e-6, atol=1e-3)
    assert verdict["megno_mean"][-1] == pytest.approx(
        direct["megno_mean"][-1].cons(), rel=1e-5, abs=1e-7
    )

    numeric = propagate_geocentric_fate_da_py(
        *_config(), t_eval, center_state, ORDER, STEP_S, cell_half_widths=[0.0] * 6
    )
    for k in range(len(t_eval)):
        for c, name in enumerate(("reentry", "impact", "escape")):
            assert criteria_cons[k][c] == pytest.approx(
                numeric["cell"][k][name]["lo"], rel=1e-9, abs=1e-9
            )


def test_new_entries_reject_bad_inputs():
    """长度、空求值点与上下文阶错误抛 ValueError。"""
    da_init_py(ORDER, 2)
    a_poly = Da.constant(0.2 * C.moon_a_km) + Da.variable(1) * 100.0
    e_poly = Da.constant(0.1) + Da.variable(2) * 0.01
    state_polys = elements_to_state_da(
        a_poly,
        e_poly,
        math.radians(C.moon_inc_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.raan_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.argp_deg),
        0.0,
        C.earth_gm,
    )
    with pytest.raises(ValueError, match="length 6"):
        propagate_geocentric_fate_da_with_initial_py(
            *_config(), [0.0, SPAN_S], list(state_polys[:5]), ORDER, STEP_S
        )
    flow = propagate_geocentric_fate_da_with_initial_py(
        *_config(), [0.0, SPAN_S], list(state_polys), ORDER, STEP_S
    )
    with pytest.raises(ValueError, match="args"):
        evaluate_geocentric_fate_da_at_py(
            *_map_config(), flow["times"], flow["flows"], flow["megno"], flow["megno_mean"], []
        )
    with pytest.raises(ValueError, match="变量数"):
        evaluate_geocentric_fate_da_at_py(
            *_map_config(),
            flow["times"],
            flow["flows"],
            flow["megno"],
            flow["megno_mean"],
            [0.0, 0.0, 0.0],
        )
    with pytest.raises(ValueError, match="长度"):
        geocentric_fate_criteria_py(*_map_config(), flow["times"][:1], flow["flows"], ORDER)
