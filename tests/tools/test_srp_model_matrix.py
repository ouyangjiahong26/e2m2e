"""光压模型矩阵的低阶定义级测试（#959）。

研究实现位于 ``scripts/research/srp_model_matrix.py``。批量传播留在研究
脚本，这里只验证不依赖 SPICE 的公式、参数接线与语义：炮弹加速度的大小
与方向、圆锥阴影的全光照与本影份额、ECOM 冻结 u 时周期项失效、dyb0 退化
到炮弹、冻结系数折叠、D-Y-B 手性、目标与追踪器面质比、初始间隔、周期数、
t_eval 一致性、阴影窗口阈值跨越与错误路径。
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from e2m2e.algorithm.forces import ConicalShadowModel  # noqa: E402
from e2m2e.data.constants import AU_KM, SOLAR_PRESSURE_1AU  # noqa: E402
from scripts.research.srp_model_matrix import (  # noqa: E402
    PERIODIC_DYB,
    ShadowInterval,
    _case_result,
    _overlap_intervals,
    _parse_args,
    _payloads,
    _shadow_intervals,
    _shadow_payload,
    _shadow_summary,
    _terminal_t_eval,
    _tracker_area_to_mass,
    _tracker_state,
    build_case_force,
    build_cases,
    cannonball_acceleration_si,
    fold_frozen_dyb,
)
from scripts.research_ecom_attitude import (  # noqa: E402
    EcomAttitudeFrame,
    ecom_acceleration_si,
    production_frame,
)

pytestmark = pytest.mark.force


def _unit(vector: np.ndarray) -> np.ndarray:
    """返回单位向量。"""
    return np.asarray(vector, dtype=float) / float(np.linalg.norm(vector))


def _frame(
    *,
    u: float,
    d: np.ndarray | None = None,
    y: np.ndarray | None = None,
) -> EcomAttitudeFrame:
    """构造一个正交的 ECOM 测试帧。"""
    d_hat = _unit(np.array([1.0, 0.0, 0.0]) if d is None else d)
    y_hat = _unit(np.array([0.0, 1.0, 0.0]) if y is None else y)
    b_hat = np.cross(d_hat, y_hat)
    return EcomAttitudeFrame(
        profile="test",
        d=d_hat,
        y=y_hat,
        b=b_hat,
        u=float(u),
        r_sun_km=AU_KM,
    )


def test_cannonball_magnitude_and_direction_at_one_au() -> None:
    """1 AU 炮弹加速度等于 P_ref 乘 Cr 与面质比，方向沿 D。"""
    direction = _unit(np.array([1.0, -2.0, 3.0]))
    area_to_mass = 0.01
    cr = 1.5
    acceleration = cannonball_acceleration_si(direction, AU_KM, area_to_mass, cr)
    expected = SOLAR_PRESSURE_1AU * cr * area_to_mass
    assert_allclose(np.linalg.norm(acceleration), expected, rtol=1e-15)
    assert_allclose(acceleration, expected * direction, rtol=1e-15)

    quarter = cannonball_acceleration_si(direction, 2.0 * AU_KM, area_to_mass, cr)
    assert_allclose(np.linalg.norm(quarter), expected / 4.0, rtol=1e-15)


def test_cannonball_rejects_non_unit_direction() -> None:
    """方向不是单位向量时报错。"""
    with pytest.raises(ValueError, match="单位向量"):
        cannonball_acceleration_si(np.array([2.0, 0.0, 0.0]), AU_KM, 0.01, 1.5)


def test_conical_shadow_full_sun_and_umbra() -> None:
    """单体几何在太阳另一侧给 1，在遮挡体正后方给 0。"""
    model = ConicalShadowModel(["EARTH"])
    earth_radius = model.body_radius("EARTH")
    sun_radius = model.body_radius("SUN")
    sun = np.array([AU_KM, 0.0, 0.0])
    full_sun = model._body_flux_factor(
        np.array([7000.0, 0.0, 0.0]),
        np.array([-7000.0, 0.0, 0.0]),
        sun,
        earth_radius,
        sun_radius,
    )
    umbra = model._body_flux_factor(
        np.array([-7000.0, 0.0, 0.0]),
        np.array([0.0, 0.0, 0.0]),
        sun,
        earth_radius,
        sun_radius,
    )
    assert full_sun == 1.0
    assert umbra == 0.0


def test_conical_shadow_combination_rules() -> None:
    """多遮挡体合成覆盖空列表、本影与两体非重叠并集。"""
    model = ConicalShadowModel(["EARTH", "MOON"])
    assert model._combine_body_fluxes([], [], []) == 1.0
    directions = [np.array([1.0, 0.0, 0.0])] * 2
    assert model._combine_body_fluxes([0.0, 1.0], [0.01, 0.01], directions) == 0.0
    union = model._combine_body_fluxes(
        [0.6, 0.7],
        [0.01, 0.01],
        [np.array([1.0, 0.0, 0.0]), np.array([-1.0, 0.0, 0.0])],
    )
    assert_allclose(union, 0.3, rtol=1e-15)


def test_ecom_periodic_terms_inactive_at_frozen_u() -> None:
    """u 为 0 时 dyb2、dyb4、dyb6 对加速度没有作用，u 非零时有作用。"""
    base = np.array([0.015, 0.2, 0.0, 0.1, 0.0, 0.0, 0.0, 0.05, 0.04])
    varied = base.copy()
    varied[[2, 4, 6]] = [0.3, -0.2, 0.25]
    frozen = _frame(u=0.0)
    assert_allclose(
        ecom_acceleration_si(base, frozen),
        ecom_acceleration_si(varied, frozen),
        rtol=0.0,
        atol=1e-30,
    )
    moving = _frame(u=math.pi / 3.0)
    assert not np.allclose(
        ecom_acceleration_si(base, moving),
        ecom_acceleration_si(varied, moving),
        rtol=1e-12,
        atol=0.0,
    )


def test_ecom_dyb0_only_matches_cannonball() -> None:
    """仅 dyb0 非零时 ECOM 与同面质比炮弹逐分量相等。"""
    area_to_mass = 0.01
    cr = 1.5
    frame = _frame(u=1.1)
    dyb = np.zeros(9)
    dyb[0] = cr * area_to_mass
    ecom = ecom_acceleration_si(dyb, frame)
    cannonball = cannonball_acceleration_si(frame.d, frame.r_sun_km, area_to_mass, cr)
    assert_allclose(ecom, cannonball, rtol=1e-15, atol=0.0)


def test_folded_frozen_dyb_reproduces_frozen_acceleration() -> None:
    """折叠后的包内布局系数在任意 u 下复现原始系数在 u 为 0 时的加速度。"""
    folded = fold_frozen_dyb(PERIODIC_DYB)
    frozen = _frame(u=0.0)
    moving = _frame(u=2.3)
    original = ecom_acceleration_si(PERIODIC_DYB, frozen)
    projected = ecom_acceleration_si(folded, moving)
    assert_allclose(projected, original, rtol=1e-14, atol=0.0)


def test_fold_frozen_dyb_rejects_constant_y_term() -> None:
    """包内布局没有常量 Y 项，冻结折叠拒绝非零 dyb5 或 dyb6。"""
    dyb = list(PERIODIC_DYB)
    dyb[5] = 0.1
    with pytest.raises(ValueError, match="常量 Y"):
        fold_frozen_dyb(dyb)


def test_production_frame_direction_and_handedness() -> None:
    """D 从太阳指向航天器，Y 是轨道法向，B 等于 D 叉乘 Y。"""
    sc_pos = np.array([300000.0, 120000.0, 40000.0])
    sc_vel = np.array([-0.2, 0.9, 0.1])
    sun_pos = np.array([AU_KM, 0.0, 0.0])
    d_hat, y_hat, b_vec, _, r_sun_km = production_frame(sc_pos, sc_vel, sun_pos)
    assert_allclose(d_hat, _unit(sc_pos - sun_pos), rtol=1e-15)
    assert_allclose(y_hat, _unit(np.cross(sc_pos, sc_vel)), rtol=1e-15)
    assert_allclose(b_vec, np.cross(d_hat, y_hat), rtol=1e-15)
    assert abs(float(np.dot(b_vec, d_hat))) < 1e-15
    assert abs(float(np.dot(b_vec, y_hat))) < 1e-15
    assert_allclose(r_sun_km, float(np.linalg.norm(sc_pos - sun_pos)), rtol=1e-15)


def test_matrix_covers_required_cases() -> None:
    """矩阵包含光压关、三类阴影、两类 ECOM 与两组扫描。"""
    keys = {case.key for case in build_cases()}
    required = {
        "off",
        "cannonball_full_sun",
        "cannonball_earth",
        "cannonball_moon",
        "cannonball_earth_moon",
        "ecom_u0_frozen",
        "ecom_periodic",
        "area_to_mass_0005",
        "area_to_mass_0020",
        "cr_1p0",
        "cr_1p3",
        "cr_2p0",
    }
    assert keys == required


def _cases(target: float = 0.01) -> dict[str, object]:
    """按目标面质比索引算例。"""
    return {case.key: case for case in build_cases(target)}


def _args(**overrides: object) -> argparse.Namespace:
    """构造 ``_payloads`` 与 ``_shadow_payload`` 需要的参数。"""
    values: dict[str, object] = {
        "quick": False,
        "epoch": "2026-01-01T00:00:00",
        "periods": 7,
        "earth_degree": 10,
        "moon_degree": 360,
        "ten_earth_degree": 10,
        "ten_moon_degree": 10,
        "rtol": 1e-12,
        "max_step": 1800.0,
        "max_steps": 400_000,
        "mission_separation_km": 2.5,
        "target_area_to_mass": 0.005,
        "tracker_area_to_mass": 0.02,
        "shadow_step": 300.0,
        "jobs": 1,
    }
    values.update(overrides)
    return argparse.Namespace(**values)


def test_build_cases_uses_configured_target_area_to_mass() -> None:
    """模型形式算例与 Cr 扫描算例使用配置的目标面质比，ECOM dyb0 随目标缩放。"""
    cases = _cases(0.005)
    for key in (
        "cannonball_full_sun",
        "cannonball_earth",
        "cannonball_moon",
        "cannonball_earth_moon",
        "ecom_u0_frozen",
        "ecom_periodic",
        "cr_1p0",
        "cr_1p3",
        "cr_2p0",
    ):
        assert cases[key].area_to_mass == pytest.approx(0.005)
    assert cases["area_to_mass_0005"].area_to_mass == pytest.approx(0.005)
    assert cases["area_to_mass_0020"].area_to_mass == pytest.approx(0.02)
    assert_allclose(cases["ecom_periodic"].dyb[0], 1.5 * 0.005, rtol=1e-15)
    expected_frozen = fold_frozen_dyb((1.5 * 0.005, 0.2, 0.15, 0.1, 0.08, 0.0, 0.0, 0.05, 0.04))
    assert_allclose(cases["ecom_u0_frozen"].dyb, expected_frozen, rtol=1e-15)


def test_build_case_force_scales_only_overall_amplitude() -> None:
    """追踪器只按物理面质比缩放整体幅值，ECOM 相对系数保持不变。"""
    cases = _cases(0.005)
    cannonball = cases["cannonball_earth_moon"]
    target_force = build_case_force(cannonball)
    tracker_force = build_case_force(cannonball, area_to_mass=0.01)
    assert target_force.area / target_force.mass == pytest.approx(0.005)
    assert tracker_force.area / tracker_force.mass == pytest.approx(0.01)

    periodic = cases["ecom_periodic"]
    target_periodic = build_case_force(periodic)
    tracker_periodic = build_case_force(periodic, area_to_mass=0.01)
    assert target_periodic.dyb[0] == pytest.approx(1.5 * 0.005)
    assert tracker_periodic.dyb[0] == pytest.approx(1.5 * 0.01)
    assert_allclose(target_periodic.dyb[1:], tracker_periodic.dyb[1:], rtol=0.0)

    frozen = cases["ecom_u0_frozen"]
    target_frozen = build_case_force(frozen)
    tracker_frozen = build_case_force(frozen, area_to_mass=0.01)
    assert tracker_frozen.dyb[0] == pytest.approx(2.0 * target_frozen.dyb[0])
    assert_allclose(target_frozen.dyb[1:], tracker_frozen.dyb[1:], rtol=0.0)

    with pytest.raises(ValueError, match="正有限"):
        build_case_force(cannonball, area_to_mass=0.0)
    with pytest.raises(ValueError, match="正有限"):
        build_case_force(cannonball, area_to_mass=float("nan"))


def test_tracker_area_to_mass_uses_case_target() -> None:
    """追踪器面质比按该算例的实际目标面质比乘比率。"""
    case = _cases(0.01)["area_to_mass_0020"]
    assert _tracker_area_to_mass(case, 2.0) == pytest.approx(0.04)
    assert _tracker_area_to_mass(case, 0.5) == pytest.approx(0.01)
    with pytest.raises(ValueError, match="正有限"):
        _tracker_area_to_mass(case, 0.0)


def test_payloads_wire_target_tracker_periods_and_separation() -> None:
    """载荷把目标面质比、追踪器比率、周期数与分离距离接到计算字段。"""
    payloads = _payloads(_args(), [0.0] * 6, 1.0)
    assert len(payloads) == len(build_cases(0.005))
    for payload in payloads:
        assert payload["mode"] == "case"
        assert payload["mission"] is True
        assert payload["periods"] == 7
        assert payload["mission_separation_km"] == pytest.approx(2.5)
        assert payload["tracker_area_to_mass_ratio"] == pytest.approx(4.0)
        assert payload["t_eval_mode"] == "terminal_only"
        assert "shadow_stats" not in payload
        assert "dense_t_eval" not in payload
    by_key = {payload["case"]["key"]: payload for payload in payloads}
    assert by_key["cannonball_full_sun"]["case"]["area_to_mass"] == pytest.approx(0.005)
    assert by_key["area_to_mass_0020"]["case"]["area_to_mass"] == pytest.approx(0.02)
    assert by_key["ecom_periodic"]["case"]["dyb"][0] == pytest.approx(1.5 * 0.005)


def test_shadow_payload_is_independent() -> None:
    """阴影统计使用独立载荷，不携带算例或密集 t_eval。"""
    payload = _shadow_payload(_args(), [0.0] * 6, 1.0)
    assert payload["mode"] == "shadow_reference"
    assert payload["periods"] == 7
    assert payload["shadow_step_s"] == pytest.approx(300.0)
    assert "case" not in payload
    assert "dense_t_eval" not in payload


def test_terminal_t_eval_is_common() -> None:
    """所有算例共用终端评估时刻并拒绝非正周期。"""
    assert_allclose(_terminal_t_eval(100.0, 7, 10.0), [170.0])
    with pytest.raises(ValueError, match="periods"):
        _terminal_t_eval(100.0, 0, 10.0)
    with pytest.raises(ValueError, match="period_s"):
        _terminal_t_eval(100.0, 7, 0.0)


def test_case_result_fields_record_wiring() -> None:
    """结果字段记录目标与追踪器面质比、周期数、t_eval 的取值约定与任务相对距离。"""
    case = _cases(0.01)["cannonball_earth_moon"]
    payload = _payloads(_args(target_area_to_mass=0.01), [0.0] * 6, 1.0)[0]
    result = _case_result(
        case=case,
        payload=payload,
        et0=10.0,
        period_s=20.0,
        terminal_t_s=150.0,
        degrees_1p=(10, 360),
        degrees_10p=(10, 10),
        state_1p=np.ones(6),
        state_terminal=np.full(6, 2.0),
        acceleration_t0=np.array([1e-8, 0.0, 0.0]),
        flux_t0=0.5,
        tracker_area_to_mass=0.02,
        mission_relative_km=3.0,
        mission_tracker_state=np.full(6, 2.5),
        elapsed={"one_period": 1.0, "terminal": 2.0, "mission": 3.0, "total": 6.0},
    )
    assert result["mode"] == "case"
    assert result["periods"] == 7
    assert result["target_area_to_mass"] == pytest.approx(0.01)
    assert result["tracker_area_to_mass"] == pytest.approx(0.02)
    assert result["tracker_area_to_mass_ratio"] == pytest.approx(2.0)
    assert result["mission_separation_km"] == pytest.approx(2.5)
    assert result["terminal_t_s"] == pytest.approx(150.0)
    assert result["t_eval_mode"] == "terminal_only"
    assert result["atol_applied"] is False
    assert result["flux_t0"] == pytest.approx(0.5)
    assert result["mission_relative_km"] == pytest.approx(3.0)
    assert_allclose(result["state_terminal"], np.full(6, 2.0))
    assert result["elapsed_s"] == {
        "one_period": 1.0,
        "terminal": 2.0,
        "mission": 3.0,
        "total": 6.0,
    }


class _FakeSpice:
    """只返回固定月球位置的假 SPICE 管理器。"""

    def __init__(self, moon: np.ndarray) -> None:
        self.moon = np.asarray(moon, dtype=float)

    def get_body_state(self, body: str, et: float, frame: str, origin: str) -> np.ndarray:
        assert body == "MOON"
        return self.moon


def test_tracker_state_uses_requested_separation() -> None:
    """追踪器沿目标相对月球径向放置，间隔等于配置值。"""
    target = np.array([7000.0, 0.0, 0.0, 0.1, 0.2, 0.3])
    moon = np.array([1000.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    tracker = _tracker_state(_FakeSpice(moon), target, 0.0, 2.5)
    assert_allclose(tracker[:3] - target[:3], [2.5, 0.0, 0.0], atol=1e-15)
    assert_allclose(tracker[3:], target[3:], atol=0.0)
    assert float(np.linalg.norm(tracker[:3] - target[:3])) == pytest.approx(2.5)


def test_shadow_intervals_refine_crossings() -> None:
    """阴影窗口按阈值跨越插值，含两段入影、出影与本影子窗口。"""
    times = np.arange(0.0, 11.0, 1.0)
    flux = np.array([1.0, 1.0, 0.5, 0.0, 0.0, 0.5, 1.0, 1.0, 0.5, 1.0, 1.0])
    intervals = _shadow_intervals(times, flux)
    assert len(intervals) == 2
    assert intervals[0].ingress_s == pytest.approx(1.0)
    assert intervals[0].egress_s == pytest.approx(6.0)
    assert intervals[0].duration_s == pytest.approx(5.0)
    assert intervals[0].equivalent_s == pytest.approx(3.0)
    assert intervals[0].min_flux == pytest.approx(0.0)
    assert intervals[1].ingress_s == pytest.approx(7.0)
    assert intervals[1].egress_s == pytest.approx(9.0)
    assert intervals[1].duration_s == pytest.approx(2.0)
    assert intervals[1].equivalent_s == pytest.approx(0.5)
    assert intervals[1].min_flux == pytest.approx(0.5)

    umbra = _shadow_intervals(times, flux, umbra=True)
    assert len(umbra) == 1
    assert umbra[0].ingress_s == pytest.approx(3.0)
    assert umbra[0].egress_s == pytest.approx(4.0)
    assert umbra[0].duration_s == pytest.approx(1.0)

    summary = _shadow_summary(times, flux)
    assert summary["intervals"] == 2
    assert summary["duration_s"] == pytest.approx(7.0)
    assert summary["equivalent_s"] == pytest.approx(3.5)
    assert summary["umbra_duration_s"] == pytest.approx(1.0)


@pytest.mark.parametrize(
    "argv",
    [
        ["--periods", "0"],
        ["--periods", "-1"],
        ["--target-area-to-mass", "0"],
        ["--target-area-to-mass", "-0.01"],
        ["--target-area-to-mass", "nan"],
        ["--tracker-area-to-mass", "0"],
        ["--shadow-step", "0"],
        ["--mission-separation-km", "0"],
        ["--atol", "1e-10"],
    ],
)
def test_parse_args_rejects_invalid_values(argv: list[str]) -> None:
    """非正周期、非正或非有限面质比、非正步长、非正间隔与 atol 都被拒绝。"""
    with pytest.raises(SystemExit):
        _parse_args(argv)


def test_shadow_intervals_keep_truncated_endpoint_flux() -> None:
    """全窗口半影的截断端点保留实际通量，等效时长按通量积分。"""
    intervals = _shadow_intervals([0.0, 600.0], [0.5, 0.5])

    assert len(intervals) == 1
    assert intervals[0].duration_s == pytest.approx(600.0)
    assert intervals[0].equivalent_s == pytest.approx(300.0)
    assert intervals[0].truncated_start
    assert intervals[0].truncated_end


def test_overlap_intervals_interpolate_without_interior_sample() -> None:
    """交集内没有采样时按组合通量插值，不把整段时长当作等效时长。"""
    left = [ShadowInterval(100.0, 500.0, 400.0, 200.0, 0.5, False, False)]
    right = [ShadowInterval(200.0, 400.0, 200.0, 100.0, 0.5, False, False)]

    overlaps = _overlap_intervals(
        left,
        right,
        np.array([0.0, 1000.0]),
        np.array([0.5, 0.5]),
    )

    assert len(overlaps) == 1
    assert overlaps[0].duration_s == pytest.approx(200.0)
    assert overlaps[0].equivalent_s == pytest.approx(100.0)
    assert overlaps[0].min_flux == pytest.approx(0.5)
