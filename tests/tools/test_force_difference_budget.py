"""引力与行星力项差分预算脚本的低阶回归（#957）。

被测研究脚本为 ``scripts/research/force_difference_budget.py``。本文件用
解析二体、合成状态、力项配置与注入假星历系统的真实力模型检查差分加速度、
相对状态差、力项装配与命令行参数解析，不读 SPICE，也不依赖 Rust 扩展。
研究级长算例留在脚本。
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.force_difference_budget import (  # noqa: E402
    EpochSetup,
    _AccelerationContext,
    _collect_tasks,
    _json_payload,
    _rerun_command,
    _resolve_run_selection,
    _task_key,
    _term_degrees,
    _validate_rtol,
    build_budget_model,
    de_sitter_omega,
    default_terms,
    lense_thirring_acceleration,
    lvlh_radial_offset,
    point_mass_acceleration,
    relative_state_difference,
    relativistic_acceleration,
    schwarzschild_acceleration,
)

_MU_EARTH = 398600.4415
_SPEED_OF_LIGHT = 299792.458


class _FakeSystem:
    """供力模型装配测试使用的假星历系统，不查 SPICE。"""

    coordinate_system = object()
    origin = "EARTH"


class _FakeSpice:
    """只提供 GM 查询的假 SPICE 管理器。"""

    @staticmethod
    def get_gm(body: str) -> float:
        return 1.0


def _fake_system_factory(captured: dict[str, list[str]]):
    """返回记录天体列表并给出假系统的工厂。"""

    def factory(bodies: list[str], spice: object) -> _FakeSystem:
        captured["bodies"] = list(bodies)
        return _FakeSystem()

    return factory


def _epoch_setup(epoch: str, et0: float, separations=(1.0,)) -> EpochSetup:
    """构造用于任务键测试的最小历元。"""
    target = np.array([1.0, 0.0, 0.0, 0.0, 1.0, 0.0])
    trackers = {}
    for separation in separations:
        tracker = target.copy()
        tracker[0] += float(separation)
        trackers[float(separation)] = tracker
    return EpochSetup(
        epoch=epoch,
        et0=et0,
        time_unit_s=100.0,
        period_s=1000.0,
        target_j2000=target,
        trackers_j2000=trackers,
        characteristic_length_km=1.0,
    )


@pytest.mark.orchestration
def test_point_mass_acceleration_is_inverse_square_and_points_inward() -> None:
    """点质量加速度指向中心，量级为 mu/r^2。"""
    state = np.array([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0])
    acceleration = point_mass_acceleration(state, _MU_EARTH)

    assert acceleration[0] < 0.0
    assert acceleration[1] == pytest.approx(0.0, abs=1e-15)
    assert np.linalg.norm(acceleration) == pytest.approx(_MU_EARTH / 7000.0**2, rel=1e-14)


@pytest.mark.orchestration
def test_point_mass_radial_differential_is_twice_the_transverse_value() -> None:
    """径向间隔的潮汐差分约为横向的两倍，并与间隔成线性。"""
    radius = 70000.0
    state = np.array([radius, 0.0, 0.0, 0.0, 1.0, 0.0])
    radial_ratios = []
    for separation in (0.1, 1.0, 10.0):
        radial = state.copy()
        radial[0] += separation
        diff = point_mass_acceleration(state, _MU_EARTH) - point_mass_acceleration(
            radial, _MU_EARTH
        )
        expected = 2.0 * _MU_EARTH * separation / radius**3
        assert np.linalg.norm(diff) == pytest.approx(expected, rel=5e-4)
        radial_ratios.append(np.linalg.norm(diff) / separation)

    transverse = state.copy()
    transverse[1] += 1.0
    transverse_diff = point_mass_acceleration(state, _MU_EARTH) - point_mass_acceleration(
        transverse, _MU_EARTH
    )
    expected_transverse = _MU_EARTH / radius**3
    assert np.linalg.norm(transverse_diff) == pytest.approx(expected_transverse, rel=1e-4)
    assert radial_ratios[1] / np.linalg.norm(transverse_diff) == pytest.approx(2.0, rel=5e-4)


@pytest.mark.orchestration
def test_lvlh_radial_offset_follows_the_moon_to_target_direction() -> None:
    """追踪器偏移沿月球指向目标的径向，量级等于给定间隔。"""
    target = np.array([116674.0, 230428.0, 137954.0, -1.279, 0.497, 0.223])
    moon = np.array([144256.0, 289611.0, 160171.0, -1.004, 0.384, 0.172])
    radial = (target[:3] - moon[:3]) / np.linalg.norm(target[:3] - moon[:3])
    tracker = lvlh_radial_offset(target, moon, 10.0)

    assert np.linalg.norm(tracker[:3] - target[:3]) == pytest.approx(10.0, rel=1e-12)
    assert np.dot(tracker[:3] - target[:3], radial) == pytest.approx(10.0, rel=1e-12)
    np.testing.assert_allclose(tracker[3:], target[3:])


@pytest.mark.orchestration
def test_relative_state_difference_cancels_common_translation() -> None:
    """两组轨迹共有的平移在相对状态差中抵消，只剩相对偏移。"""
    target_reference = np.array([1.0, 2.0, 3.0, 0.1, 0.2, 0.3])
    tracker_reference = target_reference + np.array([0.0, 0.01, 0.0, 0.0, 0.0, 0.0])
    common = np.array([5.0, -3.0, 2.0, 0.01, -0.02, 0.03])
    target_variant = target_reference + common
    tracker_variant = tracker_reference + common
    position, velocity, difference = relative_state_difference(
        target_reference, tracker_reference, target_variant, tracker_variant
    )

    assert position == pytest.approx(0.0, abs=1e-15)
    assert velocity == pytest.approx(0.0, abs=1e-12)
    np.testing.assert_allclose(difference, np.zeros(6), atol=1e-15)

    tracker_variant = tracker_variant + np.array([0.002, 0.0, 0.0, 0.0, 0.0, 1e-6])
    position, velocity, difference = relative_state_difference(
        target_reference, tracker_reference, target_variant, tracker_variant
    )
    assert position == pytest.approx(0.002)
    assert velocity == pytest.approx(1e-3)
    assert difference[0] == pytest.approx(0.002)
    assert difference[5] == pytest.approx(1e-6)


@pytest.mark.orchestration
def test_schwarzschild_acceleration_matches_radial_formula() -> None:
    """Schwarzschild 项在 r 垂直 v 时沿径向，量级与公式一致。"""
    radius = 7000.0
    speed = 7.5
    state = np.array([radius, 0.0, 0.0, 0.0, speed, 0.0])
    acceleration = schwarzschild_acceleration(state, _MU_EARTH, c=_SPEED_OF_LIGHT)
    expected = (
        _MU_EARTH
        / (_SPEED_OF_LIGHT**2 * radius**3)
        * (4.0 * _MU_EARTH / radius - speed**2)
        * radius
    )

    assert acceleration[0] == pytest.approx(expected, rel=1e-14)
    assert acceleration[0] > 0.0
    assert acceleration[1] == pytest.approx(0.0, abs=1e-30)
    assert acceleration[2] == pytest.approx(0.0, abs=1e-30)


@pytest.mark.orchestration
def test_lense_thirring_acceleration_is_zero_without_angular_momentum() -> None:
    """角动量为零时 LT 加速度为零，非零角动量给出垂直速度的分量。"""
    state = np.array([7000.0, 1000.0, 2000.0, 1.0, 7.0, 0.5])
    zero = lense_thirring_acceleration(state, _MU_EARTH, np.zeros(3), c=_SPEED_OF_LIGHT)
    np.testing.assert_allclose(zero, np.zeros(3), atol=0.0)

    angular_momentum = np.array([0.0, 0.0, 1000.0])
    acceleration = lense_thirring_acceleration(
        state, _MU_EARTH, angular_momentum, c=_SPEED_OF_LIGHT
    )
    position = state[:3]
    velocity = state[3:]
    radius = np.linalg.norm(position)
    scale = 2.0 * _MU_EARTH / (_SPEED_OF_LIGHT**2 * radius**3)
    coupling = 3.0 / radius**2 * np.dot(position, angular_momentum)
    expected = scale * (
        coupling * np.cross(position, velocity) + np.cross(velocity, angular_momentum)
    )
    np.testing.assert_allclose(acceleration, expected, rtol=1e-14)
    assert np.linalg.norm(acceleration) > 0.0


@pytest.mark.orchestration
def test_de_sitter_omega_and_acceleration_are_perpendicular_to_velocity() -> None:
    """de Sitter 角速度按两体质心状态构造，加速度垂直航天器速度。"""
    central = np.array([1.5e8, 0.0, 0.0, 0.0, 30.0, 0.0])
    primary = np.zeros(6)
    mu_primary = 1.32712440018e11
    omega = de_sitter_omega(central, primary, mu_primary, c=_SPEED_OF_LIGHT)
    expected_omega = np.array([0.0, 0.0, 1.5 * 30.0 * mu_primary / (_SPEED_OF_LIGHT**2 * 1.5e8**2)])
    np.testing.assert_allclose(omega, expected_omega, rtol=1e-14)

    state = np.array([7000.0, 0.0, 0.0, 0.0, 7.5, 0.0])
    acceleration = relativistic_acceleration(
        state,
        mu_central=_MU_EARTH,
        enable_schwarzschild=False,
        enable_lense_thirring=False,
        enable_de_sitter=True,
        mu_primary=mu_primary,
        central_state_barycentric=central,
        primary_state_barycentric=primary,
        c=_SPEED_OF_LIGHT,
    )
    np.testing.assert_allclose(acceleration, 2.0 * np.cross(omega, state[3:]), rtol=1e-14)
    assert np.dot(acceleration, state[3:]) == pytest.approx(0.0, abs=1e-25)


@pytest.mark.orchestration
def test_relativistic_acceleration_sums_the_enabled_branches() -> None:
    """三项相对论加速度按开关求和。"""
    state = np.array([7000.0, 1000.0, 2000.0, 1.0, 7.0, 0.5])
    angular_momentum = np.array([0.0, 0.0, 1000.0])
    central = np.array([1.5e8, 0.0, 0.0, 0.0, 30.0, 0.0])
    primary = np.zeros(6)
    mu_primary = 1.32712440018e11
    common = {
        "mu_central": _MU_EARTH,
        "mu_primary": mu_primary,
        "angular_momentum": angular_momentum,
        "central_state_barycentric": central,
        "primary_state_barycentric": primary,
        "c": _SPEED_OF_LIGHT,
    }
    total = relativistic_acceleration(state, **common)
    schwarzschild = relativistic_acceleration(
        state,
        **common,
        enable_lense_thirring=False,
        enable_de_sitter=False,
    )
    lense_thirring = relativistic_acceleration(
        state,
        **common,
        enable_schwarzschild=False,
        enable_de_sitter=False,
    )
    de_sitter = relativistic_acceleration(
        state,
        **common,
        enable_schwarzschild=False,
        enable_lense_thirring=False,
    )
    np.testing.assert_allclose(total, schwarzschild + lense_thirring + de_sitter, rtol=1e-14)


@pytest.mark.orchestration
def test_term_configs_switch_only_the_requested_force() -> None:
    """力项配置只改目标项，固体潮与月球降阶符合报告里的定义。"""
    terms = {term.key: term for term in default_terms()}

    assert terms["earth_non_spherical_10"].variant_config(1) == {"earth_degree": 10}
    assert terms["earth_non_spherical_10"].reference_config(1) == {}
    assert terms["earth_non_spherical_60"].variant_config(10) == {"earth_degree": 60}
    assert terms["moon_non_spherical_360"].variant_config(1) == {"moon_degree": 360}
    assert terms["moon_non_spherical_360"].variant_config(10) == {"moon_degree": 60}
    assert terms["moon_non_spherical_60"].variant_config(10) == {"moon_degree": 60}
    assert terms["earth_solid_tide"].variant_config(1) == {
        "earth_degree": 10,
        "earth_tide": True,
    }
    assert terms["earth_solid_tide"].reference_config(1) == {"earth_degree": 10}
    assert terms["moon_solid_tide"].variant_config(1) == {
        "moon_degree": 360,
        "moon_tide": True,
    }
    assert terms["moon_solid_tide"].variant_config(10) == {
        "moon_degree": 60,
        "moon_tide": True,
    }
    assert terms["moon_solid_tide"].reference_config(10) == {"moon_degree": 60}
    assert terms["venus"].variant_config(1) == {"extra_bodies": ("VENUS",)}
    assert terms["jupiter"].variant_config(1) == {"extra_bodies": ("JUPITER",)}
    assert terms["relativity"].variant_config(10) == {"relativity": True}
    assert terms["relativity"].reference_config(10) == {}


@pytest.mark.orchestration
def test_degree_for_period_selects_the_configured_degree() -> None:
    """月球非球形与月球固体潮按弧长选择 360 或 60 阶。"""
    terms = {term.key: term for term in default_terms()}
    moon_field = terms["moon_non_spherical_360"]
    assert moon_field.degree_for(1) == 360
    assert moon_field.degree_for(10) == 60
    assert moon_field.degree == 360
    with pytest.raises(ValueError, match="1 与 10"):
        moon_field.degree_for(2)


@pytest.mark.orchestration
def test_term_degrees_separate_acceleration_and_state_difference() -> None:
    """加速度阶次与状态差阶次分开记录，月球固体潮在十周期不同。"""
    terms = {term.key: term for term in default_terms()}

    assert _term_degrees(terms["earth_non_spherical_10"], 10) == (10, 10)
    assert _term_degrees(terms["moon_non_spherical_360"], 1) == (360, 360)
    assert _term_degrees(terms["moon_non_spherical_360"], 10) == (360, 60)
    assert _term_degrees(terms["moon_non_spherical_60"], 10) == (60, 60)
    assert _term_degrees(terms["moon_solid_tide"], 1) == (360, 360)
    assert _term_degrees(terms["moon_solid_tide"], 10) == (360, 60)


@pytest.mark.orchestration
def test_json_payload_records_separate_degrees_and_distinct_separation_keys() -> None:
    """JSON 排序分开记录加速度与状态差阶次，近邻间隔键不合并。"""
    separations = (1.0, 1.0000001)
    setup = _epoch_setup("epoch", 100.0, separations=separations)
    terms = tuple(term for term in default_terms() if term.key == "moon_solid_tide")
    periods = (10,)
    acceleration = {
        (setup.epoch, "moon_solid_tide"): {
            "absolute_m_s2": 1.0e-12,
            "differential_m_s2": {separation: 2.0e-16 for separation in separations},
        }
    }
    state_differences = {}
    noise = {}
    for separation in separations:
        state_differences[(setup.epoch, "moon_solid_tide", separation)] = {
            10: {
                "position_km": 1.0e-2,
                "velocity_m_s": 1.0e-5,
                "noise_ratio": 0.5,
                "below_noise": True,
            }
        }
        noise[(setup.epoch, separation)] = {10: {"position_km": 1.0e-3, "velocity_m_s": 1.0e-6}}
    payload = _json_payload(
        setups=[setup],
        terms=terms,
        separations_km=separations,
        periods=periods,
        acceleration=acceleration,
        state_differences=state_differences,
        noise=noise,
        config={"rtol": 1.234e-12, "quick": False},
        elapsed_s=0.0,
    )

    ranking = payload["ranking"][setup.epoch]
    assert set(ranking) == {"1.0", "1.0000001"}
    entry = ranking["1.0"][0]
    assert entry["key"] == "moon_solid_tide"
    assert entry["acceleration_degree"] == 360
    assert entry["state_difference_degree"] == 60
    assert entry["state_difference"]["periods"] == 10
    assert set(payload["noise"]) == {"1.0", "1.0000001"}
    term_payload = payload["terms"][0]
    assert set(term_payload["state_difference"]) == {"1.0", "1.0000001"}


@pytest.mark.orchestration
def test_periods_are_restricted_to_one_and_ten() -> None:
    """CLI 弧长只接受 1 与 10，其它正整数在解析阶段拒绝。"""
    separations, periods = _resolve_run_selection(
        quick=False, separations_arg=None, periods_arg="1,10"
    )
    assert separations == (0.1, 1.0, 10.0)
    assert periods == (1, 10)

    for value in ("2", "20", "1,5"):
        with pytest.raises(ValueError, match="1 与 10"):
            _resolve_run_selection(quick=False, separations_arg=None, periods_arg=value)


@pytest.mark.orchestration
def test_rtol_rejects_non_positive_or_non_finite_values() -> None:
    """rtol 必须是正有限值，nan 与 inf 在解析阶段拒绝。"""
    assert _validate_rtol(1e-12) == pytest.approx(1e-12)
    for value in (0.0, -1e-12, float("nan"), float("inf"), float("-inf")):
        with pytest.raises(ValueError, match="正有限值"):
            _validate_rtol(value)


@pytest.mark.orchestration
def test_invalid_state_shapes_are_rejected() -> None:
    """形状不是 (6,) 的状态直接报错，不做静默截断。"""
    with pytest.raises(ValueError, match="形状"):
        point_mass_acceleration(np.zeros(3), _MU_EARTH)
    with pytest.raises(ValueError, match="形状"):
        schwarzschild_acceleration(np.zeros(5), _MU_EARTH)
    with pytest.raises(ValueError, match="形状"):
        relative_state_difference(np.zeros(5), np.zeros(6), np.zeros(6), np.zeros(6))
    with pytest.raises(ValueError, match="形状"):
        lense_thirring_acceleration(np.zeros(6), _MU_EARTH, np.zeros(2))


@pytest.mark.orchestration
def test_task_key_includes_epoch_state_and_duration() -> None:
    """键包含历元、初始状态与实际时长，任一变化都给出不同键。"""
    config = {"moon_degree": 60}
    state = np.array([1.0, 0.0, 0.0, 0.0, 1.0, 0.0])
    base = _task_key(config, 1e-12, 1000.0, state, 100.0)
    other_epoch = _task_key(config, 1e-12, 1000.0, state, 200.0)
    other_duration = _task_key(config, 1e-12, 2000.0, state, 100.0)
    other_state = _task_key(config, 1e-12, 1000.0, state + np.array([1e-7, 0, 0, 0, 0, 0]), 100.0)

    assert base != other_epoch
    assert base != other_duration
    assert base != other_state
    assert base == _task_key(dict(config), 1e-12, 1000.0, state.copy(), 100.0)
    assert base[-1] == pytest.approx(100.0)


@pytest.mark.orchestration
def test_multi_epoch_tasks_do_not_share_keys() -> None:
    """两个历元的传播任务键集合不相交，避免结果字典互相覆盖。"""
    setup_a = _epoch_setup("epoch-a", 100.0)
    setup_b = _epoch_setup("epoch-b", 200.0)
    tasks_a = _collect_tasks(setup_a, (1.0,), (1,), default_terms(), rtol=1e-12)
    tasks_b = _collect_tasks(setup_b, (1.0,), (1,), default_terms(), rtol=1e-12)
    keys_a = {task.key for task in tasks_a}
    keys_b = {task.key for task in tasks_b}

    assert len(keys_a) == len(tasks_a)
    assert len(keys_b) == len(tasks_b)
    assert keys_a.isdisjoint(keys_b)
    assert all(task.et0 == pytest.approx(100.0) for task in tasks_a)
    assert all(task.et0 == pytest.approx(200.0) for task in tasks_b)


@pytest.mark.orchestration
def test_nearby_separations_produce_distinct_task_keys() -> None:
    """近邻间隔即使按 :g 显示相同，也要凭初始状态得到不同键。"""
    separations = (1.0, 1.0000001)
    setup = _epoch_setup("epoch", 100.0, separations=separations)
    tasks = _collect_tasks(setup, separations, (1,), default_terms(), rtol=1e-12)
    keys = [task.key for task in tasks]

    assert len(keys) == len(set(keys))
    tracker_states = {task.state for task in tasks if task.state != tuple(setup.target_j2000)}
    assert len(tracker_states) == 2
    assert separations[0] != separations[1]


@pytest.mark.orchestration
def test_quick_keeps_explicit_periods_and_separations() -> None:
    """quick 只改缺省值，用户显式给出的间隔与弧长保持不变。"""
    separations, periods = _resolve_run_selection(
        quick=True, separations_arg="0.1,10", periods_arg="10"
    )
    assert separations == (0.1, 10.0)
    assert periods == (10,)

    separations, periods = _resolve_run_selection(
        quick=True, separations_arg=None, periods_arg=None
    )
    assert separations == (1.0,)
    assert periods == (1,)

    separations, periods = _resolve_run_selection(
        quick=False, separations_arg=None, periods_arg=None
    )
    assert separations == (0.1, 1.0, 10.0)
    assert periods == (1, 10)

    with pytest.raises(ValueError, match="正有限数"):
        _resolve_run_selection(quick=True, separations_arg="0", periods_arg=None)


@pytest.mark.orchestration
def test_separations_reject_non_finite_values() -> None:
    """间隔必须是正有限数，nan 与 inf 在解析阶段拒绝。"""
    for value in ("nan", "inf", "-inf", "0", "-1"):
        with pytest.raises(ValueError, match="正有限数"):
            _resolve_run_selection(quick=False, separations_arg=value, periods_arg=None)


@pytest.mark.orchestration
def test_rerun_command_reflects_quick_and_actual_arguments() -> None:
    """复跑命令包含 quick 模式与实际间隔、弧长、容差。"""
    setups = [_epoch_setup("2026-01-01T00:00:00", 0.0)]
    quick_config = {"rtol": 1e-12, "quick": True}
    command = _rerun_command(quick_config, setups, (1.0,), (1,))
    assert "--quick" in command
    assert "--epochs 2026-01-01T00:00:00" in command
    assert "--separations 1.0" in command
    assert "--periods 1" in command
    assert "--rtol 1e-12" in command

    full_config = {"rtol": 2e-13, "quick": False}
    command = _rerun_command(full_config, setups, (0.1, 1.0, 10.0), (1, 10))
    assert "--quick" not in command
    assert "--separations 0.1,1.0,10.0" in command
    assert "--periods 1,10" in command
    assert "--rtol 2e-13" in command


@pytest.mark.orchestration
def test_rerun_command_preserves_float_precision() -> None:
    """复跑命令用往返格式记录近邻间隔与非默认容差。"""
    setups = [_epoch_setup("2026-01-01T00:00:00", 0.0)]
    command = _rerun_command(
        {"rtol": 1.234e-12, "quick": False},
        setups,
        (1.0, 1.0000001),
        (1, 10),
    )

    assert "--separations 1.0,1.0000001" in command
    assert "--rtol 1.234e-12" in command


@pytest.mark.orchestration
def test_build_budget_model_assembles_moon_field_with_indirect_term() -> None:
    """月球球谐装配为重力场加间接项，不再保留月球第三体。"""
    from e2m2e.algorithm.forces import GravityField, IndirectTerm, ThirdBodyGravity

    captured: dict[str, list[str]] = {}
    model = build_budget_model(
        object(),
        moon_degree=60,
        system_factory=_fake_system_factory(captured),
    )
    gravity = [force for force in model.forces if isinstance(force, GravityField)]
    indirect = [force for force in model.forces if isinstance(force, IndirectTerm)]
    third_body = [force for force in model.forces if isinstance(force, ThirdBodyGravity)]

    assert [(force.body, force.degree, force.tide_mode) for force in gravity] == [
        ("MOON", 60, "none")
    ]
    assert [force.body for force in indirect] == ["MOON"]
    assert [force.body for force in third_body] == ["SUN"]
    assert captured["bodies"] == ["EARTH", "MOON", "SUN"]

    config = model.to_config()
    types = [entry["type"] for entry in config["forces"]]
    assert types.count("GravityField") == 1
    assert types.count("IndirectTerm") == 1
    assert types.count("ThirdBodyGravity") == 1


@pytest.mark.orchestration
def test_build_budget_model_applies_tide_switches() -> None:
    """地球与月球固体潮只接到各自的球谐场，月球场仍带间接项。"""
    from e2m2e.algorithm.forces import GravityField, IndirectTerm

    earth_model = build_budget_model(
        object(),
        earth_degree=10,
        earth_tide=True,
        system_factory=_fake_system_factory({}),
    )
    earth_gravity = [force for force in earth_model.forces if isinstance(force, GravityField)]
    assert [(force.body, force.degree, force.tide_mode) for force in earth_gravity] == [
        ("EARTH", 10, "solid")
    ]
    assert not any(isinstance(force, IndirectTerm) for force in earth_model.forces)

    moon_model = build_budget_model(
        object(),
        moon_degree=60,
        moon_tide=True,
        system_factory=_fake_system_factory({}),
    )
    moon_gravity = [force for force in moon_model.forces if isinstance(force, GravityField)]
    assert [(force.body, force.degree, force.tide_mode) for force in moon_gravity] == [
        ("MOON", 60, "solid")
    ]
    assert [force.body for force in moon_model.forces if isinstance(force, IndirectTerm)] == [
        "MOON"
    ]


@pytest.mark.orchestration
def test_acceleration_context_uses_the_same_gravity_files_and_tide_modes() -> None:
    """逐点加速度求值与力模型装配使用同一重力文件与潮汐开关。"""
    from pathlib import Path

    context = _AccelerationContext(_FakeSpice(), _FakeSystem())
    earth = context.field("EARTH", 10, True)
    moon = context.field("MOON", 60, True)

    assert (earth.body, earth.degree, earth.tide_mode) == ("EARTH", 10, "solid")
    assert Path(str(earth.gravity_file)).name == "EGM96.cof"
    assert (moon.body, moon.degree, moon.tide_mode) == ("MOON", 60, "solid")
    assert moon.gravity_file is None


@pytest.mark.orchestration
def test_build_budget_model_adds_third_body_and_relativity() -> None:
    """额外第三体进入力列表与天体列表，相对论取地心与太阳主天体。"""
    from e2m2e.algorithm.forces import (
        PointMassGravity,
        RelativisticCorrection,
        ThirdBodyGravity,
    )

    captured: dict[str, list[str]] = {}
    model = build_budget_model(
        object(),
        extra_bodies=("VENUS",),
        relativity=True,
        system_factory=_fake_system_factory(captured),
    )
    point_mass = [force for force in model.forces if isinstance(force, PointMassGravity)]
    third_body = [force for force in model.forces if isinstance(force, ThirdBodyGravity)]
    relativity = [force for force in model.forces if isinstance(force, RelativisticCorrection)]

    assert [force.body for force in point_mass] == ["EARTH"]
    assert [force.body for force in third_body] == ["MOON", "SUN", "VENUS"]
    assert len(relativity) == 1
    assert relativity[0].central_body == "EARTH"
    assert relativity[0].primary_body == "SUN"
    assert captured["bodies"] == ["EARTH", "MOON", "SUN", "VENUS"]


@pytest.mark.orchestration
def test_build_budget_model_rejects_invalid_combinations() -> None:
    """潮汐开关缺少对应阶次或额外天体取原点时直接报错。"""
    factory = _fake_system_factory({})
    with pytest.raises(ValueError, match="earth_tide"):
        build_budget_model(object(), earth_degree=0, earth_tide=True, system_factory=factory)
    with pytest.raises(ValueError, match="moon_tide"):
        build_budget_model(object(), moon_degree=0, moon_tide=True, system_factory=factory)
    with pytest.raises(ValueError, match="EARTH"):
        build_budget_model(object(), extra_bodies=("EARTH",), system_factory=factory)
