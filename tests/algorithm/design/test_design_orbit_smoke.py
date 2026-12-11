"""``design_orbit`` 编排入口的最小真实调用冒烟（ADR 0037 决策 2）。

选 ELFO 场景：无星历修正（``correction=None``），只经过先由经典根数做全摄动
传播、再做月心漂移分析的一段计算流程，是 ``design_orbit`` 最便宜的全流程
真实路径。最短弧段（约一个轨道周期）证明计算流程连通，返回类型符合约定，
不重复物理可行性穷举。长弧/多候选的冻结轨道集成覆盖已随全流程测试的清理
移除（见 ADR 0037 增补）。

本文件同时覆盖 LYAPUNOV CR3BP 初猜到 segmented 星历修正的真实路径。
"""

from __future__ import annotations

import numpy as np
import pytest
from kernel_helpers import requires_spice

from e2m2e.algorithm.design import design_orbit
from e2m2e.algorithm.design.tuning import CORRECTION_TOL_KM
from e2m2e.status import ConvergenceState
from tests.algorithm.design.conftest import make_design_request

pytestmark = [
    pytest.mark.orchestration,
    pytest.mark.spice,
    requires_spice,
]


def test_design_orbit_elfo_minimal_real_call():
    """最小 ELFO 真实调用：计算流程连通，返回类型符合约定（ELFO 无星历修正）。"""
    result = design_orbit(
        make_design_request(
            orbit_type="elliptical_lunar_frozen_orbit",
            semi_major_axis=3000.0,
            inclination=75.0,
            arg_of_pericenter=270.0,
            perilune_height=200.0,
            duration=14400.0,  # approx 1 个轨道周期（a=3000 km 绕月），最短有效弧段
            output_step=1200.0,
        )
    )
    assert result.orbit_type == "elliptical_lunar_frozen_orbit"
    assert result.cr3bp_orbit is None
    assert result.correction is None
    assert result.correction_method is None
    assert np.isnan(result.cr3bp_jacobi)
    assert result.initial_state.shape == (6,)
    assert len(result.ephemeris) > 0
    assert result.drift_e is not None
    assert result.moon_centric_elements is not None


def test_design_orbit_partial_perturbation_uses_design_defaults():
    """#985：部分字典缺 solar_radiation 与 coupling 时保持炮弹光压与关闭耦合。"""
    result = design_orbit(
        make_design_request(
            orbit_type="elliptical_lunar_frozen_orbit",
            semi_major_axis=3000.0,
            inclination=75.0,
            arg_of_pericenter=270.0,
            perilune_height=200.0,
            duration=14400.0,
            output_step=1200.0,
            perturbation={"tide": 0},
        )
    )
    types = [force["type"] for force in result.force_config["forces"]]
    assert "SolarRadiationPressure" in types
    assert "EcomSolarRadiationPressure" not in types
    earth_field = next(
        force
        for force in result.force_config["forces"]
        if force["type"] == "GravityField" and force["params"]["body"] == "EARTH"
    )
    assert earth_field["params"]["tide_mode"] == "none"


@pytest.mark.parametrize(
    ("orbit_type", "options", "orbit_class"),
    [
        (
            "low_earth_orbit",
            {
                "semi_major_axis": 6878.137,
                "eccentricity": 0.0,
                "inclination": 97.4017,
                "right_ascension_of_ascending_node": 0.0,
                "argument_of_perigee": 0.0,
                "true_anomaly": 0.0,
            },
            "low_earth_orbit",
        ),
        (
            "medium_earth_orbit",
            {
                "semi_major_axis": 26560.0,
                "eccentricity": 0.0,
                "inclination": 55.0,
                "right_ascension_of_ascending_node": 0.0,
                "argument_of_perigee": 0.0,
                "true_anomaly": 0.0,
            },
            "medium_earth_orbit",
        ),
        (
            "highly_elliptical_orbit",
            {
                "semi_major_axis": 26610.0,
                "eccentricity": 0.74,
                "inclination": 63.4349,
                "right_ascension_of_ascending_node": 0.0,
                "argument_of_perigee": 270.0,
                "true_anomaly": 0.0,
            },
            "highly_elliptical_orbit",
        ),
    ],
)
def test_design_orbit_earth_category_real_call(orbit_type, options, orbit_class):
    """近地三类各自可收敛，响应类别由传播星历实测。"""
    result = design_orbit(
        make_design_request(
            orbit_type=orbit_type,
            duration=86400.0,
            output_step=3600.0,
            **options,
        )
    )
    assert result.status is ConvergenceState.CONVERGED
    assert result.cr3bp_orbit is None
    assert np.isnan(result.cr3bp_jacobi)
    assert result.correction is None
    assert result.correction_method is None
    assert result.orbit_class == orbit_class
    assert len(result.ephemeris) > 1


def test_design_orbit_class_mismatch_warns():
    """实测类别与请求类型不同时只告警，不改写实测结果。"""
    from e2m2e.algorithm.design.design_orbit import _warn_if_orbit_class_differs

    with pytest.warns(UserWarning, match="传播后实测为"):
        _warn_if_orbit_class_differs("low_earth_orbit", "medium_earth_orbit")


# RO 的星历模块冒烟按 ADR 0037 归属 scripts/design_ro_ephemeris_smoke.py:
# tests/conftest.py 把 Rust rayon 固定为单线程, two_level 星历修正单线程实测
# >600 s(多线程独立进程实测 219 s), 超出 pytest 可容规模。
# Lyapunov 的星历模块冒烟：实测 46.23 s（debug 扩展、完整 CR3BP + segmented 计算流程）。
def test_design_orbit_lyapunov_ephemeris_correction_smoke():
    result = design_orbit(
        make_design_request(
            orbit_type="lyapunov",
            collinear_point=2,
            amplitude=12000.0,
            duration=1_270_000.0,
            output_step=7200.0,
        )
    )
    assert result.orbit_type == "lyapunov"
    assert result.cr3bp_orbit is not None
    assert result.correction is not None
    assert result.correction.status is ConvergenceState.CONVERGED
    assert result.correction.max_residual < CORRECTION_TOL_KM
    assert result.correction_method == "segmented"
    assert len(result.ephemeris) > 0


def test_design_orbit_lyapunov_l3_ephemeris_correction_smoke():
    """L3 Lyapunov 默认振幅的 segmented 修正收敛。"""
    # L3 默认时长就是一个周期，长弧修正不进默认套件（ADR 0037）。
    result = design_orbit(
        make_design_request(
            orbit_type="lyapunov",
            collinear_point=3,
            amplitude=10000.0,
            duration=2_400_000.0,
            output_step=7200.0,
        )
    )

    assert result.orbit_type == "lyapunov"
    assert result.cr3bp_orbit is not None
    assert result.correction is not None
    assert result.correction.status is ConvergenceState.CONVERGED
    assert result.correction.max_residual < CORRECTION_TOL_KM
    assert result.correction_method == "segmented"
    assert len(result.ephemeris) > 0


def test_design_orbit_dpo_default_rev_budget_smoke():
    """#841：DPO 默认请求按两圈折算时长，segmented 星历修正收敛。

    主族单圈成员周期约 3.33 天，默认两圈约 6.7 天。固定一年会把圈数推到
    110 圈，实测一小时未完成，见 ADR 0061 的复审修订。
    """
    result = design_orbit(
        make_design_request(orbit_type="direct_prograde_orbit", amplitude=20000.0)
    )
    assert result.correction is not None
    assert result.correction.status is ConvergenceState.CONVERGED
    assert result.correction.max_residual < CORRECTION_TOL_KM
    assert 6.0 < result.duration_day < 7.0
    assert len(result.ephemeris) > 0


def _taxonomy_labels(result):
    from e2m2e.algorithm.orbit_taxonomy import classify_orbit

    orbit = result.cr3bp_orbit
    assert orbit is not None
    return set(classify_orbit(orbit.states, orbit.times, mu=orbit.system.mu).canonical_labels)


def test_design_orbit_low_lunar_prograde_smoke():
    """#874：低月轨顺行缺省走 DPO 圈数预算与 segmented，分类为低顺行。"""
    result = design_orbit(
        make_design_request(orbit_type="low_lunar_orbit", amplitude=8000.0, phase=0.5001)
    )
    assert result.orbit_type == "low_lunar_orbit"
    assert result.correction is not None
    assert result.correction.status is ConvergenceState.CONVERGED
    assert result.correction.max_residual < CORRECTION_TOL_KM
    assert result.correction_method == "segmented"
    labels = _taxonomy_labels(result)
    assert labels
    assert labels <= {"low_prograde_eastern", "low_prograde_western"}


def test_design_orbit_low_lunar_retrograde_smoke():
    """#874：低月轨逆行沿用 DRO 的修正约定，修正方法为 two_level，分类为 low_retrograde。"""
    result = design_orbit(
        make_design_request(
            orbit_type="low_lunar_orbit",
            direction="retrograde",
            amplitude=8000.0,
            phase=0.5001,
            duration=864000.0,
        )
    )
    assert result.orbit_type == "low_lunar_orbit"
    assert result.correction is not None
    assert result.correction.status is ConvergenceState.CONVERGED
    assert result.correction.max_residual < CORRECTION_TOL_KM
    assert result.correction_method == "two_level"
    assert _taxonomy_labels(result) == {"low_retrograde"}


# L4/L5 三频李萨如的星历模块冒烟：30 天弧（约一个面内短周期名义周期）
# two_level 固定时刻打靶，conftest 把 rayon 固定为单线程时实测约 48 s 一例（ADR 0071）。
@pytest.mark.parametrize("orbit_type", ["l4", "l5"])
def test_design_orbit_triangular_lissajous_smoke(orbit_type):
    """#913：L4/L5 三频李萨如默认振幅经 two_level 固定时刻打靶收敛。"""
    result = design_orbit(
        make_design_request(
            orbit_type=orbit_type,
            amplitude_in=8000.0,
            amplitude_out=6000.0,
            phase_in=0.0,
            phase_out=0.0,
            duration=2_592_000.0,  # 30 天，约一个面内短周期名义周期
            output_step=7200.0,
        )
    )
    assert result.orbit_type == orbit_type
    assert result.status is ConvergenceState.CONVERGED
    assert result.cr3bp_orbit is not None
    assert np.isfinite(result.cr3bp_jacobi)
    assert result.initial_state.shape == (6,)
    assert result.correction is not None
    assert result.correction.status is ConvergenceState.CONVERGED
    assert result.correction.max_residual < CORRECTION_TOL_KM
    assert result.correction_method == "two_level"
    # 30 天弧按 7200 s 步长采样，共 361 个星历点
    assert len(result.ephemeris) == 361
    # 初猜锚定在三角点：L4 在 x 轴上方、L5 在下方，振幅扰动不改变象限
    synodic_y = float(result.ephemeris.synodic_position[0][1])
    assert (synodic_y > 0.0) if orbit_type == "l4" else (synodic_y < 0.0)
