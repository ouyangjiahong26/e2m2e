"""valid_ranges 输出测试（ADR 0014 决策 8 请求侧，#620）：键集完整性、
与校验器同源、离散选项。"""

from __future__ import annotations

import pytest
from pydantic import ValidationError

from e2m2e.api.facade import Facade, mcp_tools, tool_inventory
from e2m2e.api.models import (
    DesignOrbitRequest,
    FamilyGenerationRequest,
    RangeSpec,
)
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.interface


class TestValidRangesResponse:
    def test_design_orbit_covers_all_types_and_lissajous_points(self):
        response = Facade().valid_ranges()
        expected_keys = {
            orbit_type if point is None else f"{orbit_type}_L{point}"
            for orbit_type, point in DesignOrbitRequest.valid_range_contexts()
        }
        assert set(response.design_orbit) == expected_keys
        # LISSAJOUS 逐点拆分：L1/L2 共用 7600 km 包络，L3 独立放宽到 100000 km
        assert response.design_orbit["lissajous_L1"]["amplitude_in"].maximum == 7600.0
        assert response.design_orbit["lissajous_L2"]["amplitude_in"].maximum == 7600.0
        assert response.design_orbit["lissajous_L3"]["amplitude_in"].maximum == 100000.0
        # LYAPUNOV 逐点拆分：L1/L2 共用 60000 km，L3 独立放宽到 95000 km
        assert response.design_orbit["lyapunov"]["amplitude"].maximum == 60000.0
        assert response.design_orbit["lyapunov_L3"]["amplitude"].maximum == 95000.0

    def test_earth_orbit_windows_and_units(self):
        response = Facade().valid_ranges()
        expected = {
            "low_earth_orbit": (6578.137, 8378.137),
            "medium_earth_orbit": (7478.138, 50000.0),
            "highly_elliptical_orbit": (8770.85, 50000.0),
        }
        for orbit_type, (minimum, maximum) in expected.items():
            section = response.design_orbit[orbit_type]
            assert set(section) == {"semi_major_axis", "eccentricity", "inclination"}
            assert (section["semi_major_axis"].minimum, section["semi_major_axis"].maximum) == (
                minimum,
                maximum,
            )
            assert section["semi_major_axis"].unit == "km"
            assert section["inclination"].unit == "deg"
            assert section["eccentricity"].unit is None
            source = DesignOrbitRequest.valid_ranges(orbit_type)
            assert section["eccentricity"].minimum == source["eccentricity"].minimum
            assert section["eccentricity"].maximum == source["eccentricity"].maximum
        assert response.design_orbit["low_earth_orbit"]["eccentricity"].maximum_inclusive is False
        assert (
            response.design_orbit["medium_earth_orbit"]["eccentricity"].maximum_inclusive is False
        )
        assert response.design_orbit["highly_elliptical_orbit"]["eccentricity"].minimum == 0.25

    def test_ro_resonance_domains(self):
        """#862：RO 键存在且共振比/振幅包络与设计校验器同源。"""
        response = Facade().valid_ranges()
        ro = response.design_orbit["resonant_orbit"]
        assert (ro["amplitude"].minimum, ro["amplitude"].maximum) == (145000.0, 700000.0)
        assert (ro["resonance_p"].minimum, ro["resonance_p"].maximum) == (1, 4)
        assert ro["resonance_p"].unit is None  # 计数值，无单位
        # 族生成侧：RO 不带平动点，包络与设计侧一致，方向为离散选项
        family_ro = response.family_generation_ranges["resonant_orbit"]
        assert "libration_point" not in family_ro
        assert family_ro["min_amplitude_km"].minimum == 145000.0
        assert response.family_generation_options["resonant_orbit"] == {
            "resonance_direction": ["prograde", "retrograde"],
            "sampling_mode": ["natural-x0"],
        }

    def test_design_orbit_ranges_match_validator_source(self):
        response = Facade().valid_ranges()
        expected = DesignOrbitRequest.valid_ranges("halo", collinear_point=2)["amplitude"]
        got = response.design_orbit["halo_L2"]["amplitude"]
        assert isinstance(got, RangeSpec)
        assert (got.minimum, got.maximum) == (expected.minimum, expected.maximum)
        # 开闭语义随源携带：amplitude_out 全局下界为开区间
        global_out = response.design_orbit["dro"]["amplitude_out"]
        assert global_out.minimum == 0.0
        assert global_out.minimum_inclusive is False

    def test_nrho_perilune_and_halo_amplitude_domains(self):
        response = Facade().valid_ranges()
        # design_orbit 侧：NRHO 近月高上限与族生成的 40000 km 一致。HALO 振幅按平动点
        # 分别限定，L1 止于固定 z0 延拓安全上界 26908 km、L2 放宽到 ±77000 km（#643 探测边界）
        nrho = response.design_orbit["nrho"]["perilune_height"]
        assert (nrho.minimum, nrho.maximum) == (100.0, 40000.0)
        halo_l1 = response.design_orbit["halo_L1"]["amplitude"]
        assert (halo_l1.minimum, halo_l1.maximum) == (-26908.0, 26908.0)
        halo_l2 = response.design_orbit["halo_L2"]["amplitude"]
        assert (halo_l2.minimum, halo_l2.maximum) == (-77000.0, 77000.0)
        # 族生成侧能力边界不动：HALO 按平动点固定 z0 延拓安全上界收紧（L2=57660），NRHO 上限 40000
        family_halo = response.family_generation_ranges["halo_L2"]["max_amplitude_km"]
        assert (family_halo.minimum, family_halo.maximum) == (-57660.0, 57660.0)
        family_nrho = response.family_generation_ranges["nrho_L2"]["perilune_height_max_km"]
        assert (family_nrho.minimum, family_nrho.maximum) == (1000.0, 40000.0)

    def test_dro_envelopes_split_between_design_and_family(self):
        """#838 / #840：DRO 族生成与轨道设计的振幅包络分别标定，不共用一个常量。"""
        response = Facade().valid_ranges()
        design_dro = response.design_orbit["dro"]["amplitude"]
        assert (design_dro.minimum, design_dro.maximum) == (1737.0, 200000.0)
        family_min = response.family_generation_ranges["dro"]["min_amplitude_km"]
        family_max = response.family_generation_ranges["dro"]["max_amplitude_km"]
        assert (family_min.minimum, family_min.maximum) == (1737.0, 480000.0)
        assert (family_max.minimum, family_max.maximum) == (1737.0, 480000.0)
        # 与请求校验器同源，边界之外仍被拒绝
        assert DesignOrbitRequest.valid_ranges("dro")["amplitude"].maximum == 200000.0
        design = DesignOrbitRequest(orbit_type="dro", amplitude=200000.0)
        assert design.amplitude == 200000.0
        with pytest.raises(ValidationError, match="amplitude"):
            DesignOrbitRequest(orbit_type="dro", amplitude=200000.1)
        assert FamilyGenerationRequest.valid_ranges("dro")["max_amplitude_km"].maximum == 480000.0
        family = FamilyGenerationRequest(
            orbit_type="dro", min_amplitude_km=150000.0, max_amplitude_km=480000.0
        )
        assert (family.min_amplitude_km, family.max_amplitude_km) == (150000.0, 480000.0)
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            FamilyGenerationRequest(orbit_type="dro", max_amplitude_km=480000.1)

    def test_dpo_design_envelope_matches_validator_source(self):
        """#841：DPO 设计上界 27000 km 是从请求到响应实测可达的点，与请求校验同源。"""
        response = Facade().valid_ranges()
        design_direct_prograde_orbit = response.design_orbit["direct_prograde_orbit"]["amplitude"]
        assert (design_direct_prograde_orbit.minimum, design_direct_prograde_orbit.maximum) == (
            1737.0,
            27000.0,
        )
        assert (
            DesignOrbitRequest.valid_ranges("direct_prograde_orbit")["amplitude"].maximum == 27000.0
        )
        assert (
            DesignOrbitRequest(orbit_type="direct_prograde_orbit", amplitude=27000.0).amplitude
            == 27000.0
        )
        with pytest.raises(ValidationError, match="amplitude"):
            DesignOrbitRequest(orbit_type="direct_prograde_orbit", amplitude=27000.1)

    def test_dpo_family_envelope_is_calibrated_separately(self):
        """DPO 族生成包络由 CR3BP 主族单圈行走标定，不复用设计侧 27000 km。"""
        response = Facade().valid_ranges()
        family_min = response.family_generation_ranges["direct_prograde_orbit"]["min_amplitude_km"]
        family_max = response.family_generation_ranges["direct_prograde_orbit"]["max_amplitude_km"]
        assert (family_min.minimum, family_min.maximum) == (1737.0, 27500.0)
        assert (family_max.minimum, family_max.maximum) == (1737.0, 27500.0)
        assert "libration_point" not in response.family_generation_ranges["direct_prograde_orbit"]
        assert (
            FamilyGenerationRequest.valid_ranges("direct_prograde_orbit")[
                "max_amplitude_km"
            ].maximum
            == 27500.0
        )
        family = FamilyGenerationRequest(
            orbit_type="direct_prograde_orbit", min_amplitude_km=20000.0, max_amplitude_km=27500.0
        )
        assert (family.min_amplitude_km, family.max_amplitude_km) == (20000.0, 27500.0)
        assert family.continuation_direction == "decrease-x0"
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            FamilyGenerationRequest(orbit_type="direct_prograde_orbit", max_amplitude_km=27500.1)

    def test_low_lunar_envelopes_split_between_design_and_family(self):
        """#874：低月轨设计包络与族生成包络分别标定，离散选项含方向与固定采样规则。"""
        response = Facade().valid_ranges()
        design = response.design_orbit["low_lunar_orbit"]["amplitude"]
        assert (design.minimum, design.maximum) == (5500.0, 11400.0)
        family_min = response.family_generation_ranges["low_lunar_orbit"]["min_amplitude_km"]
        family_max = response.family_generation_ranges["low_lunar_orbit"]["max_amplitude_km"]
        assert (family_min.minimum, family_min.maximum) == (2100.0, 11400.0)
        assert (family_max.minimum, family_max.maximum) == (2100.0, 11400.0)
        assert "libration_point" not in response.family_generation_ranges["low_lunar_orbit"]
        assert response.family_generation_options["low_lunar_orbit"] == {
            "direction": ["prograde", "retrograde"],
            "sampling_mode": ["natural-x0"],
        }
        # 与请求校验器同源：边界取证就是模型实际接受的值
        assert (
            DesignOrbitRequest(orbit_type="low_lunar_orbit", amplitude=5500.0).amplitude == 5500.0
        )
        accepted = FamilyGenerationRequest(orbit_type="low_lunar_orbit", max_amplitude_km=11400.0)
        assert accepted.max_amplitude_km == 11400.0

    def test_lyapunov_family_envelope_is_calibrated_per_point(self):
        """#860、#863：Lyapunov 族生成包络按 L1/L2/L3 分别标定，与设计侧分开。"""
        response = Facade().valid_ranges()
        l1 = response.family_generation_ranges["lyapunov_L1"]["max_amplitude_km"]
        l2 = response.family_generation_ranges["lyapunov_L2"]["max_amplitude_km"]
        l3 = response.family_generation_ranges["lyapunov_L3"]["max_amplitude_km"]
        assert (l1.minimum, l1.maximum) == (5000.0, 200000.0)
        assert (l2.minimum, l2.maximum) == (5000.0, 210000.0)
        assert (l3.minimum, l3.maximum) == (5000.0, 200000.0)
        design = DesignOrbitRequest.valid_ranges("lyapunov", collinear_point=2)["amplitude"]
        assert (design.minimum, design.maximum) == (5000.0, 60000.0)
        design_l3 = DesignOrbitRequest.valid_ranges("lyapunov", collinear_point=3)["amplitude"]
        assert (design_l3.minimum, design_l3.maximum) == (5000.0, 95000.0)

    def test_lyapunov_request_defaults_and_validator_share_ranges(self):
        request = FamilyGenerationRequest(orbit_type="lyapunov")
        assert request.libration_point == 2
        assert (request.min_amplitude_km, request.max_amplitude_km) == (5000.0, 50000.0)
        assert request.continuation_direction == "increase-amplitude"
        assert request.sampling_mode == "natural-amplitude"
        ranges = FamilyGenerationRequest.valid_ranges("lyapunov", libration_point=2)
        assert ranges["min_amplitude_km"].contains(request.min_amplitude_km)
        assert ranges["max_amplitude_km"].contains(request.max_amplitude_km)
        upper = ranges["max_amplitude_km"].maximum
        l1_ranges = FamilyGenerationRequest.valid_ranges("lyapunov", libration_point=1)
        accepted = FamilyGenerationRequest(
            orbit_type="lyapunov",
            libration_point=1,
            min_amplitude_km=l1_ranges["min_amplitude_km"].minimum,
            max_amplitude_km=l1_ranges["max_amplitude_km"].maximum,
        )
        assert accepted.max_amplitude_km == l1_ranges["max_amplitude_km"].maximum
        l3_request = FamilyGenerationRequest(orbit_type="lyapunov", libration_point=3)
        assert l3_request.libration_point == 3
        assert (l3_request.min_amplitude_km, l3_request.max_amplitude_km) == (5000.0, 40000.0)
        l3_ranges = FamilyGenerationRequest.valid_ranges("lyapunov", libration_point=3)
        assert l3_ranges["max_amplitude_km"].maximum == 200000.0
        with pytest.raises(ValidationError, match="libration_point"):
            FamilyGenerationRequest(orbit_type="lyapunov", libration_point=4)
        with pytest.raises(ValidationError, match="min_amplitude_km"):
            FamilyGenerationRequest(
                orbit_type="lyapunov", min_amplitude_km=30000.0, max_amplitude_km=20000.0
            )
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            FamilyGenerationRequest(orbit_type="lyapunov", max_amplitude_km=upper + 1.0)
        with pytest.raises(ValidationError, match="sampling_mode"):
            FamilyGenerationRequest(orbit_type="lyapunov", sampling_mode="natural-x0")

    def test_units_are_attached_per_field(self):
        response = Facade().valid_ranges()
        # 单位属于字段：长度量 km，无量纲/计数值缺省
        assert response.design_orbit["dro"]["amplitude"].unit == "km"
        assert response.design_orbit["lissajous_L3"]["amplitude_in"].unit == "km"
        assert response.family_generation_ranges["halo_L1"]["max_amplitude_km"].unit == "km"
        assert response.family_generation_ranges["halo_L1"]["libration_point"].unit is None
        # 族生成侧所有 _km 后缀字段的单位一律 km（不靠命名约定猜）
        for section in response.family_generation_ranges.values():
            for field, spec in section.items():
                assert spec.unit == ("km" if field.endswith("_km") else None), field

    def test_family_generation_ranges_cover_every_family_and_point(self):
        response = Facade().valid_ranges()
        expected_keys = {
            orbit_type if point is None else f"{orbit_type}_L{point}"
            for orbit_type, point in FamilyGenerationRequest.valid_range_contexts()
        }
        assert set(response.family_generation_ranges) == expected_keys
        # 绑定平动点的族携带 libration_point 允许集（HALO 为 L1/L2，三角族为 L4/L5）。DRO/DPO 不带
        halo_point = response.family_generation_ranges["halo_L1"]["libration_point"]
        assert (halo_point.minimum, halo_point.maximum) == (1, 2)
        spo_point = response.family_generation_ranges["short_period_orbit_L5"]["libration_point"]
        assert (spo_point.minimum, spo_point.maximum) == (4, 5)
        assert "libration_point" not in response.family_generation_ranges["dro"]
        assert "libration_point" not in response.family_generation_ranges["direct_prograde_orbit"]
        # HALO 振幅上界按平动点固定 z0 延拓安全上界收紧，且排除 0
        halo_l1 = response.family_generation_ranges["halo_L1"]["max_amplitude_km"]
        assert halo_l1.excluded_values == [0.0]
        assert halo_l1.minimum == -halo_l1.maximum

    def test_family_generation_options_mirror_valid_options(self):
        response = Facade().valid_ranges()
        assert set(response.family_generation_options) == {
            orbit_type for orbit_type, _ in FamilyGenerationRequest.valid_range_contexts()
        }
        assert response.family_generation_options["nrho"] == {
            "continuation_direction": ["toward-moon"],
            "sampling_mode": ["halo-segment"],
        }

    def test_response_envelope_and_registration(self):
        facade = Facade()
        response = facade.valid_ranges()
        assert response.status is ConvergenceState.CONVERGED
        assert response.cause is FailureCause.NONE
        assert "条件值域" in response.message
        # 注册在组合根上，CLI/MCP/sidecar 从同一清单派生
        assert "valid_ranges" in set(mcp_tools(facade))
        registered = [i for i in tool_inventory(facade) if i.name == "valid_ranges"]
        assert len(registered) == 1 and registered[0].status == "implemented"
