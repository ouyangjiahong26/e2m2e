"""三个命名空间模型子包的公开输入、输出与状态约定测试。"""

from __future__ import annotations

import json
import warnings

import pytest
from pydantic import ValidationError

from e2m2e.coordinate.models import GCRSToEBCRSRequest, SynodicToJ2000Request
from e2m2e.data.constants import Datum
from e2m2e.data.templates import EARTH_ORBIT_MIN_PERIGEE_ALTITUDE_KM, LEO_APOGEE_ALTITUDE_MAX_KM
from e2m2e.data.types.orbit import OrbitFamily
from e2m2e.orbit.models import (
    BplaneInfo,
    BplaneTarget,
    ControlOrbitRequest,
    ControlOrbitResponse,
    DepartureAsymptote,
    NumericRange,
    OrbitDesignTaskRequest,
    OrbitFamilySpec,
    PropagationRequest,
    TransferDesignRequest,
    TransferDesignResponse,
)
from e2m2e.orbit.models.design import OrbitDesignDetails
from e2m2e.orbit.models.family import OrbitFamilyDetails
from e2m2e.status import ConvergenceState, FailureCause
from interface.support import control_orbit_business_parameters

pytestmark = pytest.mark.interface


class TestDesignOrbitRequest:
    def test_defaults_and_elfo_defaults(self):
        dro = OrbitDesignTaskRequest(orbit_type="dro")
        assert dro.duration == 31557600.0
        assert dro.output_step == 3600.0
        assert dro.correction_method == "two_level"

        # DPO 的时长由算法层按修正后的单圈周期折算圈数（#841）
        dpo = OrbitDesignTaskRequest(orbit_type="direct_prograde_orbit")
        assert dpo.duration is None

        lyapunov = OrbitDesignTaskRequest(orbit_type="lyapunov")
        assert (lyapunov.collinear_point, lyapunov.amplitude, lyapunov.phase) == (
            2,
            12000.0,
            0.0,
        )

        lyapunov_l3 = OrbitDesignTaskRequest(orbit_type="lyapunov", collinear_point=3)
        assert (lyapunov_l3.amplitude, lyapunov_l3.phase) == (10000.0, 0.0)
        assert lyapunov_l3.duration == 2400000.0
        assert lyapunov.duration == 31557600.0

        elfo = OrbitDesignTaskRequest(
            orbit_type="elliptical_lunar_frozen_orbit", semi_major_axis=3000.0
        )
        assert elfo.duration == 5184000.0
        assert elfo.inclination == 75.0
        assert elfo.arg_of_pericenter == 270.0
        assert elfo.perilune_height == 200.0

    @pytest.mark.parametrize(
        ("orbit_type", "semi_major_axis", "eccentricity", "inclination", "argument"),
        [
            ("low_earth_orbit", 6878.137, 0.0, 97.4017, 0.0),
            ("medium_earth_orbit", 26560.0, 0.0, 55.0, 0.0),
            ("highly_elliptical_orbit", 26610.0, 0.74, 63.4349, 270.0),
        ],
    )
    def test_earth_orbit_defaults_fall_inside_ranges(
        self, orbit_type, semi_major_axis, eccentricity, inclination, argument
    ):
        request = OrbitDesignTaskRequest(orbit_type=orbit_type)
        assert request.semi_major_axis == semi_major_axis
        assert request.eccentricity == eccentricity
        assert request.inclination == inclination
        assert request.argument_of_perigee == argument
        assert request.right_ascension_of_ascending_node == 0.0
        assert request.true_anomaly == 0.0
        assert request.duration == 86400.0
        ranges = OrbitDesignTaskRequest.valid_ranges(orbit_type)
        assert set(ranges) == {"semi_major_axis", "eccentricity", "inclination"}
        for field in ranges:
            assert ranges[field].contains(getattr(request, field))

    def test_earth_orbit_boundary_and_combination_validation(self):
        lean = OrbitDesignTaskRequest(
            orbit_type="low_earth_orbit", semi_major_axis=8378.137, eccentricity=0.0
        )
        assert lean.eccentricity == 0.0
        with pytest.raises(ValidationError, match="medium_earth_orbit"):
            OrbitDesignTaskRequest(
                orbit_type="low_earth_orbit", semi_major_axis=8378.137, eccentricity=0.01
            )

        heo = OrbitDesignTaskRequest(orbit_type="highly_elliptical_orbit", eccentricity=0.25)
        assert heo.eccentricity == 0.25
        with pytest.raises(ValidationError, match="eccentricity"):
            OrbitDesignTaskRequest(orbit_type="highly_elliptical_orbit", eccentricity=0.2499)

        with pytest.raises(ValidationError, match="近地点高度"):
            OrbitDesignTaskRequest(
                orbit_type="low_earth_orbit", semi_major_axis=6600.0, eccentricity=0.1
            )
        with pytest.raises(ValidationError, match="low_earth_orbit"):
            OrbitDesignTaskRequest(
                orbit_type="medium_earth_orbit", semi_major_axis=7478.138, eccentricity=0.0
            )

    def test_earth_orbit_published_lower_bounds_are_reachable(self):
        """公开半长轴下限本身能构造出通过组合校验的请求。"""
        heo_ranges = OrbitDesignTaskRequest.valid_ranges("highly_elliptical_orbit")
        OrbitDesignTaskRequest(
            orbit_type="highly_elliptical_orbit",
            semi_major_axis=heo_ranges["semi_major_axis"].minimum,
            eccentricity=heo_ranges["eccentricity"].minimum,
        )

        meo_ranges = OrbitDesignTaskRequest.valid_ranges("medium_earth_orbit")
        semi_major_axis = meo_ranges["semi_major_axis"].minimum
        earth_radius_km = float(Datum.WGS84.earth_radius_km)
        perigee_radius = earth_radius_km + EARTH_ORBIT_MIN_PERIGEE_ALTITUDE_KM
        apogee_radius = earth_radius_km + LEO_APOGEE_ALTITUDE_MAX_KM
        eccentricity = (apogee_radius - perigee_radius) / (2.0 * semi_major_axis)
        meo = OrbitDesignTaskRequest(
            orbit_type="medium_earth_orbit",
            semi_major_axis=semi_major_axis,
            eccentricity=eccentricity,
        )
        assert meo.eccentricity == pytest.approx(eccentricity)

    @pytest.mark.parametrize(
        ("kwargs", "field"),
        [
            ({"duration": 0.0}, "duration"),
            ({"orbit_type": "nrho", "perilune_height": 50.0}, "perilune_height"),
            (
                {"orbit_type": "dro", "correction_velocity_tolerance": 0.5},
                "correction_velocity_tolerance",
            ),
            (
                {"orbit_type": "nrho", "correction_velocity_tolerance": 0.5},
                "correction_velocity_tolerance",
            ),
            ({"orbit_type": "dro", "amplitude_out": 80000.0}, "amplitude_out"),
            (
                {
                    "orbit_type": "elliptical_lunar_frozen_orbit",
                    "semi_major_axis": 3000.0,
                    "amplitude_out": 80000.0,
                },
                "amplitude_out",
            ),
            (
                {"orbit_type": "lyapunov", "collinear_point": 3, "amplitude": 95001.0},
                "amplitude",
            ),
            ({"orbit_type": "lyapunov", "collinear_point": 4}, "collinear_point"),
        ],
    )
    def test_rejects_invalid_input(self, kwargs, field):
        kwargs.setdefault("orbit_type", "dro")
        with pytest.raises(ValidationError, match=field):
            OrbitDesignTaskRequest(**kwargs)

    @pytest.mark.parametrize(
        ("orbit_type", "field", "minimum", "maximum", "minimum_inclusive"),
        [
            ("dro", "amplitude", 1737.0, 200000.0, True),
            ("direct_prograde_orbit", "amplitude", 1737.0, 27000.0, True),
            ("halo", "amplitude", -77000.0, 77000.0, True),  # 无点默认 L2
            ("nrho", "perilune_height", 100.0, 40000.0, True),
            ("l4", "amplitude_out", 0.0, 76000.0, False),
            ("l4", "amplitude_in", 0.0, 100000.0, False),
            ("l5", "amplitude_in", 0.0, 95000.0, False),
            ("axial", "amplitude", -60000.0, 60000.0, True),
            ("vertical", "amplitude", -60000.0, 60000.0, True),
            ("lyapunov", "amplitude", 5000.0, 60000.0, True),
            ("l4_short_period_orbit", "amplitude", 1737.0, 200000.0, True),
            ("l5_short_period_orbit", "amplitude", 1737.0, 200000.0, True),
            ("l4_long_period_orbit", "amplitude", 1000.0, 110000.0, True),
            ("l5_long_period_orbit", "amplitude", 1000.0, 110000.0, True),
            ("l4_horseshoe", "amplitude", 50000.0, 110000.0, True),
            ("l5_horseshoe", "amplitude", 50000.0, 110000.0, True),
        ],
    )
    def test_public_ranges_match_validation(
        self, orbit_type, field, minimum, maximum, minimum_inclusive
    ):
        numeric_range = OrbitDesignTaskRequest.valid_ranges(orbit_type)[field]
        assert isinstance(numeric_range, NumericRange)
        assert numeric_range.minimum == minimum
        assert numeric_range.maximum == maximum
        assert numeric_range.minimum_inclusive is minimum_inclusive
        assert numeric_range.maximum_inclusive

        accepted = OrbitDesignTaskRequest(orbit_type=orbit_type, **{field: maximum})
        assert getattr(accepted, field) == maximum
        with pytest.raises(ValidationError, match=field):
            OrbitDesignTaskRequest(orbit_type=orbit_type, **{field: maximum + 1.0})

        if minimum_inclusive:
            accepted = OrbitDesignTaskRequest(orbit_type=orbit_type, **{field: minimum})
            assert getattr(accepted, field) == minimum
            with pytest.raises(ValidationError, match=field):
                OrbitDesignTaskRequest(orbit_type=orbit_type, **{field: minimum - 1.0})
        else:
            with pytest.raises(ValidationError, match=field):
                OrbitDesignTaskRequest(orbit_type=orbit_type, **{field: minimum})
            accepted = OrbitDesignTaskRequest(orbit_type=orbit_type, **{field: minimum + 1.0})
            assert getattr(accepted, field) == minimum + 1.0

    def test_lyapunov_l3_domain_is_separate_from_l1_l2(self):
        numeric_range = OrbitDesignTaskRequest.valid_ranges("lyapunov", collinear_point=3)[
            "amplitude"
        ]
        assert (numeric_range.minimum, numeric_range.maximum) == (5000.0, 95000.0)
        accepted = OrbitDesignTaskRequest(
            orbit_type="lyapunov", collinear_point=3, amplitude=95000.0
        )
        assert accepted.amplitude == 95000.0
        with pytest.raises(ValidationError, match="amplitude"):
            OrbitDesignTaskRequest(orbit_type="lyapunov", collinear_point=3, amplitude=95001.0)
        for point in (None, 1, 2):
            l12 = OrbitDesignTaskRequest.valid_ranges("lyapunov", collinear_point=point)[
                "amplitude"
            ]
            assert (l12.minimum, l12.maximum) == (5000.0, 60000.0)

    def test_vertical_design_range_excludes_zero(self):
        """#864：VERTICAL 设计域排除 0，下界是声明终点而非可达终点。"""
        numeric_range = OrbitDesignTaskRequest.valid_ranges("vertical")["amplitude"]
        assert not numeric_range.contains(0.0)
        assert numeric_range.contains(-60000.0) and numeric_range.contains(60000.0)
        with pytest.raises(ValidationError, match="amplitude 不能为 0"):
            OrbitDesignTaskRequest(orbit_type="vertical", amplitude=0.0)

    @pytest.mark.parametrize("orbit_type", ["l4", "l5"])
    def test_triangular_lissajous_defaults(self, orbit_type):
        """#913：L4/L5 缺省振幅相位、two_level 修正与一年默认时长。"""
        request = OrbitDesignTaskRequest(orbit_type=orbit_type)
        assert request.amplitude_in == 8000.0
        assert request.amplitude_out == 6000.0
        assert request.phase_in == 0.0
        assert request.phase_out == 0.0
        assert request.correction_method == "two_level"
        assert request.duration == 31557600.0

    def test_halo_l1_domain_tightened_to_fixed_z0_limit(self):
        """#643：HALO 振幅域按平动点分别限定，L1 止于固定 z0 延拓安全上界 26 908 km。"""
        numeric_range = OrbitDesignTaskRequest.valid_ranges("halo", collinear_point=1)["amplitude"]
        assert (numeric_range.minimum, numeric_range.maximum) == (-26908.0, 26908.0)
        accepted = OrbitDesignTaskRequest(orbit_type="halo", collinear_point=1, amplitude=26908.0)
        assert accepted.amplitude == 26908.0
        with pytest.raises(ValidationError, match="amplitude"):
            OrbitDesignTaskRequest(orbit_type="halo", collinear_point=1, amplitude=26908.0 + 1.0)

    @pytest.mark.parametrize("orbit_type", ["halo", "nrho", "direct_prograde_orbit", "lyapunov"])
    def test_unstable_family_defaults_to_segmented_silently(self, orbit_type):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            request = OrbitDesignTaskRequest(orbit_type=orbit_type)
        assert request.correction_method == "segmented"

    @pytest.mark.parametrize(
        "orbit_type", ["dro", "lissajous", "l4", "axial", "vertical", "resonant_orbit"]
    )
    def test_stable_families_default_to_two_level(self, orbit_type):
        assert OrbitDesignTaskRequest(orbit_type=orbit_type).correction_method == "two_level"

    def test_ro_defaults_and_resonance_pair_validation(self):
        """RO：缺省 3:1 顺行、two_level。支持集按比值与方向裁决（#862）。"""
        ro = OrbitDesignTaskRequest(orbit_type="resonant_orbit")
        assert (ro.resonance_p, ro.resonance_q) == (3, 1)
        assert ro.resonance_direction == "prograde"
        assert ro.amplitude is None  # 缺省返回精确通约成员
        assert ro.phase == 0.0
        assert ro.correction_method == "two_level"

        accepted = OrbitDesignTaskRequest(orbit_type="resonant_orbit", resonance_p=2, resonance_q=1)
        assert (accepted.resonance_p, accepted.resonance_q) == (2, 1)
        outer = OrbitDesignTaskRequest(orbit_type="resonant_orbit", resonance_p=1, resonance_q=2)
        assert (outer.resonance_p, outer.resonance_q) == (1, 2)
        retro = OrbitDesignTaskRequest(
            orbit_type="resonant_orbit",
            resonance_p=2,
            resonance_q=1,
            resonance_direction="retrograde",
        )
        assert retro.resonance_direction == "retrograde"
        with pytest.raises(ValidationError, match="共振比 1:3"):
            OrbitDesignTaskRequest(orbit_type="resonant_orbit", resonance_p=1, resonance_q=3)
        with pytest.raises(ValidationError, match="共振比 1:2（retrograde）"):
            OrbitDesignTaskRequest(
                orbit_type="resonant_orbit",
                resonance_p=1,
                resonance_q=2,
                resonance_direction="retrograde",
            )
        with pytest.raises(ValidationError, match="resonance_direction"):
            OrbitDesignTaskRequest(
                orbit_type="resonant_orbit",
                resonance_p=2,
                resonance_q=1,
                resonance_direction="sideways",
            )
        with pytest.raises(ValidationError, match="共振比 5:1（prograde）不支持"):
            OrbitDesignTaskRequest(orbit_type="resonant_orbit", resonance_p=5, resonance_q=1)

    def test_ro_amplitude_range_matches_validation(self):
        """RO 振幅包络值域与校验器同源。"""
        numeric_range = OrbitDesignTaskRequest.valid_ranges("resonant_orbit")["amplitude"]
        assert (numeric_range.minimum, numeric_range.maximum) == (145000.0, 700000.0)
        accepted = OrbitDesignTaskRequest(orbit_type="resonant_orbit", amplitude=700000.0)
        assert accepted.amplitude == 700000.0
        with pytest.raises(ValidationError, match="amplitude"):
            OrbitDesignTaskRequest(orbit_type="resonant_orbit", amplitude=144999.0)
        # 整数值域（包围盒粗筛）：p/q 的合法组合由上面的成对校验裁决
        ranges = OrbitDesignTaskRequest.valid_ranges("resonant_orbit")
        assert ranges["resonance_p"].format_interval() == "[1, 4]"
        assert ranges["resonance_q"].format_interval() == "[1, 3]"

    def test_low_lunar_orbit_design_defaults_and_direction(self):
        """#874：低月轨设计缺省顺行，振幅与相位取包围盒中点。"""
        prograde = OrbitDesignTaskRequest(orbit_type="low_lunar_orbit")
        assert prograde.direction == "prograde"
        assert prograde.amplitude == 8000.0
        assert prograde.phase == 0.5001
        assert prograde.correction_method == "segmented"
        assert prograde.duration is None

        retrograde = OrbitDesignTaskRequest(orbit_type="low_lunar_orbit", direction="retrograde")
        assert retrograde.direction == "retrograde"
        assert retrograde.duration == 31557600.0
        assert retrograde.correction_method == "two_level"

        with pytest.raises(ValidationError, match="direction"):
            OrbitDesignTaskRequest(orbit_type="low_lunar_orbit", direction="sideways")

    def test_low_lunar_orbit_design_envelope(self):
        """低月轨设计振幅包络取顺行与逆行可达窗口的交集。"""
        numeric_range = OrbitDesignTaskRequest.valid_ranges("low_lunar_orbit")["amplitude"]
        assert (numeric_range.minimum, numeric_range.maximum) == (5500.0, 11400.0)
        accepted = OrbitDesignTaskRequest(orbit_type="low_lunar_orbit", amplitude=11400.0)
        assert accepted.amplitude == 11400.0
        with pytest.raises(ValidationError, match="amplitude"):
            OrbitDesignTaskRequest(orbit_type="low_lunar_orbit", amplitude=5499.0)
        with pytest.raises(ValidationError, match="amplitude"):
            OrbitDesignTaskRequest(orbit_type="low_lunar_orbit", amplitude=11401.0)

    @pytest.mark.parametrize("method", ["two_level", "standard", "rust"])
    def test_low_lunar_prograde_conflicting_method_warns_and_rewrites(self, method):
        with pytest.warns(UserWarning, match="顺行低月轨"):
            request = OrbitDesignTaskRequest(orbit_type="low_lunar_orbit", correction_method=method)
        assert request.correction_method == "segmented"

    def test_low_lunar_prograde_explicit_segmented_is_silent(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            request = OrbitDesignTaskRequest(
                orbit_type="low_lunar_orbit", correction_method="segmented"
            )
        assert request.correction_method == "segmented"

    def test_low_lunar_retrograde_segmented_warns_and_rewrites(self):
        with pytest.warns(UserWarning, match="逆行低月轨"):
            request = OrbitDesignTaskRequest(
                orbit_type="low_lunar_orbit",
                direction="retrograde",
                correction_method="segmented",
            )
        assert request.correction_method == "two_level"

    @pytest.mark.parametrize("orbit_type", ["halo", "nrho", "direct_prograde_orbit", "lyapunov"])
    @pytest.mark.parametrize("method", ["two_level", "standard", "rust"])
    def test_unstable_family_conflicting_method_warns_and_rewrites(self, orbit_type, method):
        with pytest.warns(UserWarning, match=orbit_type):
            request = OrbitDesignTaskRequest(orbit_type=orbit_type, correction_method=method)
        assert request.correction_method == "segmented"

    def test_unstable_family_explicit_segmented_is_silent(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            request = OrbitDesignTaskRequest(orbit_type="halo", correction_method="segmented")
        assert request.correction_method == "segmented"

    def test_stable_family_keeps_any_explicit_method(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for method in ("segmented", "two_level", "standard", "rust"):
                request = OrbitDesignTaskRequest(orbit_type="dro", correction_method=method)
                assert request.correction_method == method

    def test_elfo_skips_correction_method_dispatch(self):
        # ELFO 不经星历修正，不参与规范化：值保持默认原样
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            request = OrbitDesignTaskRequest(
                orbit_type="elliptical_lunar_frozen_orbit", semi_major_axis=3000.0
            )
        assert request.correction_method == "two_level"

    @pytest.mark.parametrize(
        ("orbit_type", "amplitude"),
        [
            ("l4_long_period_orbit", 50000.0),
            ("l5_long_period_orbit", 50000.0),
            ("l4_horseshoe", 100000.0),
            ("l5_horseshoe", 100000.0),
        ],
    )
    def test_lpo_and_horseshoe_defaults(self, orbit_type, amplitude):
        assert OrbitDesignTaskRequest(orbit_type=orbit_type).amplitude == amplitude

    def test_lissajous_ranges_depend_on_collinear_point(self):
        default = OrbitDesignTaskRequest.valid_ranges("lissajous")
        l1 = OrbitDesignTaskRequest.valid_ranges("lissajous", collinear_point=1)
        l3 = OrbitDesignTaskRequest.valid_ranges("lissajous", collinear_point=3)
        assert default["amplitude_out"].maximum == 7600.0
        assert l1["amplitude_out"].maximum == 7600.0
        assert not l1["amplitude_in"].minimum_inclusive
        assert l3["amplitude_in"].maximum == 100000.0
        assert l3["amplitude_out"].maximum == 100000.0
        with pytest.raises(ValueError, match="collinear_point"):
            OrbitDesignTaskRequest.valid_ranges("lissajous", collinear_point=4)
        with pytest.raises(ValueError, match="字符串"):
            OrbitDesignTaskRequest.valid_ranges(None)  # type: ignore[arg-type]

    @pytest.mark.parametrize("field", ["amplitude_in", "amplitude_out"])
    def test_lissajous_boundaries_match_public_ranges(self, field):
        l1 = OrbitDesignTaskRequest(orbit_type="lissajous", collinear_point=1, **{field: 7600.0})
        l3 = OrbitDesignTaskRequest(orbit_type="lissajous", collinear_point=3, **{field: 80000.0})
        assert getattr(l1, field) == 7600.0
        assert getattr(l3, field) == 80000.0
        with pytest.raises(ValidationError, match=field):
            OrbitDesignTaskRequest(orbit_type="lissajous", collinear_point=1, **{field: 0.0})
        with pytest.raises(ValidationError, match=field):
            OrbitDesignTaskRequest(orbit_type="lissajous", collinear_point=1, **{field: 80000.0})

    @pytest.mark.parametrize("length", [8, 10])
    def test_rejects_dyb_with_wrong_length(self, length):
        """#985：dyb 非 9 分量在请求校验层拒绝，不等到力模型映射。"""
        with pytest.raises(ValidationError, match="dyb"):
            OrbitDesignTaskRequest(orbit_type="dro", dyb=[0.0] * length)

    def test_accepts_nine_component_dyb(self):
        request = OrbitDesignTaskRequest(orbit_type="dro", dyb=[0.01] + [0.0] * 8)
        assert request.dyb == [0.01] + [0.0] * 8

    @pytest.mark.parametrize("orbit_type", ["DRO", "DPO", "HALO", "L4_SPO", "ELFO"])
    def test_uppercase_orbit_type_is_rejected(self, orbit_type):
        """orbit_type 按精确值匹配小写闭值，旧大写代码直接失败。"""
        with pytest.raises(ValidationError, match="orbit_type"):
            OrbitDesignTaskRequest(orbit_type=orbit_type)

    def test_non_string_orbit_type_is_validation_error(self):
        with pytest.raises(ValidationError, match="orbit_type"):
            OrbitDesignTaskRequest(orbit_type=["halo"])


class TestControlOrbitRequest:
    def test_algorithm_business_signature_is_present(self):
        business = control_orbit_business_parameters()
        assert set(business) <= set(ControlOrbitRequest.model_fields)

        request = ControlOrbitRequest(input_ephemeris="x")
        for name, parameter in business.items():
            assert getattr(request, name) == parameter.default

    def test_defaults_and_schema_ranges(self):
        request = ControlOrbitRequest(input_ephemeris="x")
        assert request.num_controls == 120
        assert request.num_monte_carlo == 5
        properties = ControlOrbitRequest.model_json_schema()["properties"]
        assert properties["num_controls"]["maximum"] == 10000
        assert properties["num_monte_carlo"]["maximum"] == 1000
        assert properties["control_interval"]["exclusiveMinimum"] == 0
        assert properties["position_accuracy"]["exclusiveMinimum"] == 0
        assert properties["earth_degree"]["minimum"] == 2
        assert properties["special_damping_factor"]["maximum"] == 1.0

    @pytest.mark.parametrize(
        ("field", "value", "accepted"),
        [
            ("control_mode", 7, 6),
            ("num_controls", 10001, 10000),
            ("num_monte_carlo", 1001, 1000),
        ],
    )
    def test_rejects_upper_bounds(self, field, value, accepted):
        with pytest.raises(ValidationError, match=field):
            ControlOrbitRequest(input_ephemeris="x", **{field: value})
        assert (
            getattr(ControlOrbitRequest(input_ephemeris="x", **{field: accepted}), field)
            == accepted
        )

    def test_control_mode_four_is_allowed_at_api_boundary(self):
        # mode 4 在 API 层放行，engine_layout 校验留算法层
        request = ControlOrbitRequest(input_ephemeris="x", control_mode=4)
        assert request.control_mode == 4

    @pytest.mark.parametrize(
        ("field", "value"),
        [
            ("dyb", [0.0] * 8),
            ("real_dyb", [0.0] * 10),
            ("srp_offset_m", [0.0] * 2),
            ("srp_torque", [0.0] * 4),
        ],
    )
    def test_rejects_invalid_vectors(self, field, value):
        with pytest.raises(ValidationError, match=field):
            ControlOrbitRequest(input_ephemeris="x", **{field: value})

    @pytest.mark.parametrize(
        "perturbation",
        [{"unknown": 1}, {"sun_body": 2}, {"solar_radiation": 3}],
    )
    def test_rejects_invalid_perturbations(self, perturbation):
        with pytest.raises(ValidationError, match="摄动"):
            ControlOrbitRequest(input_ephemeris="x", perturbation=perturbation)


class TestOtherRequests:
    def test_transfer_defaults(self):
        request = TransferDesignRequest(transfer_type="hohmann", tli_epoch="2025-06-21T11:00:00")
        assert request.parking_alt_km == 200.0
        assert request.incl_deg == 28.5
        assert request.flight_path_deg == 0.0
        with pytest.raises(ValidationError, match="transfer_type"):
            TransferDesignRequest(transfer_type=123, tli_epoch="2025-06-21T11:00:00")
        with pytest.raises(ValidationError, match="transfer_type"):
            TransferDesignRequest(transfer_type=["hohmann"], tli_epoch="2025-06-21T11:00:00")

    def test_propagation_defaults_and_state_shape(self):
        request = PropagationRequest(
            initial_state=[0.0] * 6,
            epoch="2025-06-21T11:00:00",
            duration=3600.0,
        )
        assert request.output_step == 3600.0
        assert request.force_config is None
        assert request.direction == "forward"
        with pytest.raises(ValidationError, match="initial_state"):
            PropagationRequest(
                initial_state=[0.0] * 5,
                epoch="2025-06-21T11:00:00",
                duration=3600.0,
            )
        with pytest.raises(ValidationError, match="duration"):
            PropagationRequest(
                initial_state=[0.0] * 6,
                epoch="2025-06-21T11:00:00",
                duration=0.0,
            )
        with pytest.raises(ValidationError, match="direction"):
            PropagationRequest(
                initial_state=[0.0] * 6,
                epoch="2025-06-21T11:00:00",
                duration=3600.0,
                direction="sideways",
            )

    def test_time_frame_request_validation(self):
        request = SynodicToJ2000Request(
            states=[[1.0] * 6],
            times=[0.0],
            et0_jd=2459000.0,
        )
        assert request.states == [[1.0] * 6]

        with pytest.raises(ValidationError, match="at least 1"):
            SynodicToJ2000Request(states=[], times=[], et0_jd=2459000.0)
        with pytest.raises(ValidationError, match="长度必须一致"):
            SynodicToJ2000Request(
                states=[[1.0] * 6],
                times=[0.0, 1.0],
                et0_jd=2459000.0,
            )
        with pytest.raises(ValidationError):
            SynodicToJ2000Request(
                states=[[1.0] * 5],
                times=[0.0],
                et0_jd=2459000.0,
            )

        gcrs = GCRSToEBCRSRequest(
            positions=[[7000.0, 0.0, 0.0]],
            times_jd_tt=[2459000.0],
            ephemeris_path="de440t.bsp",
        )
        assert gcrs.positions == [[7000.0, 0.0, 0.0]]
        with pytest.raises(ValidationError):
            GCRSToEBCRSRequest(
                positions=[[7000.0, 0.0, 0.0, 0.0]],
                times_jd_tt=[2459000.0],
                ephemeris_path="de440t.bsp",
            )


class TestPcnRequestModels:
    """PCN 请求/响应嵌套模型约束（#635）。"""

    def test_bplane_target_defaults_and_constraints(self):
        target = BplaneTarget(perilune_alt_km=200.0, bdot_t_km=1500.0)
        assert target.bdot_r_km == 0.0
        with pytest.raises(ValidationError, match="perilune_alt_km"):
            BplaneTarget(perilune_alt_km=0.0, bdot_t_km=1500.0)
        with pytest.raises(ValidationError):
            BplaneTarget(perilune_alt_km=200.0, bdot_t_km=1500.0, extra=1.0)

    @pytest.mark.parametrize(
        ("kwargs", "field"),
        [
            ({"rha_deg": 10.0, "dha_deg": 0.0, "c3_km2_s2": 0.0}, "c3_km2_s2"),
            ({"rha_deg": 360.0, "dha_deg": 0.0, "c3_km2_s2": 1.0}, "rha_deg"),
            ({"rha_deg": 10.0, "dha_deg": 91.0, "c3_km2_s2": 1.0}, "dha_deg"),
        ],
    )
    def test_departure_asymptote_constraints(self, kwargs, field):
        with pytest.raises(ValidationError, match=field):
            DepartureAsymptote(**kwargs)

    def test_nested_models_forbid_unknown_fields(self):
        with pytest.raises(ValidationError):
            DepartureAsymptote(rha_deg=10.0, dha_deg=0.0, c3_km2_s2=1.0, bogus=1)

    def test_nested_models_reject_non_finite(self):
        """非有限值（inf/nan）不得穿过 gt/ge 边界（评审修复）。"""
        with pytest.raises(ValidationError):
            BplaneTarget(perilune_alt_km=float("inf"), bdot_t_km=0.0)
        with pytest.raises(ValidationError):
            BplaneTarget(perilune_alt_km=200.0, bdot_t_km=float("nan"))
        with pytest.raises(ValidationError):
            DepartureAsymptote(rha_deg=10.0, dha_deg=0.0, c3_km2_s2=float("nan"))
        with pytest.raises(ValidationError):
            DepartureAsymptote(rha_deg=10.0, dha_deg=0.0, c3_km2_s2=float("inf"))

    def test_transfer_request_accepts_pcn_fields(self):
        request = TransferDesignRequest(
            transfer_type="patched_conic",
            tli_epoch=0.0,
            departure_asymptote=DepartureAsymptote(rha_deg=32.0, dha_deg=0.0, c3_km2_s2=1.0),
        )
        assert request.bplane_target is None
        assert request.departure_asymptote is not None
        assert request.departure_asymptote.c3_km2_s2 == 1.0

    def test_bplane_info_schema(self):
        info = BplaneInfo(
            v_inf_km_s=1.8,
            c3_km2_s2=3.24,
            rha_deg=40.0,
            dha_deg=2.0,
            bdot_r_km=0.0,
            bdot_t_km=-3000.0,
            b_mag_km=3000.0,
            theta_deg=180.0,
            perilune_alt_km=182.0,
        )
        assert info.perilune_alt_km == 182.0

    def test_tof_range_accepts_finite_increasing_pair(self):
        request = TransferDesignRequest(
            transfer_type="patched_conic",
            tli_epoch=0.0,
            tof_range=[1.5, 2.0],
            departure_asymptote=DepartureAsymptote(rha_deg=32.0, dha_deg=0.0, c3_km2_s2=1.0),
        )
        assert request.tof_range == [1.5, 2.0]
        assert TransferDesignRequest(transfer_type="hohmann", tli_epoch=0.0).tof_range is None

    @pytest.mark.parametrize(
        "bad",
        [
            [1.5],  # 单元素：编排器 tof_range[1] 会 IndexError（旧路径译成 TRANSFER_FAILED）
            [1.5, 2.0, 3.0],  # 三元素
            [2.0, 1.5],  # 反向
            [1.5, 1.5],  # 退化窗口（与 WSB 搜索参数 min < max 的定义一致）
            [1.5, float("inf")],  # 非有限
            [float("nan"), 2.0],  # 非有限
        ],
    )
    def test_tof_range_rejects_shape_order_and_non_finite(self, bad):
        """tof_range 形状/有限性/序在请求边界拒绝（#698）。"""
        with pytest.raises(ValidationError, match="tof_range"):
            TransferDesignRequest(transfer_type="patched_conic", tli_epoch=0.0, tof_range=bad)


class TestTransferDetailsSanitization:
    """``details`` 自由字段在响应输出时转换非有限值（#698）。

    PCN 等后端在缺几何/零结果时以 ``nan``/``inf`` 占位。响应构造期统一替换为
    ``None``，避免 ``model_dump(mode="json")`` 产出非法 JSON 记号。
    """

    @staticmethod
    def _response(details: dict) -> TransferDesignResponse:
        return TransferDesignResponse(
            status=ConvergenceState.INFEASIBLE,
            cause=FailureCause.CONSTRAINT_VIOLATION,
            message="非月交会",
            transfer_type="patched_conic",
            delta_v=float("inf"),
            state_frame="synodic_barycentric_km",
            details=details,
        )

    def test_non_finite_details_become_none(self):
        response = self._response(
            {
                "dv_loi_km_s": float("inf"),
                "perilune_alt_km": float("nan"),
                "nested": [float("-inf"), 1.0, {"deep": float("nan")}],
                "n_grid_evals": 3,
            }
        )
        assert response.details["dv_loi_km_s"] is None
        assert response.details["perilune_alt_km"] is None
        assert response.details["nested"] == [None, 1.0, {"deep": None}]
        assert response.details["n_grid_evals"] == 3

    def test_json_dump_has_no_non_finite_tokens_in_details(self):
        """细节字段的 JSON 序列化不含非法记号（据报症状，顶层 Delta v 的约定见下）。"""
        response = self._response({"a": float("inf"), "b": [float("nan")]})
        details = response.model_dump(mode="json")["details"]
        assert details == {"a": None, "b": [None]}
        payload = json.dumps(details)
        assert "Infinity" not in payload and "NaN" not in payload


class TestFamilyGenerationRequest:
    def test_halo_defaults(self):
        request = OrbitFamilySpec(orbit_type="halo")
        assert request.libration_point == 2
        assert request.max_amplitude_km == 30000.0
        assert request.n_orbits == 50

    def test_halo_defaults_and_point_dependent_limit(self):
        request = OrbitFamilySpec(orbit_type="halo", libration_point=1)
        assert request.max_amplitude_km == 25000.0
        assert request.libration_point == 1
        assert OrbitFamilySpec.valid_ranges("halo", libration_point=1)[
            "max_amplitude_km"
        ].maximum == pytest.approx(26908.0)
        assert OrbitFamilySpec.valid_ranges("halo")["max_amplitude_km"].maximum == pytest.approx(
            57660.0
        )
        assert OrbitFamilySpec.valid_ranges("short_period_orbit")["libration_point"].minimum == 4

    def test_accepts_signed_amplitude_and_triangular_defaults(self):
        halo = OrbitFamilySpec(
            orbit_type="halo", libration_point=1, max_amplitude_km=-20000.0, n_orbits=5
        )
        assert halo.max_amplitude_km == -20000.0
        assert halo.n_orbits == 5
        assert OrbitFamilySpec(orbit_type="long_period_orbit").libration_point == 4
        assert OrbitFamilySpec(orbit_type="horseshoe").libration_point == 4

    @pytest.mark.parametrize(
        ("orbit_type", "libration_point"),
        [("halo", 4), ("short_period_orbit", 1), ("dro", 2)],
    )
    def test_rejects_inapplicable_family(self, orbit_type, libration_point):
        kwargs = {"orbit_type": orbit_type}
        if libration_point is not None:
            kwargs["libration_point"] = libration_point
        with pytest.raises(ValidationError, match="orbit_type|libration_point"):
            OrbitFamilySpec(**kwargs)

    def test_rejects_zero_amplitude_and_nonpositive_count(self):
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            OrbitFamilySpec(orbit_type="halo", max_amplitude_km=0.0)
        with pytest.raises(ValidationError, match="n_orbits"):
            OrbitFamilySpec(orbit_type="halo", n_orbits=0)
        with pytest.raises(ValidationError, match="libration_point"):
            OrbitFamilySpec(orbit_type="halo", libration_point=0)
        with pytest.raises(ValidationError, match="libration_point"):
            OrbitFamilySpec(orbit_type="halo", libration_point=6)
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            OrbitFamilySpec(orbit_type="halo", libration_point=2, max_amplitude_km=60000.0)
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            OrbitFamilySpec(orbit_type="halo", libration_point=1, max_amplitude_km=30000.0)
        with pytest.raises(ValueError, match="orbit_type"):
            OrbitFamilySpec.valid_ranges("NOPE")

    def test_schema_exposes_family_specific_fields(self):
        schema = OrbitFamilySpec.model_json_schema()
        assert schema["properties"]["family"]["discriminator"]["propertyName"] == "orbit_type"
        defs = schema["$defs"]
        for field in (
            "max_amplitude_km",
            "min_amplitude_km",
            "north_south",
            "perilune_height_max_km",
            "amplitude_in_km",
            "amplitude_out_km",
            "phase_in",
            "phase_out",
            "continuation_direction",
            "sampling_mode",
            "match_tolerance_km",
        ):
            assert any(
                field in model["properties"] for model in defs.values() if "properties" in model
            )
        assert "第一版仅" not in defs["HaloFamilyShape"]["properties"]["orbit_type"]["description"]

    def test_non_halo_defaults(self):
        nrho = OrbitFamilySpec(orbit_type="nrho")
        assert nrho.libration_point == 2
        assert nrho.north_south == 2
        assert nrho.perilune_height_max_km == 20000.0
        assert nrho.continuation_direction == "toward-moon"
        assert nrho.sampling_mode == "halo-segment"

        axial = OrbitFamilySpec(orbit_type="axial")
        assert axial.max_amplitude_km == 10000.0
        assert axial.continuation_direction == "increase-amplitude"
        assert axial.sampling_mode == "fixed-vz0"

        vertical = OrbitFamilySpec(orbit_type="vertical")
        assert vertical.libration_point == 2
        assert vertical.max_amplitude_km == 20000.0
        assert vertical.continuation_direction == "increase-amplitude"
        assert vertical.sampling_mode == "fixed-vz0"

        lissajous = OrbitFamilySpec(orbit_type="lissajous")
        assert lissajous.amplitude_in_km == 2500.0
        assert lissajous.amplitude_out_km == 7500.0
        assert lissajous.phase_in == 0.01
        assert lissajous.phase_out == 0.55
        assert lissajous.sampling_mode == "linear-amplitudes"

        spo = OrbitFamilySpec(orbit_type="short_period_orbit")
        assert (spo.min_amplitude_km, spo.max_amplitude_km) == (2000.0, 60000.0)
        assert spo.continuation_direction == "decrease-x0"
        assert spo.sampling_mode == "full-period-pal"
        assert spo.match_tolerance_km == 20.0
        lpo = OrbitFamilySpec(orbit_type="long_period_orbit")
        assert (lpo.min_amplitude_km, lpo.max_amplitude_km) == (2000.0, 110000.0)
        horseshoe = OrbitFamilySpec(orbit_type="horseshoe")
        assert (horseshoe.min_amplitude_km, horseshoe.max_amplitude_km) == (50000.0, 110000.0)
        assert horseshoe.match_tolerance_km == 50.0

        dro = OrbitFamilySpec(orbit_type="dro")
        assert dro.libration_point is None
        assert (dro.min_amplitude_km, dro.max_amplitude_km) == (2000.0, 60000.0)
        assert dro.sampling_mode == "natural-x0"

        dpo = OrbitFamilySpec(orbit_type="direct_prograde_orbit")
        assert dpo.libration_point is None
        assert (dpo.min_amplitude_km, dpo.max_amplitude_km) == (2000.0, 27000.0)
        assert dpo.continuation_direction == "decrease-x0"
        assert dpo.sampling_mode == "natural-x0"

        ro = OrbitFamilySpec(orbit_type="resonant_orbit")
        assert ro.libration_point is None
        assert (ro.resonance_p, ro.resonance_q) == (3, 1)
        assert ro.resonance_direction == "prograde"
        assert (ro.min_amplitude_km, ro.max_amplitude_km) == (145000.0, 700000.0)
        assert ro.sampling_mode == "natural-x0"

    @pytest.mark.parametrize("point", [4, 5])
    def test_triangular_lissajous_accepts_l4_l5(self, point):
        request = OrbitFamilySpec(
            orbit_type="lissajous", libration_point=point, amplitude_in_km=2500.0
        )
        assert request.libration_point == point
        assert request.amplitude_out_km == 7500.0
        assert request.sampling_mode == "linear-amplitudes"

    def test_valid_ranges_are_family_specific(self):
        nrho = OrbitFamilySpec.valid_ranges("nrho")
        assert nrho["perilune_height_max_km"].format_interval() == "[1000.0, 40000.0]"
        assert nrho["north_south"].contains(1)

        axial = OrbitFamilySpec.valid_ranges("axial")
        assert axial["max_amplitude_km"].format_interval() == "[-60000.0, 60000.0]"
        assert not axial["max_amplitude_km"].contains(0.0)

        vertical = OrbitFamilySpec.valid_ranges("vertical")
        assert vertical["libration_point"].format_interval() == "[1, 2]"
        assert vertical["max_amplitude_km"].format_interval() == "[-60000.0, 60000.0]"
        assert OrbitFamilySpec.valid_options("vertical")["sampling_mode"] == ("fixed-vz0",)

        l12 = OrbitFamilySpec.valid_ranges("lissajous", libration_point=2)
        assert l12["amplitude_in_km"].maximum == 7600.0
        assert l12["phase_in"].format_interval() == "[0.0, 1.0]"
        l3 = OrbitFamilySpec.valid_ranges("lissajous", libration_point=3)
        assert l3["amplitude_in_km"].maximum == 100000.0
        # L4/L5 走 CR3BP 三模态族生成包络，与设计侧星历包络分开
        for point in (4, 5):
            triangular = OrbitFamilySpec.valid_ranges("lissajous", libration_point=point)
            assert triangular["libration_point"].format_interval() == "[1, 5]"
            assert triangular["amplitude_in_km"].maximum == 40000.0
            assert triangular["amplitude_out_km"].maximum == 40000.0
            assert triangular["amplitude_in_km"].minimum_inclusive is False

        horseshoe = OrbitFamilySpec.valid_ranges("horseshoe")
        assert horseshoe["min_amplitude_km"].minimum == 50000.0
        assert horseshoe["match_tolerance_km"].minimum_inclusive is False

        # DRO 是月心族：无平动点范围，振幅包络按族生成与轨道设计分别标定
        dro = OrbitFamilySpec.valid_ranges("dro")
        assert "libration_point" not in dro
        assert dro["min_amplitude_km"].format_interval() == "[1737.0, 480000.0]"
        with pytest.raises(ValueError, match="不绑定平动点"):
            OrbitFamilySpec.valid_ranges("dro", libration_point=2)
        assert OrbitFamilySpec.valid_options("dro")["sampling_mode"] == ("natural-x0",)

        # DPO 是月心族：族生成包络按主族单圈分支标定，与设计侧 27000 km
        # 上限分开
        dpo = OrbitFamilySpec.valid_ranges("direct_prograde_orbit")
        assert "libration_point" not in dpo
        assert dpo["min_amplitude_km"].format_interval() == "[1737.0, 27500.0]"
        with pytest.raises(ValueError, match="不绑定平动点"):
            OrbitFamilySpec.valid_ranges("direct_prograde_orbit", libration_point=2)
        assert OrbitFamilySpec.valid_options("direct_prograde_orbit")["continuation_direction"] == (
            "decrease-x0",
            "increase-x0",
        )

        # RO 是地心族：无平动点范围，振幅包络与单轨 RO 一致
        ro = OrbitFamilySpec.valid_ranges("resonant_orbit")
        assert "libration_point" not in ro
        assert ro["min_amplitude_km"].format_interval() == "[145000.0, 700000.0]"
        assert ro["resonance_p"].format_interval() == "[1, 4]"
        with pytest.raises(ValueError, match="不绑定平动点"):
            OrbitFamilySpec.valid_ranges("resonant_orbit", libration_point=2)
        assert OrbitFamilySpec.valid_options("resonant_orbit") == {
            "resonance_direction": ("prograde", "retrograde"),
            "sampling_mode": ("natural-x0",),
        }

        options = OrbitFamilySpec.valid_options("long_period_orbit")
        assert options["continuation_direction"] == ("decrease-x0", "increase-x0")
        assert options["sampling_mode"] == ("full-period-pal",)

    def test_period_doubling_defaults_and_ranges(self):
        """#821：两族仅 L2，族参数窗口默认取包络全域，南北默认北族。"""
        figure_eight = OrbitFamilySpec(orbit_type="figure_eight")
        assert figure_eight.libration_point == 2
        assert figure_eight.north_south == 1
        assert (figure_eight.min_x0_km, figure_eight.max_x0_km) == (388900.0, 411600.0)
        assert figure_eight.continuation_direction == "increase-x0"
        assert figure_eight.sampling_mode == "bifurcation-pal"
        ring = OrbitFamilySpec(orbit_type="ring", north_south=2)
        assert ring.libration_point == 2
        assert (ring.min_x0_km, ring.max_x0_km) == (426400.0, 453500.0)

        fe = OrbitFamilySpec.valid_ranges("figure_eight")
        assert fe["libration_point"].format_interval() == "[2, 2]"
        assert fe["north_south"].format_interval() == "[1, 2]"
        assert fe["min_x0_km"].format_interval() == "[388900.0, 411600.0]"
        ring_range = OrbitFamilySpec.valid_ranges("ring")
        assert ring_range["max_x0_km"].format_interval() == "[426400.0, 453500.0]"
        options = OrbitFamilySpec.valid_options("ring")
        assert options["continuation_direction"] == ("increase-x0", "decrease-x0")
        assert options["sampling_mode"] == ("bifurcation-pal",)

    def test_low_lunar_family_defaults_and_envelope(self):
        """#874：低月轨族缺省顺行，振幅窗口与包络分别标定。"""
        request = OrbitFamilySpec(orbit_type="low_lunar_orbit")
        assert request.direction == "prograde"
        assert request.sampling_mode == "natural-x0"
        assert (request.min_amplitude_km, request.max_amplitude_km) == (4000.0, 11000.0)

        ranges = OrbitFamilySpec.valid_ranges("low_lunar_orbit")
        assert "libration_point" not in ranges
        assert ranges["min_amplitude_km"].format_interval() == "[2100.0, 11400.0]"
        assert ranges["max_amplitude_km"].format_interval() == "[2100.0, 11400.0]"
        # 采样规则固定为 natural-x0，与其它族一样显式登记并参与严格校验
        assert OrbitFamilySpec.valid_options("low_lunar_orbit") == {
            "direction": ("prograde", "retrograde"),
            "sampling_mode": ("natural-x0",),
        }

    def test_low_lunar_family_rejects_invalid_requests(self):
        with pytest.raises(ValidationError, match="direction"):
            OrbitFamilySpec(orbit_type="low_lunar_orbit", direction="sideways")
        with pytest.raises(ValidationError, match="min_amplitude_km"):
            OrbitFamilySpec(orbit_type="low_lunar_orbit", min_amplitude_km=2000.0)
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            OrbitFamilySpec(orbit_type="low_lunar_orbit", max_amplitude_km=11500.0)
        with pytest.raises(ValidationError, match="min_amplitude_km 必须小于"):
            OrbitFamilySpec(
                orbit_type="low_lunar_orbit", min_amplitude_km=9000.0, max_amplitude_km=8000.0
            )
        with pytest.raises(ValidationError, match="不绑定平动点"):
            OrbitFamilySpec(orbit_type="low_lunar_orbit", libration_point=2)
        with pytest.raises(ValidationError, match="不适用字段"):
            OrbitFamilySpec(orbit_type="low_lunar_orbit", continuation_direction="decrease-x0")
        with pytest.raises(ValidationError, match="不适用字段"):
            OrbitFamilySpec(orbit_type="low_lunar_orbit", north_south=1)
        with pytest.raises(ValidationError, match="sampling_mode 必须为"):
            OrbitFamilySpec(orbit_type="low_lunar_orbit", sampling_mode="grid")

    def test_low_lunar_family_accepts_registered_sampling_mode(self):
        request = OrbitFamilySpec(orbit_type="low_lunar_orbit", sampling_mode="natural-x0")
        assert request.sampling_mode == "natural-x0"

    def test_family_option_registry_matches_allowed_fields(self):
        """每个离散选项字段都在登记表有条目，每条登记也都是允许字段。"""
        from e2m2e.orbit.models.family import _FAMILY_OPTION_VALUES, _FAMILY_SPECIFIC_FIELDS

        discrete_fields = {
            "sampling_mode",
            "continuation_direction",
            "resonance_direction",
            "direction",
        }
        assert set(_FAMILY_OPTION_VALUES) <= set(_FAMILY_SPECIFIC_FIELDS)
        for family, allowed in _FAMILY_SPECIFIC_FIELDS.items():
            registered = set(_FAMILY_OPTION_VALUES[family])
            assert "sampling_mode" in registered, family
            assert registered <= allowed, family
            assert (allowed & discrete_fields) <= registered, family
            assert all(_FAMILY_OPTION_VALUES[family][name] for name in registered), family

    def test_rejects_invalid_family_specific_fields(self):
        with pytest.raises(ValidationError, match="perilune_height_max_km"):
            OrbitFamilySpec(orbit_type="nrho", perilune_height_max_km=500.0)
        with pytest.raises(ValidationError, match="max_amplitude_km 不能为 0"):
            OrbitFamilySpec(orbit_type="axial", max_amplitude_km=0.0)
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            OrbitFamilySpec(orbit_type="axial", max_amplitude_km=70000.0)
        with pytest.raises(ValidationError, match="max_amplitude_km 不能为 0"):
            OrbitFamilySpec(orbit_type="vertical", max_amplitude_km=0.0)
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            OrbitFamilySpec(orbit_type="vertical", max_amplitude_km=70000.0)
        with pytest.raises(ValidationError, match="libration_point"):
            OrbitFamilySpec(orbit_type="vertical", libration_point=3)
        with pytest.raises(ValidationError, match="amplitude_in_km"):
            OrbitFamilySpec(orbit_type="lissajous", libration_point=2, amplitude_in_km=8000.0)
        with pytest.raises(ValidationError, match="amplitude_in_km"):
            OrbitFamilySpec(orbit_type="lissajous", libration_point=4, amplitude_in_km=50000.0)
        with pytest.raises(ValidationError, match="amplitude_out_km"):
            OrbitFamilySpec(orbit_type="lissajous", libration_point=5, amplitude_out_km=50000.0)
        with pytest.raises(ValidationError, match="min_amplitude_km"):
            OrbitFamilySpec(orbit_type="horseshoe", min_amplitude_km=30000.0)
        with pytest.raises(ValidationError, match="min_amplitude_km 必须小于"):
            OrbitFamilySpec(
                orbit_type="long_period_orbit", min_amplitude_km=60000.0, max_amplitude_km=30000.0
            )
        with pytest.raises(ValidationError, match="不适用字段"):
            OrbitFamilySpec(orbit_type="nrho", max_amplitude_km=5000.0)
        with pytest.raises(ValidationError, match="sampling_mode"):
            OrbitFamilySpec(orbit_type="lissajous", sampling_mode="grid")
        with pytest.raises(ValidationError, match="continuation_direction"):
            OrbitFamilySpec(orbit_type="short_period_orbit", continuation_direction="sideways")
        with pytest.raises(ValidationError, match="min_amplitude_km"):
            OrbitFamilySpec(orbit_type="short_period_orbit", min_amplitude_km=1000.0)
        with pytest.raises(ValidationError, match="libration_point"):
            OrbitFamilySpec(orbit_type="long_period_orbit", libration_point=2)
        with pytest.raises(ValidationError, match="match_tolerance_km"):
            OrbitFamilySpec(orbit_type="horseshoe", match_tolerance_km=0.0)
        with pytest.raises(ValidationError, match="不绑定平动点"):
            OrbitFamilySpec(orbit_type="dro", libration_point=1)
        with pytest.raises(ValidationError, match="不适用字段"):
            OrbitFamilySpec(orbit_type="dro", north_south=1)
        with pytest.raises(ValidationError, match="不适用字段"):
            OrbitFamilySpec(orbit_type="dro", continuation_direction="decrease-x0")
        with pytest.raises(ValidationError, match="min_amplitude_km"):
            OrbitFamilySpec(orbit_type="dro", min_amplitude_km=1700.0)
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            OrbitFamilySpec(orbit_type="dro", max_amplitude_km=480000.1)
        with pytest.raises(ValidationError, match="min_amplitude_km 必须小于"):
            OrbitFamilySpec(orbit_type="dro", min_amplitude_km=30000.0, max_amplitude_km=20000.0)
        with pytest.raises(ValidationError, match="sampling_mode"):
            OrbitFamilySpec(orbit_type="dro", sampling_mode="grid")
        with pytest.raises(ValidationError, match="不绑定平动点"):
            OrbitFamilySpec(orbit_type="direct_prograde_orbit", libration_point=1)
        with pytest.raises(ValidationError, match="不适用字段"):
            OrbitFamilySpec(orbit_type="direct_prograde_orbit", north_south=1)
        with pytest.raises(ValidationError, match="min_amplitude_km"):
            OrbitFamilySpec(orbit_type="direct_prograde_orbit", min_amplitude_km=1700.0)
        with pytest.raises(ValidationError, match="max_amplitude_km"):
            OrbitFamilySpec(orbit_type="direct_prograde_orbit", max_amplitude_km=27500.1)
        with pytest.raises(ValidationError, match="min_amplitude_km 必须小于"):
            OrbitFamilySpec(
                orbit_type="direct_prograde_orbit",
                min_amplitude_km=20000.0,
                max_amplitude_km=15000.0,
            )
        with pytest.raises(ValidationError, match="sampling_mode"):
            OrbitFamilySpec(orbit_type="direct_prograde_orbit", sampling_mode="grid")
        with pytest.raises(ValidationError, match="continuation_direction"):
            OrbitFamilySpec(orbit_type="direct_prograde_orbit", continuation_direction="sideways")
        with pytest.raises(ValidationError, match="不绑定平动点"):
            OrbitFamilySpec(orbit_type="resonant_orbit", libration_point=1)
        with pytest.raises(ValidationError, match="不适用字段"):
            OrbitFamilySpec(orbit_type="resonant_orbit", north_south=1)
        with pytest.raises(ValidationError, match="共振比 1:3（prograde）不支持"):
            OrbitFamilySpec(orbit_type="resonant_orbit", resonance_p=1, resonance_q=3)
        with pytest.raises(ValidationError, match="共振比 1:2（retrograde）不支持"):
            OrbitFamilySpec(
                orbit_type="resonant_orbit",
                resonance_p=1,
                resonance_q=2,
                resonance_direction="retrograde",
            )
        with pytest.raises(ValidationError, match="resonance_direction"):
            OrbitFamilySpec(orbit_type="resonant_orbit", resonance_direction="sideways")
        with pytest.raises(ValidationError, match="不适用字段"):
            OrbitFamilySpec(orbit_type="dro", resonance_direction="prograde")
        with pytest.raises(ValidationError, match="min_amplitude_km"):
            OrbitFamilySpec(orbit_type="resonant_orbit", min_amplitude_km=110000.0)
        with pytest.raises(ValidationError, match="min_amplitude_km 必须小于"):
            OrbitFamilySpec(
                orbit_type="resonant_orbit", min_amplitude_km=160000.0, max_amplitude_km=150000.0
            )
        with pytest.raises(ValidationError, match="sampling_mode"):
            OrbitFamilySpec(orbit_type="resonant_orbit", sampling_mode="grid")
        with pytest.raises(ValidationError, match="libration_point"):
            OrbitFamilySpec(orbit_type="figure_eight", libration_point=1)
        with pytest.raises(ValidationError, match="不适用字段"):
            OrbitFamilySpec(orbit_type="ring", max_amplitude_km=1000.0)
        with pytest.raises(ValidationError, match="max_x0_km"):
            OrbitFamilySpec(orbit_type="figure_eight", max_x0_km=500000.0)
        with pytest.raises(ValidationError, match="min_x0_km 必须小于"):
            OrbitFamilySpec(orbit_type="ring", min_x0_km=450000.0, max_x0_km=445000.0)
        with pytest.raises(ValidationError, match="sampling_mode"):
            OrbitFamilySpec(orbit_type="ring", sampling_mode="full-period-pal")

    @pytest.mark.parametrize("orbit_type", ["HALO", "DRO", "SPO", "LPO", "RO"])
    def test_uppercase_family_type_is_rejected(self, orbit_type):
        """族生成请求同样按精确值匹配小写闭值。"""
        with pytest.raises(ValidationError, match="orbit_type"):
            OrbitFamilySpec(orbit_type=orbit_type)


class TestResponses:
    def test_design_response_serializes_public_geometry(self):
        response = OrbitDesignDetails(
            status="converged",
            cause="none",
            message="任务完成",
            orbit_type="dro",
            epoch_utc="2024-01-01T00:00:00.000",
            duration_day=365.25,
            initial_state=[0.0] * 6,
            cr3bp_jacobi=3.16,
            correction_iterations=4,
            force_config={},
            mu=Datum.DE421.mu,
            states=[[0.0] * 6],
            times=[0.0],
            ephemeris={"position_km": [[0.0, 0.0, 0.0]]},
        )
        dumped = response.model_dump()
        assert dumped["mu"] == pytest.approx(Datum.DE421.mu)
        assert dumped["states"] == [[0.0] * 6]

        optional = response.model_copy(update={"mu": None, "states": [], "times": []})
        assert optional.mu is None
        assert optional.states == []

    def test_control_response_allows_missing_optional_geometry(self):
        response = ControlOrbitResponse(
            status="converged",
            cause="none",
            message="任务完成",
            num_failed=0,
            sk_statistic={"rows": [], "num_failed": 0},
            maneuvers={"mjd_tdb": [], "delta_v_mps": []},
        )
        assert response.controlled_ephemeris is None
        assert response.mu is None
        request = ControlOrbitRequest(input_ephemeris="x", mu=Datum.DE421.mu)
        assert request.mu == pytest.approx(Datum.DE421.mu)
        assert ControlOrbitRequest(input_ephemeris="x").mu is None

    @pytest.mark.parametrize(
        ("status", "cause"),
        [
            (ConvergenceState.ITERATING, FailureCause.NONE),
            (ConvergenceState.CONVERGED, FailureCause.UNKNOWN),
        ],
    )
    def test_rejects_invalid_status_triplet(self, status, cause):
        with pytest.raises(ValidationError):
            ControlOrbitResponse(
                status=status,
                cause=cause,
                message="非法状态",
                num_failed=0,
                sk_statistic={"rows": [], "num_failed": 0},
                maneuvers={"mjd_tdb": [], "delta_v_mps": []},
            )


class TestFamilyGenerationResponse:
    def test_is_pydantic_response_and_orbit_family(self):
        response = OrbitFamilyDetails(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="轨道族生成完成",
            orbits=[],
            family_type="halo",
            metadata={"periodicity": "periodic"},
            requested_members=2,
            generated_members=0,
        )

        assert isinstance(response, OrbitFamily)
        assert response.periodicity == "periodic"
        assert response.model_dump()["status"] is ConvergenceState.CONVERGED

    def test_rejects_member_count_mismatch(self):
        with pytest.raises(ValidationError):
            OrbitFamilyDetails(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="轨道族生成完成",
                orbits=[],
                family_type="halo",
                metadata={},
                requested_members=2,
                generated_members=1,
            )
