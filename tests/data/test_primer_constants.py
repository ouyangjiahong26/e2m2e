"""Primer 常数节（constants.toml [primer]）加载与溯源测试。"""

from __future__ import annotations

import pytest

from e2m2e.data.constants import (
    AU_KM,
    PRIMER_CITATION,
    PRIMER_DEFAULTS,
    PRIMER_EARTH_GM,
    PRIMER_EARTH_GM_SOURCE,
    PRIMER_EARTH_J2,
    PRIMER_EARTH_J2_SOURCE,
    PRIMER_EARTH_REF_RADIUS_KM,
    PRIMER_EARTH_SIDEREAL_DAY_S,
    PRIMER_MOON_A_KM,
    PRIMER_MOON_A_KM_SOURCE,
    PRIMER_MOON_ECC,
    PRIMER_MOON_GM,
    PRIMER_MOON_INC_DEG,
    PRIMER_MOON_J2,
    PRIMER_SUN_A_AU,
    PRIMER_SUN_ECC,
    PRIMER_SUN_GM,
    ConstantSource,
    PrimerConstants,
)

pytestmark = pytest.mark.data


def test_primer_values_match_rosengren_2026_adopted_set():
    """[primer] 节 12 项常数 = 论文 §5 采用集（GM: SPICE，月根数: Simon 1994）。"""
    assert pytest.approx(1.08263552549e-3) == PRIMER_EARTH_J2
    assert pytest.approx(2.0322e-4) == PRIMER_MOON_J2
    assert pytest.approx(383397.7725) == PRIMER_MOON_A_KM
    assert pytest.approx(0.055545526) == PRIMER_MOON_ECC
    assert pytest.approx(5.15668983) == PRIMER_MOON_INC_DEG
    assert pytest.approx(1.0000010178) == PRIMER_SUN_A_AU
    assert pytest.approx(0.0167086342) == PRIMER_SUN_ECC
    assert pytest.approx(398600.4354360959) == PRIMER_EARTH_GM
    assert pytest.approx(4902.800066163796) == PRIMER_MOON_GM
    assert pytest.approx(1.327124400419393e11) == PRIMER_SUN_GM
    assert pytest.approx(6378.1363) == PRIMER_EARTH_REF_RADIUS_KM
    assert pytest.approx(86164.0905) == PRIMER_EARTH_SIDEREAL_DAY_S


def test_primer_sources_are_registered():
    """来源枚举已扩充 SIMON1994/GGM02/LEGNARO2024 并被 [primer] 节引用。"""
    assert ConstantSource.SIMON1994.value == "SIMON1994"
    assert ConstantSource.GGM02.value == "GGM02"
    assert ConstantSource.LEGNARO2024.value == "LEGNARO2024"
    assert PRIMER_EARTH_J2_SOURCE is ConstantSource.GGM02
    assert PRIMER_MOON_A_KM_SOURCE is ConstantSource.SIMON1994
    assert PRIMER_EARTH_GM_SOURCE is ConstantSource.NAIF


def test_primer_citation_names_the_primer():
    assert "Rosengren" in PRIMER_CITATION
    assert "Primer" in PRIMER_CITATION


def test_primer_defaults_assembles_the_primer_set():
    assert isinstance(PRIMER_DEFAULTS, PrimerConstants)
    assert PRIMER_DEFAULTS.moon_a_km == pytest.approx(PRIMER_MOON_A_KM)
    assert PRIMER_DEFAULTS.moon_gm == pytest.approx(PRIMER_MOON_GM)
    assert PRIMER_DEFAULTS.earth_gm == pytest.approx(PRIMER_EARTH_GM)


def test_moon_period_is_derived_not_hardcoded():
    """陷阱①：T_moon 必须解析派生（27.34460 天），不得硬编码 27.346。"""
    t_moon = PRIMER_DEFAULTS.moon_period_days
    assert t_moon == pytest.approx(27.34460, rel=1e-5)
    assert abs(t_moon - 27.346) > 1.0e-3


def test_primer_derived_properties_follow_the_constant_set():
    assert PRIMER_DEFAULTS.moon_mass_parameter == pytest.approx(
        PRIMER_DEFAULTS.moon_gm / (PRIMER_DEFAULTS.earth_gm + PRIMER_DEFAULTS.moon_gm)
    )
    assert PRIMER_DEFAULTS.sun_a_km == pytest.approx(PRIMER_DEFAULTS.sun_a_au * AU_KM)
    expected_n = (
        (PRIMER_DEFAULTS.earth_gm + PRIMER_DEFAULTS.moon_gm) / PRIMER_DEFAULTS.moon_a_km**3
    ) ** 0.5
    assert PRIMER_DEFAULTS.cr3bp_mean_motion_rad_s == pytest.approx(expected_n)
