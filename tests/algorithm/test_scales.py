"""算法层通用尺度函数测试。"""

from __future__ import annotations

import dataclasses

import pytest

from e2m2e.algorithm.scales import soi_laplace_moon
from e2m2e.data.constants import PRIMER_DEFAULTS

pytestmark = pytest.mark.theory


def test_soi_laplace_moon_matches_primer_formula():
    assert soi_laplace_moon() == pytest.approx(66010.0, rel=1e-4)
    assert soi_laplace_moon() == pytest.approx(
        PRIMER_DEFAULTS.moon_a_km * (PRIMER_DEFAULTS.moon_gm / PRIMER_DEFAULTS.earth_gm) ** 0.4
    )


def test_soi_laplace_moon_uses_explicit_constants():
    custom = dataclasses.replace(PRIMER_DEFAULTS, moon_a_km=2.0 * PRIMER_DEFAULTS.moon_a_km)
    assert soi_laplace_moon(custom) == pytest.approx(2.0 * soi_laplace_moon())
