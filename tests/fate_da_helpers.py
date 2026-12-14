"""地心宿命 DA 绑定测试的输入构造辅助。

绑定测试留在主仓库，输入根数与距离阈值按原制图场景复算，不依赖已迁出的分区分析包。
"""

from __future__ import annotations

import math
from types import SimpleNamespace
from typing import Any

import numpy as np

from e2m2e.data.constants import PRIMER_DEFAULTS as _C
from e2m2e.integrators import Da, require_rust_extension


def _make_scenario() -> SimpleNamespace:
    inc_rad = math.radians(_C.moon_inc_deg)
    raan_rad = math.radians(311.07)
    argp_rad = math.radians(175.84)
    moon_elements = (
        _C.moon_a_km,
        _C.moon_ecc,
        inc_rad,
        raan_rad,
        argp_rad,
        0.0,
    )
    sun_argp = math.radians(103.0)
    moon_true_long = raan_rad + argp_rad
    sun_elements = (_C.sun_a_km, _C.sun_ecc, 0.0, 0.0, sun_argp, moon_true_long - sun_argp)
    return SimpleNamespace(
        raan_deg=311.07,
        argp_deg=355.84,
        moon_elements=moon_elements,
        sun_elements=sun_elements,
    )


ECLIPSE_EPOCH_SCENARIO = _make_scenario()


def hill_radius_moon(constants: Any = _C) -> float:
    c = constants
    return c.moon_a_km * (c.moon_gm / (3.0 * c.earth_gm)) ** (1.0 / 3.0)


def hill_radius_earth(constants: Any = _C) -> float:
    c = constants
    return c.sun_a_km * (c.earth_gm / (3.0 * c.sun_gm)) ** (1.0 / 3.0)


def _solve_kepler(mean_anom_rad: float, ecc: float) -> float:
    ecc_anom = mean_anom_rad
    for _ in range(60):
        residual = ecc_anom - ecc * math.sin(ecc_anom) - mean_anom_rad
        ecc_anom -= residual / (1.0 - ecc * math.cos(ecc_anom))
        if abs(residual) < 1e-14:
            break
    return ecc_anom


def elements_to_state(
    a_km: float,
    ecc: float,
    inc_rad: float,
    raan_rad: float,
    argp_rad: float,
    mean_anom_rad: float,
    gm_km3_s2: float,
) -> np.ndarray:
    ecc_anom = _solve_kepler(mean_anom_rad, ecc)
    r_km = a_km * (1.0 - ecc * math.cos(ecc_anom))
    cos_f = (math.cos(ecc_anom) - ecc) / (1.0 - ecc * math.cos(ecc_anom))
    sin_f = math.sqrt(1.0 - ecc * ecc) * math.sin(ecc_anom) / (1.0 - ecc * math.cos(ecc_anom))
    x_p, y_p = r_km * cos_f, r_km * sin_f
    p = a_km * (1.0 - ecc * ecc)
    v_factor = math.sqrt(gm_km3_s2 / p)
    vx_p = -v_factor * sin_f
    vy_p = v_factor * (ecc + cos_f)
    (so, co), (si, ci), (sw, cw) = (
        (math.sin(raan_rad), math.cos(raan_rad)),
        (math.sin(inc_rad), math.cos(inc_rad)),
        (math.sin(argp_rad), math.cos(argp_rad)),
    )
    r11, r12 = co * cw - so * sw * ci, -co * sw - so * cw * ci
    r21, r22 = so * cw + co * sw * ci, -so * sw + co * cw * ci
    r31, r32 = sw * si, cw * si
    return np.array(
        [
            r11 * x_p + r12 * y_p,
            r21 * x_p + r22 * y_p,
            r31 * x_p + r32 * y_p,
            r11 * vx_p + r12 * vy_p,
            r21 * vx_p + r22 * vy_p,
            r31 * vx_p + r32 * vy_p,
        ]
    )


def _solve_kepler_da(mean_anom_rad: float, ecc: Any) -> Any:
    ecc_anom = Da.constant(mean_anom_rad)
    for _ in range(60):
        residual = ecc_anom - ecc * ecc_anom.sin() - mean_anom_rad
        if abs(residual.cons()) < 1e-14:
            break
        ecc_anom = ecc_anom - residual / (Da.constant(1.0) - ecc * ecc_anom.cos())
    return ecc_anom


def elements_to_state_da(
    a_km: Any,
    ecc: Any,
    inc_rad: float,
    raan_rad: float,
    argp_rad: float,
    mean_anom_rad: float,
    gm_km3_s2: float,
) -> tuple[Any, ...]:
    require_rust_extension("Da")
    e_anom = _solve_kepler_da(mean_anom_rad, ecc)
    cos_e = e_anom.cos()
    sin_e = e_anom.sin()
    one_minus = Da.constant(1.0) - ecc * cos_e
    r_km = a_km * one_minus
    cos_f = (cos_e - ecc) / one_minus
    sin_f = (Da.constant(1.0) - ecc * ecc).sqrt() * sin_e / one_minus
    p_km = a_km * (Da.constant(1.0) - ecc * ecc)
    v_factor = (Da.constant(gm_km3_s2) / p_km).sqrt()
    x_p = r_km * cos_f
    y_p = r_km * sin_f
    vx_p = -(v_factor * sin_f)
    vy_p = v_factor * (ecc + cos_f)
    (so, co), (si, ci), (sw, cw) = (
        (math.sin(raan_rad), math.cos(raan_rad)),
        (math.sin(inc_rad), math.cos(inc_rad)),
        (math.sin(argp_rad), math.cos(argp_rad)),
    )
    r11, r12 = co * cw - so * sw * ci, -co * sw - so * cw * ci
    r21, r22 = so * cw + co * sw * ci, -so * sw + co * cw * ci
    r31, r32 = sw * si, cw * si
    return (
        x_p * r11 + y_p * r12,
        x_p * r21 + y_p * r22,
        x_p * r31 + y_p * r32,
        vx_p * r11 + vy_p * r12,
        vx_p * r21 + vy_p * r22,
        vx_p * r31 + vy_p * r32,
    )
