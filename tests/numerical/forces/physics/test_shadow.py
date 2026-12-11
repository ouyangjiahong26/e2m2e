"""ConicalShadowModel 圆锥阴影模型的几何物理验证。

覆盖纯几何路径：全光照、深本影、半影（透镜公式对照）、环食、检查分支、
解析边界时刻与双遮挡时域区间，以及多遮挡体合成（GMT-6543）与多体误差界。
构造与半径表的约定见 ``contract/test_shadow.py``。
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from e2m2e.algorithm.forces.shadow import ConicalShadowModel
from e2m2e.data.constants import AU_KM
from e2m2e.data.constants.bodies import EARTH, MOON, SUN

pytestmark = pytest.mark.force

# 遮挡体半径与阴影模型内部表同源（shadow._BODY_RADII_KM 亦取这些常量）。
_R_EARTH = EARTH.gravity_ref_radius_km
_R_MOON = MOON.mean_radius_km
_R_SUN = SUN.mean_radius_km


def test_body_flux_factor_full_sun_returns_one() -> None:
    """SC 远离遮挡体、日体角距远大于视角径之和时返回全光照 1.0。"""
    model = ConicalShadowModel()
    sun_pos = np.array([0.0, 0.0, 0.0])
    body_pos = np.array([AU_KM, 0.0, 0.0])
    # 体正上方 10000 km，明显在阴影锥外
    sc_pos = np.array([AU_KM, 1.0e7, 0.0])

    flux = model._body_flux_factor(sc_pos, body_pos, sun_pos, _R_EARTH, _R_SUN)
    assert flux == pytest.approx(1.0)


def test_body_flux_factor_deep_umbra_returns_zero() -> None:
    """SC 在遮挡体背日轴上、深本影锥内时光照份额为 0.0。"""
    model = ConicalShadowModel()
    sun_pos = np.array([0.0, 0.0, 0.0])
    body_pos = np.array([AU_KM, 0.0, 0.0])
    # 地球背日侧 ~地月距离处，c=0 < b-a，属于本影
    sc_pos = np.array([AU_KM + 384000.0, 0.0, 0.0])

    flux = model._body_flux_factor(sc_pos, body_pos, sun_pos, _R_EARTH, _R_SUN)
    assert flux == pytest.approx(0.0, abs=1e-15)


def _lens_overlap_flux(a: float, b: float, c: float) -> float:
    """独立参考：两圆（角径 a、b、圆心距 c）重叠面积的光照份额。

    标准透镜面积公式（与 GMAT 的 x-y 表述代数等价但形式不同，作交叉验证）。
    """
    area = (
        a * a * np.arccos((c * c + a * a - b * b) / (2.0 * c * a))
        + b * b * np.arccos((c * c + b * b - a * a) / (2.0 * c * b))
        - 0.5 * np.sqrt(max(0.0, (a + b + c) * (-a + b + c) * (a - b + c) * (a + b - c)))
    )
    return 1.0 - area / (np.pi * a * a)


def test_body_flux_factor_penumbra_matches_lens_formula() -> None:
    """半影区内的点给出 0 < flux < 1，与独立透镜面积公式一致（驱动 M&G 面积分支）。"""
    model = ConicalShadowModel()
    sun_pos = np.array([0.0, 0.0, 0.0])
    body_pos = np.array([AU_KM, 0.0, 0.0])
    # 背日侧 1e6 km、偏轴 5000 km，落在半影内
    sc_pos = np.array([AU_KM + 1.0e6, 5000.0, 0.0])

    flux = model._body_flux_factor(sc_pos, body_pos, sun_pos, _R_EARTH, _R_SUN)
    assert 0.0 < flux < 1.0

    # 独立参考：从同一几何重算 a, b, c，套透镜公式
    sc_to_sun = sun_pos - sc_pos
    sc_to_body = body_pos - sc_pos
    d_sun = np.linalg.norm(sc_to_sun)
    d_body = np.linalg.norm(sc_to_body)
    a = np.arcsin(_R_SUN / d_sun)
    b = np.arcsin(_R_EARTH / d_body)
    c = np.arccos(np.dot(sc_to_sun, sc_to_body) / (d_sun * d_body))
    expected = _lens_overlap_flux(a, b, c)
    np.testing.assert_allclose(flux, expected, rtol=1e-9)


def test_body_flux_factor_umbra_boundary_cone_tip_is_zero() -> None:
    """本影锥尖（遮挡体与太阳表现等大、c=0）处取 0.0（验收判据：本影边界光压=0）。"""
    model = ConicalShadowModel()
    sun_pos = np.array([0.0, 0.0, 0.0])
    body_pos = np.array([AU_KM, 0.0, 0.0])
    # 本影锥尖距离 d = Rb·AU/(Rs-Rb)，此处 b=a、c=0
    d_tip = _R_EARTH * AU_KM / (_R_SUN - _R_EARTH)
    sc_pos = np.array([AU_KM + d_tip, 0.0, 0.0])

    flux = model._body_flux_factor(sc_pos, body_pos, sun_pos, _R_EARTH, _R_SUN)
    assert flux == pytest.approx(0.0, abs=1e-6)


def test_body_flux_factor_anteumbra_matches_one_minus_b2_over_a2() -> None:
    """环形食（遮挡体小于太阳、c <= a-b）时取 1-(b/a)^2。"""
    model = ConicalShadowModel()
    # 小天体（R=1000 km）置于 SC 与太阳之间、在日盘内，属于环形食
    sun_pos = np.array([0.0, 0.0, 0.0])
    sc_pos = np.array([1.0e7, 0.0, 0.0])
    body_pos = np.array([1.0e7 - 1.0e5, 0.0, 0.0])
    r_body = 1000.0

    flux = model._body_flux_factor(sc_pos, body_pos, sun_pos, r_body, _R_SUN)

    d_sun = np.linalg.norm(sun_pos - sc_pos)
    d_body = np.linalg.norm(body_pos - sc_pos)
    a = np.arcsin(_R_SUN / d_sun)
    b = np.arcsin(r_body / d_body)
    expected = 1.0 - (b / a) ** 2
    np.testing.assert_allclose(flux, expected, rtol=1e-12)


def test_body_flux_factor_sunny_side_is_full_sun() -> None:
    """SC 在遮挡体向日侧（体在 SC 背后）时返回全光照 1.0（c=pi >> a+b）。"""
    model = ConicalShadowModel()
    sun_pos = np.array([0.0, 0.0, 0.0])
    body_pos = np.array([AU_KM, 0.0, 0.0])
    # SC 在体与太阳之间（向日侧 1e5 km）
    sc_pos = np.array([AU_KM - 1.0e5, 0.0, 0.0])

    flux = model._body_flux_factor(sc_pos, body_pos, sun_pos, _R_EARTH, _R_SUN)
    assert flux == pytest.approx(1.0)


def _shadow_boundary_half_widths(distance_behind_earth: float) -> tuple[float, float]:
    """背日侧固定轴向距离处的本影与半影边界横向偏移，单位 km。

    取太阳在原点、地球在 (AU_KM, 0)，两者都按圆盘处理。本影边界是同时与两圆
    同侧相切的外公切线，半影边界是在两圆之间穿过的内公切线。对背日侧竖直线
    x = AU_KM + d，设公切线为 n·x = R_sun，n 为单位法向，则交点纵坐标为
    (R_sun - n_x (AU_KM + d)) / n_y。外公切线取 n_x = (R_sun - R_earth) / AU_KM，
    内公切线取 n_x = (R_sun + R_earth) / AU_KM。化简后本影半宽为
    (R_earth - n_x d) / n_y，半影半宽为 (R_earth + n_x d) / n_y。推导只用公切线
    几何，不调用被测实现的角径或透镜面积公式。
    """
    n_umbra_x = (_R_SUN - _R_EARTH) / AU_KM
    n_umbra_y = math.sqrt(1.0 - n_umbra_x * n_umbra_x)
    umbra = (_R_EARTH - n_umbra_x * distance_behind_earth) / n_umbra_y
    n_penumbra_x = (_R_SUN + _R_EARTH) / AU_KM
    n_penumbra_y = math.sqrt(1.0 - n_penumbra_x * n_penumbra_x)
    penumbra = (_R_EARTH + n_penumbra_x * distance_behind_earth) / n_penumbra_y
    return umbra, penumbra


@pytest.mark.parametrize("distance_behind_earth", [1.0e5, 5.0e5])
def test_body_flux_factor_analytic_shadow_boundary_times(
    distance_behind_earth: float,
) -> None:
    """横向匀速穿越时，四个阴影边界时刻的光照份额与解析公切线一致。

    航天器在 Earth 背日侧固定轴向距离 d 处沿 y 方向以 1 km/s 运动，
    y(t) = r_penumbra - t。解析公切线给出本影半宽 r_umbra 与半影半宽
    r_penumbra。半影进入、本影进入、本影离开、半影离开的时刻依次为
    0、(r_p - r_u)、(r_p + r_u)、2 r_p，单位秒。边界处光照份额取值为本影边界 0，
    半影外边界 1。
    """
    model = ConicalShadowModel()
    sun_pos = np.zeros(3)
    earth_pos = np.array([AU_KM, 0.0, 0.0])
    umbra, penumbra = _shadow_boundary_half_widths(distance_behind_earth)
    assert 0.0 < umbra < penumbra

    def flux_at(elapsed: float) -> float:
        sc_pos = np.array([AU_KM + distance_behind_earth, penumbra - elapsed, 0.0])
        return model._body_flux_factor(sc_pos, earth_pos, sun_pos, _R_EARTH, _R_SUN)

    t_umbra_entry = penumbra - umbra
    t_umbra_exit = penumbra + umbra
    t_penumbra_exit = 2.0 * penumbra
    assert 0.0 < t_umbra_entry < t_umbra_exit < t_penumbra_exit

    assert flux_at(-1.0) == pytest.approx(1.0, abs=1e-12)
    assert flux_at(0.0) == pytest.approx(1.0, abs=1e-9)
    assert flux_at(t_umbra_entry) == pytest.approx(0.0, abs=1e-6)
    assert flux_at(t_umbra_exit) == pytest.approx(0.0, abs=1e-6)
    assert flux_at(t_penumbra_exit) == pytest.approx(1.0, abs=1e-9)
    assert flux_at(t_penumbra_exit + 1.0) == pytest.approx(1.0, abs=1e-12)

    for elapsed in (0.5 * t_umbra_entry, 0.5 * (t_umbra_exit + t_penumbra_exit)):
        flux = flux_at(elapsed)
        assert 0.0 < flux < 1.0
    assert flux_at(0.5 * (t_umbra_entry + t_umbra_exit)) == pytest.approx(0.0, abs=1e-15)


def test_body_flux_factor_guard_sun_radius_ge_dsun() -> None:
    """检查分支：sun_radius >= satToSunDist（SC 在日冕内）时取 1.0，避免 arcsin 定义域错。"""
    model = ConicalShadowModel()
    sun_pos = np.array([0.0, 0.0, 0.0])
    body_pos = np.array([AU_KM, 0.0, 0.0])
    # SC 距太阳 1e5 km << sun_radius(695700)，进入该检查分支
    sc_pos = np.array([1.0e5, 0.0, 0.0])

    flux = model._body_flux_factor(sc_pos, body_pos, sun_pos, _R_EARTH, _R_SUN)
    assert flux == pytest.approx(1.0)


def test_body_flux_factor_guard_body_radius_ge_dbody() -> None:
    """检查分支：body_radius >= satToBodyDist（SC 在遮挡体内）时取 0.0。"""
    model = ConicalShadowModel()
    sun_pos = np.array([0.0, 0.0, 0.0])
    body_pos = np.array([AU_KM, 0.0, 0.0])
    # SC 距地心 1000 km << R_EARTH，进入该检查分支
    sc_pos = np.array([AU_KM + 1000.0, 0.0, 0.0])

    flux = model._body_flux_factor(sc_pos, body_pos, sun_pos, _R_EARTH, _R_SUN)
    assert flux == pytest.approx(0.0)


# --------------------------- 多遮挡体合成（GMT-6543）---------------------------


def _combine(model, factors, angular_radii, sep_angles):
    """构造体方向单位向量（均在 xy 平面，依次偏移 sep_angles）后调用合成。"""
    dirs = [np.array([np.cos(s), np.sin(s), 0.0]) for s in sep_angles]
    return model._combine_body_fluxes(list(factors), list(angular_radii), dirs)


def test_combine_single_partial_body_passthrough() -> None:
    """单体部分阴影时直接返回该体的份额。"""
    model = ConicalShadowModel()
    flux = _combine(model, [0.6], [0.01], [0.0])
    assert flux == pytest.approx(0.6)


def test_combine_any_umbra_short_circuits_to_zero() -> None:
    """任一遮挡体处于本影（factor=0）时总份额为 0。"""
    model = ConicalShadowModel()
    flux = _combine(model, [0.0, 0.5], [0.01, 0.01], [0.0, 0.05])
    assert flux == pytest.approx(0.0)


def test_combine_two_partials_non_overlapping_inclusion_exclusion() -> None:
    """两体部分阴影、日盘上不重叠（a1+a2 < c12）时取 f1+f2-1（包容排斥）。"""
    model = ConicalShadowModel()
    # a1+a2 = 0.02 < c12 = 0.05，两圆不重叠
    flux = _combine(model, [0.7, 0.8], [0.01, 0.01], [0.0, 0.05])
    assert flux == pytest.approx(0.7 + 0.8 - 1.0)


def test_combine_two_partials_overlapping_takes_min() -> None:
    """两体部分阴影、日盘上重叠（a1+a2 >= c12）时取 min(f1, f2)。"""
    model = ConicalShadowModel()
    # a1+a2 = 0.02 >= c12 = 0.01，两圆重叠
    flux = _combine(model, [0.7, 0.8], [0.01, 0.01], [0.0, 0.01])
    assert flux == pytest.approx(0.7)


def test_combine_one_full_one_partial_takes_min() -> None:
    """一个遮挡体全光照(f=1)、另一个部分阴影时取 min，等于部分阴影的值。"""
    model = ConicalShadowModel()
    flux = _combine(model, [1.0, 0.6], [0.01, 0.01], [0.0, 0.05])
    assert flux == pytest.approx(0.6)


# --------------------------- 多体合成误差界 ---------------------------


def _circle_overlap_area(radius_a: float, radius_b: float, distance: float) -> float:
    """两圆交叠面积的解析式，独立于被测实现的透镜面积公式。

    圆心距不小于半径和时不相交，不大于半径差时小圆完全包含，其余用两段
    扇形面积减去两个三角形合成的四边形面积，三角形面积用海伦公式。
    """
    if distance >= radius_a + radius_b:
        return 0.0
    if distance <= abs(radius_a - radius_b):
        return math.pi * min(radius_a, radius_b) ** 2
    cos_a = (distance * distance + radius_a * radius_a - radius_b * radius_b) / (
        2.0 * distance * radius_a
    )
    cos_b = (distance * distance + radius_b * radius_b - radius_a * radius_a) / (
        2.0 * distance * radius_b
    )
    triangle_twice = 0.5 * math.sqrt(
        max(
            0.0,
            (-distance + radius_a + radius_b)
            * (distance + radius_a - radius_b)
            * (distance - radius_a + radius_b)
            * (distance + radius_a + radius_b),
        )
    )
    return (
        radius_a * radius_a * math.acos(cos_a)
        + radius_b * radius_b * math.acos(cos_b)
        - triangle_twice
    )


def _scene(
    model: ConicalShadowModel,
    sun_angular_radius: float,
    entries: list[tuple[float, float, float]],
) -> tuple[list[float], list[float], list[np.ndarray]]:
    """构造 SC 在原点、日心在 +x 的 3D 场景。

    ``entries`` 每项为 (天体半径 km, 视角径 rad, 与日心的角距 rad)。角距取负
    表示遮挡体位于日心的另一侧。返回单体光照份额、视角径与方向单位向量。
    """
    sun_distance = _R_SUN / math.sin(sun_angular_radius)
    sun_pos = np.array([sun_distance, 0.0, 0.0])
    factors: list[float] = []
    angular_radii: list[float] = []
    directions: list[np.ndarray] = []
    for body_radius, angular_radius, offset in entries:
        body_distance = body_radius / math.sin(angular_radius)
        direction = np.array([math.cos(offset), math.sin(offset), 0.0])
        body_pos = body_distance * direction
        factor = model._body_flux_factor(np.zeros(3), body_pos, sun_pos, body_radius, _R_SUN)
        factors.append(float(factor))
        angular_radii.append(angular_radius)
        directions.append(direction)
    return factors, angular_radii, directions


def test_combine_two_overlapping_discs_inside_sun_matches_area_bound() -> None:
    """两体小圆都完全落在日面内且互相重叠时的精确并集对照。

    单体份额为 1-(b/a)^2。合成取 min，与精确并集之差等于（较小遮挡面积减两圆
    交叠面积）除以日面面积。
    """
    model = ConicalShadowModel()
    sun_angular_radius = 0.005
    earth_angular_radius = 0.0012
    earth_offset = 0.0020
    moon_angular_radius = 0.0009
    moon_offset = 0.0032

    factors, angular_radii, directions = _scene(
        model,
        sun_angular_radius,
        [
            (_R_EARTH, earth_angular_radius, earth_offset),
            (_R_MOON, moon_angular_radius, moon_offset),
        ],
    )
    flux = model._combine_body_fluxes(factors, angular_radii, directions)

    sun_area = math.pi * sun_angular_radius**2
    earth_area = math.pi * earth_angular_radius**2
    moon_area = math.pi * moon_angular_radius**2
    overlap = _circle_overlap_area(
        earth_angular_radius, moon_angular_radius, abs(earth_offset - moon_offset)
    )
    exact_visible = 1.0 - (earth_area + moon_area - overlap) / sun_area
    bound = (min(earth_area, moon_area) - overlap) / sun_area

    assert factors[0] == pytest.approx(1.0 - (earth_angular_radius / sun_angular_radius) ** 2)
    assert factors[1] == pytest.approx(1.0 - (moon_angular_radius / sun_angular_radius) ** 2)
    assert flux == pytest.approx(min(factors))
    assert flux - exact_visible == pytest.approx(bound, rel=1e-12)


def test_combine_three_disjoint_discs_inside_sun_gives_worst_case_bound() -> None:
    """三体不相交小圆：min 与精确并集的差等于两个非最大遮挡面积之和除以日面面积。

    固定各遮挡面积时，互不相交使并集面积最大，因此不相交是 min 上界的最坏偏差，
    此处约 0.034。
    """
    model = ConicalShadowModel()
    sun_angular_radius = 0.005
    angular_radii = [0.0008, 0.0007, 0.0006]
    offsets = [0.0010, 0.0026, 0.0041]

    for index in range(3):
        assert offsets[index] + angular_radii[index] < sun_angular_radius
        for other in range(index):
            assert offsets[index] - offsets[other] > (angular_radii[index] + angular_radii[other])

    factors, body_radii, directions = _scene(
        model,
        sun_angular_radius,
        [
            (_R_EARTH, angular_radii[0], offsets[0]),
            (_R_MOON, angular_radii[1], offsets[1]),
            (_R_EARTH, angular_radii[2], offsets[2]),
        ],
    )
    flux = model._combine_body_fluxes(factors, body_radii, directions)

    sun_area = math.pi * sun_angular_radius**2
    areas = [math.pi * radius * radius for radius in angular_radii]
    exact_visible = 1.0 - sum(areas) / sun_area
    non_largest = sum(areas) - max(areas)

    assert flux == pytest.approx(min(factors))
    assert flux - exact_visible == pytest.approx(non_largest / sun_area, rel=1e-12)


def test_combine_earth_moon_simultaneous_occultation_against_disk_grid() -> None:
    """地球与月球同时部分遮挡日面的合成算例，用日面网格作独立 oracle。

    日面角半径 0.00465 rad，地球 0.0166 rad，月球 0.0248 rad。两遮挡圆都与日面
    部分相交，彼此交叠宽度约 0.0008 rad，中心角距约 0.0406 rad。400x400 网格
    给出精确光照份额约 0.003，min 给出约 0.410，高估约 0.408。网格加密到
    800x800 时该差变化小于 5e-5。
    """
    model = ConicalShadowModel()
    sun_angular_radius = 0.00465
    earth_angular_radius = 0.0166
    moon_angular_radius = 0.0248
    earth_offset = 0.0166
    moon_offset = -0.0240

    factors, angular_radii, directions = _scene(
        model,
        sun_angular_radius,
        [
            (_R_EARTH, earth_angular_radius, earth_offset),
            (_R_MOON, moon_angular_radius, moon_offset),
        ],
    )
    flux = model._combine_body_fluxes(factors, angular_radii, directions)

    # 每个遮挡体单独看都是半影，且两圆在日面上重叠。
    for factor in factors:
        assert 0.0 < factor < 1.0
    assert earth_angular_radius + moon_angular_radius > abs(earth_offset - moon_offset)

    grid_size = 400
    axis = (np.arange(grid_size) + 0.5) * (
        2.0 * sun_angular_radius / grid_size
    ) - sun_angular_radius
    x, y = np.meshgrid(axis, axis)
    inside_sun = x * x + y * y <= sun_angular_radius**2
    covered = ((x - earth_offset) ** 2 + y * y <= earth_angular_radius**2) | (
        (x - moon_offset) ** 2 + y * y <= moon_angular_radius**2
    )
    grid_visible = 1.0 - np.count_nonzero(covered & inside_sun) / np.count_nonzero(inside_sun)

    assert grid_visible < 0.01
    assert flux == pytest.approx(min(factors))
    assert flux >= grid_visible
    assert flux - grid_visible == pytest.approx(0.408, abs=1e-3)


# --------------------------- 双遮挡时域区间 ---------------------------


def _partial_coverage(
    sc_pos: np.ndarray,
    body_pos: np.ndarray,
    sun_pos: np.ndarray,
    body_radius: float,
) -> tuple[bool, float, float, float]:
    """独立角度几何：返回是否部分遮挡、太阳角径、天体角径与角距。

    部分遮挡指两个圆盘相交但谁也没有完全遮住对方，即
    |a - b| < c < a + b。这里只用 asin 与 acos 的角径定义，不调用被测实现。
    """
    sc_to_body = body_pos - sc_pos
    sc_to_sun = sun_pos - sc_pos
    d_body = float(np.linalg.norm(sc_to_body))
    d_sun = float(np.linalg.norm(sc_to_sun))
    a = math.asin(_R_SUN / d_sun)
    b = math.asin(body_radius / d_body)
    c = math.acos(float(np.dot(sc_to_body, sc_to_sun)) / (d_body * d_sun))
    return abs(a - b) < c < a + b, a, b, c


def test_dual_occlusion_partial_coverage_duration_at_one_km_per_second() -> None:
    """地球与月球同时部分遮挡日面的合成直线穿越时长。

    场景取 #983 的角几何：日面角半径 0.00465 rad，地球 0.0166 rad，月球
    0.0248 rad，两者中心相对日心偏移 +0.0166 rad 与 -0.0240 rad。航天器在
    场景原点沿 +y 方向以 1 km/s 直线运动。用独立的角径与角距公式求两盘同时
    部分遮挡的时间区间，得到约 -269.8 s 到 381.9 s，时长约 651.7 s。
    这是合成算例，不是具体任务轨道，速度取 DRO 量级的 1 km/s。
    """
    sun_angular_radius = 0.00465
    earth_angular_radius = 0.0166
    moon_angular_radius = 0.0248
    earth_offset = 0.0166
    moon_offset = -0.0240
    speed = 1.0

    sun_pos = np.array([_R_SUN / math.sin(sun_angular_radius), 0.0, 0.0])
    earth_pos = (_R_EARTH / math.sin(earth_angular_radius)) * np.array(
        [math.cos(earth_offset), math.sin(earth_offset), 0.0]
    )
    moon_pos = (_R_MOON / math.sin(moon_angular_radius)) * np.array(
        [math.cos(moon_offset), math.sin(moon_offset), 0.0]
    )

    # 构造把天体放在方向角 offset 上，盘心角距应等于声明的偏移。
    assert _partial_coverage(np.zeros(3), earth_pos, sun_pos, _R_EARTH)[3] == pytest.approx(
        earth_offset, abs=1e-12
    )
    assert _partial_coverage(np.zeros(3), moon_pos, sun_pos, _R_MOON)[3] == pytest.approx(
        abs(moon_offset), abs=1e-12
    )

    def both_partial(elapsed: float) -> bool:
        sc_pos = np.array([0.0, speed * elapsed, 0.0])
        earth_partial = _partial_coverage(sc_pos, earth_pos, sun_pos, _R_EARTH)[0]
        moon_partial = _partial_coverage(sc_pos, moon_pos, sun_pos, _R_MOON)[0]
        return earth_partial and moon_partial

    times = np.linspace(-2000.0, 2000.0, 4001)
    inside = np.array([both_partial(elapsed) for elapsed in times], dtype=bool)
    indices = np.flatnonzero(inside)
    assert indices.size > 0
    assert np.all(np.diff(indices) == 1)

    def refine(outside: float, inside_time: float) -> float:
        for _ in range(60):
            mid = 0.5 * (outside + inside_time)
            if both_partial(mid):
                inside_time = mid
            else:
                outside = mid
        return 0.5 * (outside + inside_time)

    entry = refine(times[indices[0] - 1], times[indices[0]])
    exit_time = refine(times[indices[-1] + 1], times[indices[-1]])
    duration = exit_time - entry

    assert entry == pytest.approx(-269.8, abs=1.0)
    assert exit_time == pytest.approx(381.9, abs=1.0)
    assert duration == pytest.approx(651.7, abs=1.0)

    model = ConicalShadowModel()
    sc_mid = np.array([0.0, speed * 0.5 * (entry + exit_time), 0.0])
    earth_flux = model._body_flux_factor(sc_mid, earth_pos, sun_pos, _R_EARTH, _R_SUN)
    moon_flux = model._body_flux_factor(sc_mid, moon_pos, sun_pos, _R_MOON, _R_SUN)
    assert 0.0 < earth_flux < 1.0
    assert 0.0 < moon_flux < 1.0

    sc_to_earth = earth_pos - sc_mid
    sc_to_moon = moon_pos - sc_mid
    separation = math.acos(
        float(np.dot(sc_to_earth, sc_to_moon))
        / (float(np.linalg.norm(sc_to_earth)) * float(np.linalg.norm(sc_to_moon)))
    )
    _, _, earth_radius_angle, _ = _partial_coverage(sc_mid, earth_pos, sun_pos, _R_EARTH)
    _, _, moon_radius_angle, _ = _partial_coverage(sc_mid, moon_pos, sun_pos, _R_MOON)
    assert earth_radius_angle + moon_radius_angle > separation
