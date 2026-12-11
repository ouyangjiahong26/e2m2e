"""CR3BP 族与共振图的解析核对（#1002）。

族表与共振图的重计算需要几分钟，默认 pytest 只跑单条种子、几条半径的族延拓与合成
族表上的共振定位。
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.crtbp_family import (  # noqa: E402
    IN_PLANE_SHIFT,
    OMEGA_E,
    SYMPLECTIC_J,
    FamilyMember,
    cr3bp_hamiltonian,
    cr3bp_rhs,
    dro_seed,
    family_crtbp,
    family_map,
    load_products,
    write_products,
)

pytestmark = pytest.mark.orchestration

#: 冒烟用的三条截面半径，LU。
_RADII = (0.10, 0.11, 0.12)


def test_rhs_matches_finite_difference_jacobian() -> None:
    """右端项与变分矩阵一致，Jacobi 常数在短弧上守恒。"""
    state = np.array([1.05, 0.02, 0.03, -0.1, -0.35, 0.05])
    rhs, jacobian = cr3bp_rhs(state)
    step = 1e-7
    numeric = np.empty((6, 6))
    for column in range(6):
        offset = np.zeros(6)
        offset[column] = step
        numeric[:, column] = (cr3bp_rhs(state + offset)[0] - cr3bp_rhs(state - offset)[0]) / (
            2.0 * step
        )
    assert np.allclose(numeric, jacobian, atol=1e-8)
    initial = cr3bp_hamiltonian(state)
    assert abs(cr3bp_hamiltonian(state + 1e-6 * rhs) - initial) < 1e-8


def test_dro_seed_is_periodic_and_retrograde() -> None:
    """半周期打靶给出闭合、稳定、逆行的周期轨道。"""
    seed = dro_seed(0.11)
    assert seed.closure < 1e-9
    assert abs(seed.winding + 1.0) < 1e-6
    assert seed.min_angular_rate < 0.0 and seed.max_angular_rate < 0.0
    assert seed.symplectic_defect < 1e-8
    assert seed.hamiltonian_drift < 1e-9
    assert np.max(np.abs(np.abs(seed.modifiers) - 1.0)) < 5e-6
    assert np.allclose(seed.monodromy.T @ SYMPLECTIC_J @ seed.monodromy, SYMPLECTIC_J, atol=1e-8)


def test_family_tracks_continuous_frequencies() -> None:
    """相邻成员的频率连续，全部成员线性稳定。"""
    members, failed = family_crtbp(np.array(_RADII), samples=257)
    assert failed == []
    assert len(members) == 3
    means = [member.mean_km for member in members]
    assert means[0] < means[1] < means[2]
    assert all(member.type_p == "elliptic" and member.type_v == "elliptic" for member in members)
    in_plane = [member.nu_p for member in members]
    vertical = [member.nu_v for member in members]
    assert max(abs(np.diff(in_plane))) < 0.1
    assert max(abs(np.diff(vertical))) < 0.1
    for member in members:
        assert member.closure < 1e-10
        assert member.symplectic_defect < 1e-8


def _raw_in_plane(size: float) -> float:
    """让修正后的面内频率在 46,000 km 处等于 ``omega_D - omega_E(1)``。"""
    target = 3.0 - OMEGA_E[0]
    centre = (target - IN_PLANE_SHIFT) / (1.0 - IN_PLANE_SHIFT)
    return centre + 2e-6 * (size - 46000.0)


def _synthetic_family() -> list[FamilyMember]:
    """构造频率与尺寸线性相关的合成族表，面内共振解析落在 46,000 km。"""

    def member(size: float) -> FamilyMember:
        omega_d = 3.0
        nu_p = _raw_in_plane(size)
        nu_v = 0.8 + 1e-6 * (size - 40000.0)
        return FamilyMember(
            radius=size / 384747.981,
            mean_radius_lu=size / 384747.981,
            mean_km=size,
            action=1.0,
            period=2.0 * np.pi / omega_d,
            omega_d=omega_d,
            vy=-0.45,
            half_period=np.pi / omega_d,
            closure=0.0,
            symplectic_defect=0.0,
            nu_p=nu_p,
            nu_v=nu_v,
            type_p="elliptic",
            type_v="elliptic",
            growth_p=0.0,
            growth_v=0.0,
        )

    sizes = np.linspace(20000.0, 120000.0, 41)
    return [member(float(size)) for size in sizes]


def test_family_map_locates_known_resonance() -> None:
    """合成族表上把面内共振定位到解析解附近。"""
    members = _synthetic_family()
    result = family_map(members, grid_points=6000, size_range_km=(20000.0, 120000.0))
    assert result.crossings
    assert all(np.isfinite(entry.size_km) for entry in result.crossings)
    assert all(entry.half_width_km >= 0.0 for entry in result.crossings)
    matching = [
        entry
        for entry in result.crossings
        if entry.kind == "P" and entry.vector == "[1, -1, 0, 0, 0]"
    ]
    assert matching
    nearest = min(matching, key=lambda entry: abs(entry.size_km - 46000.0))
    step = result.sizes_km[1] - result.sizes_km[0]
    assert abs(nearest.size_km - 46000.0) <= 2.0 * step


def test_products_round_trip_and_checksums(tmp_path: Path) -> None:
    """族表与交点表按 manifest 读回，篡改结果文件时拒绝。"""
    members, failed = family_crtbp(np.array(_RADII), samples=129)
    result = family_map(members, grid_points=800, size_range_km=(39000.0, 49000.0), max_order=6)
    manifest = write_products(tmp_path, members, failed, result, max_order=6, command=["test"])
    loaded_members, loaded_map = load_products(manifest)
    assert len(loaded_members) == len(members)
    assert np.allclose(
        [member.mean_km for member in loaded_members],
        [member.mean_km for member in members],
    )
    assert len(loaded_map.crossings) == len(result.crossings)
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    assert payload["family"]["member_count"] == len(members)
    assert payload["family_map"]["max_order"] == 6
    product = tmp_path / "family_crtbp.npz"
    product.write_bytes(product.read_bytes() + b"x")
    with pytest.raises(ValueError):
        load_products(manifest)


def test_products_rewrite_is_self_consistent(tmp_path: Path) -> None:
    """同一目录重写结果文件时 manifest 不把自身列入校验和。"""
    members, failed = family_crtbp(np.array(_RADII), samples=129)
    result = family_map(members, grid_points=400, size_range_km=(39000.0, 49000.0))
    write_products(tmp_path, members, failed, result, command=["first"])
    manifest = write_products(tmp_path, members, failed, result, command=["second"])
    names = [entry["name"] for entry in json.loads(manifest.read_text(encoding="utf-8"))["files"]]
    assert "manifest.json" not in names
    loaded_members, _loaded_map = load_products(manifest)
    assert len(loaded_members) == len(members)
