"""星历种子与局部筛选的核对（#1002）。

映射、探测与筛选的长窗口重计算在默认 pytest 之外。这里用几条半径的族表核对映射历元
的地月距、给定目标的写法、共振距离与结果文件读写，需要 DE430 内核的用例按内核是否存在
跳过。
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

from kernel_helpers import requires_de430  # noqa: E402

from scripts.research.crtbp_family import family_crtbp  # noqa: E402
from scripts.research.ephem_dro_kernel import LU  # noqa: E402
from scripts.research.seed_pipeline import (  # noqa: E402
    DEFAULT_EPOCH_DAYS,
    _pick_line,
    _resonance_divisors,
    _scan_metrics,
    load_seed,
    seed_map,
    seed_prepare,
    write_scan_products,
    write_seed_products,
)

pytestmark = pytest.mark.orchestration

_RADII = (0.09, 0.10, 0.11, 0.12)


@pytest.fixture(scope="module")
def family():
    """四条半径的族表，供映射与目标检查共用。"""
    members, failed = family_crtbp(np.array(_RADII), samples=129)
    assert failed == []
    return members


@requires_de430
def test_seed_map_places_at_length_unit(family) -> None:
    """映射历元的地月距接近长度单位，种子落在参考轨道量级。"""
    seed = seed_map(0.11, family)
    assert abs(seed.moon_distance - 1.0) < 1e-3
    assert seed.epoch_days == DEFAULT_EPOCH_DAYS
    assert np.all(np.isfinite(seed.x0))
    assert np.linalg.norm(seed.x0[:3]) > 0.5
    assert 0.9 < seed.angular_rate < 1.1
    assert abs(seed.mean_km_crtbp - 44100.0) < 1500.0


@requires_de430
def test_seed_prepare_keeps_given_targets(family) -> None:
    """给出目标时直接沿用，不再探测。"""
    seed = seed_prepare(
        "S46test",
        family,
        section_radius=0.11,
        targets=(-0.95, 2.85),
        target_omega_d=3.6,
        slopes=(0.05, 0.09),
    )
    assert seed.targets == (-0.95, 2.85)
    assert seed.target_omega_d == 3.6
    assert seed.slopes == (0.05, 0.09)
    assert seed.probe is None


def test_seed_prepare_requires_input() -> None:
    """既没有初值也没有截面半径时报错。"""
    with pytest.raises(ValueError):
        seed_prepare("bad", [], targets=(0.0, 0.0), target_omega_d=1.0)


def test_scan_metrics_on_orthogonal_constant_basis() -> None:
    """正交常基上作用量起伏为零，法向残差等于尺寸列模长。"""
    from types import SimpleNamespace

    size = 128
    window = SimpleNamespace(
        phi_rot=np.broadcast_to(np.eye(6), (size, 6, 6)).copy(),
        t=np.linspace(-500.0, 500.0, size),
        half_years=6.0,
    )
    start = SimpleNamespace(b0=np.eye(6), d=np.zeros((6, 6)))
    with np.errstate(invalid="ignore", divide="ignore"):
        beta_rms, beta_max, action_rms, perp_rms, growth_p, growth_v = _scan_metrics(window, start)
    assert beta_rms == 0.0
    assert beta_max == 0.0
    assert action_rms == 0.0
    assert perp_rms == pytest.approx(1.0)


def test_pick_line_returns_nan_when_missing() -> None:
    """目标频率附近没有自由谱线时返回 NaN，供种子判定报错。"""
    from types import SimpleNamespace

    line = SimpleNamespace(omega=np.array([0.5, 1.0]), amplitude=np.array([1.0, 0.5]))
    classification = SimpleNamespace(is_lattice=np.array([True, True]))
    frequency, amplitude = _pick_line(line, classification, 0.5, 0.1)
    assert np.isnan(frequency)
    assert amplitude == 0.0
    classification = SimpleNamespace(is_lattice=np.array([False, True]))
    frequency, amplitude = _pick_line(line, classification, 0.5, 0.1)
    assert frequency == 0.5
    assert amplitude == pytest.approx(LU)


def test_resonance_divisors_are_sorted() -> None:
    """各类共振距离非负且按大小排序。"""
    divisors = _resonance_divisors(3.5, 0.94, 0.72)
    for name in ("twist1", "twist2", "in_plane", "vertical", "parametric"):
        rows = divisors[name]
        assert rows
        values = [row[0] for row in rows]
        assert all(value >= 0.0 for value in values)
        assert values == sorted(values)


@requires_de430
def test_seed_products_round_trip(tmp_path: Path, family) -> None:
    """种子结果文件按 manifest 读回，篡改时拒绝。"""
    seed = seed_prepare(
        "S46test",
        family,
        section_radius=0.11,
        targets=(-0.95, 2.85),
        target_omega_d=3.6,
    )
    manifest = write_seed_products(tmp_path, seed, command=["test"])
    loaded = load_seed(manifest)
    assert np.allclose(loaded.x0, seed.x0)
    assert loaded.targets == seed.targets
    assert loaded.target_omega_d == seed.target_omega_d
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    assert payload["seed"]["mode"] == "pulsating"
    product = tmp_path / "seedmap.npz"
    product.write_bytes(product.read_bytes() + b"x")
    with pytest.raises(ValueError):
        load_seed(manifest)


def test_scan_products_are_written(tmp_path: Path) -> None:
    """筛选结果为空的目录也能写出 CSV、JSON 与校验和。"""
    from scripts.research.seed_pipeline import ScanRow

    rows = [
        ScanRow(eps=0.0, ok=True, mean_km=46000.0, omega_d=3.5, action_rms=1.0, seconds=1.0),
        ScanRow(eps=1e-4, error="窗口内逃逸", seconds=2.0),
    ]
    manifest = write_scan_products(tmp_path, rows, seed_tag="S46", half_years=20.0)
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    assert payload["rows"][0]["ok"] is True
    assert payload["rows"][1]["error"] == "窗口内逃逸"
    assert (tmp_path / "screen.csv").is_file()
    assert payload["files"]
