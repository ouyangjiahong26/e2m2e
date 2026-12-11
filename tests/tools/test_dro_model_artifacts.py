"""共享模型包读写真实结果文件的回归（#1003）。

夹具是真实研究结果文件的小子集，来源与截取方式见 ``fixtures/dro_model/README.md``。
``floquet_start`` 与 ``six_parameter`` 保留旧 schema 的 manifest，核对共享包读取 #1003
之前的结果文件。``reference_orbit`` 与 ``long_term_b`` 的数组取自真实结果文件、manifest 用统一
schema 重写，核对读写、校验和与变换。
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.dro_model.errors import (  # noqa: E402
    ChecksumMismatchError,
    SchemaVersionError,
)
from scripts.research.dro_model.manifest import (  # noqa: E402
    SCHEMA,
    read_manifest,
    write_manifest,
)
from scripts.research.dro_model.products import (  # noqa: E402
    LONG_TERM_B_PRODUCT,
    REFERENCE_ORBIT_PRODUCT,
    LongTermB,
    ReferenceOrbit,
    ReferenceOrbitPreset,
)
from scripts.research.ephem_dro_reference import SYMPLECTIC_J  # noqa: E402
from scripts.research.floquet_start import J_S  # noqa: E402
from scripts.research.floquet_start import load_products as load_floquet  # noqa: E402
from scripts.research.six_parameter import from_z  # noqa: E402
from scripts.research.six_parameter import load_products as load_six  # noqa: E402

_FIXTURES = Path(__file__).parent / "fixtures" / "dro_model"


def _preset(manifest: dict) -> ReferenceOrbitPreset:
    """由参考轨道 manifest 的输入节构造预设。"""
    values = manifest["input"]
    return ReferenceOrbitPreset(
        name=manifest["reference_orbit"],
        x0=np.asarray(values["x0"], dtype=float),
        nu_p=float(values["nu_p"]),
        nu_v=float(values["nu_v"]),
        mean_moon_distance_km=float(values["mean_moon_distance_km"]),
        expect={},
    )


@pytest.mark.aux
def test_reads_a_legacy_floquet_start_product() -> None:
    """旧的 e2m2e.floquet_start/3 manifest 仍可读，数值与 npz 一致。"""
    manifest_path = _FIXTURES / "floquet_start" / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["schema"] == "e2m2e.floquet_start/3"

    start = load_floquet(manifest_path)
    with np.load(_FIXTURES / "floquet_start" / "floquet_start.npz") as data:
        assert np.array_equal(start.b0, data["b0"])
        assert start.kappa == pytest.approx(float(data["kappa"]), rel=1e-15)
        assert start.nu_p == pytest.approx(float(data["nu_p"]), rel=1e-15)
        assert np.array_equal(start.propagation.x0, data["x0"])
        assert start.propagation.half_years == pytest.approx(float(data["half_years"]))


@pytest.mark.aux
def test_reads_a_legacy_six_parameter_product_and_inverts_z() -> None:
    """旧的 e2m2e.six_parameter/1 manifest 可读，真实换算系数下 z 反变换复现参数。"""
    manifest_path = _FIXTURES / "six_parameter" / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["schema"] == "e2m2e.six_parameter/1"

    scales, examples = load_six(manifest_path)
    with np.load(_FIXTURES / "six_parameter" / "six_parameter.npz") as data:
        assert scales.c_theta == pytest.approx(float(data["c_theta"]), rel=1e-15)
        assert scales.s_r == pytest.approx(float(data["s_r"]), rel=1e-15)
        assert len(examples) == 2

    target = examples[0].target
    recovered = from_z(target.z, scales)
    assert recovered.d_s == pytest.approx(target.d_s, rel=1e-9, abs=1e-9)
    assert recovered.d_r == pytest.approx(target.d_r, rel=1e-9, abs=1e-9)
    assert recovered.a_p == pytest.approx(target.a_p, rel=1e-9, abs=1e-9)
    assert recovered.a_v == pytest.approx(target.a_v, rel=1e-9, abs=1e-9)
    assert recovered.q1 == pytest.approx(target.q1, rel=1e-12)
    assert recovered.mode == target.mode


@pytest.mark.aux
def test_reads_a_real_reference_orbit_subset() -> None:
    """真实参考轨道子集按新 schema 读回，网格、锚定节点与标量一致。"""
    directory = _FIXTURES / "reference_orbit"
    manifest = read_manifest(directory / "manifest.json", tool="ephem_dro_reference")
    assert manifest["schema"] == SCHEMA
    assert manifest["tool"] == "ephem_dro_reference"

    with np.load(directory / REFERENCE_ORBIT_PRODUCT) as data:
        orbit = ReferenceOrbit.from_arrays(data, preset=_preset(manifest))
    assert orbit.anchor_index == 20
    assert orbit.node_count == 41
    assert orbit.sample_et.size == 161
    assert np.array_equal(orbit.sample_et[::4], orbit.node_et)
    assert orbit.converged
    assert np.all(np.diff(orbit.node_et) > 0.0)


@pytest.mark.aux
def test_reference_orbit_round_trip_through_the_shared_writer(
    tmp_path: Path,
) -> None:
    """参考轨道子集写回新结果文件目录后逐数组相同，manifest 校验和可用。"""
    directory = _FIXTURES / "reference_orbit"
    manifest = read_manifest(directory / "manifest.json", tool="ephem_dro_reference")
    with np.load(directory / REFERENCE_ORBIT_PRODUCT) as data:
        orbit = ReferenceOrbit.from_arrays(data, preset=_preset(manifest))

    product = tmp_path / REFERENCE_ORBIT_PRODUCT
    np.savez_compressed(product, **orbit.arrays())
    write_manifest(
        tmp_path / "manifest.json",
        tool="ephem_dro_reference",
        sections={"reference_orbit": orbit.preset.name},
        files=[product],
    )

    read_manifest(tmp_path / "manifest.json", tool="ephem_dro_reference")
    with np.load(product) as data:
        loaded = ReferenceOrbit.from_arrays(data, preset=orbit.preset)
    for name in ("node_et", "node_states", "sample_states", "stm_rotating", "defects"):
        assert np.array_equal(getattr(loaded, name), getattr(orbit, name)), name
    assert loaded.anchor_index == orbit.anchor_index
    assert loaded.converged is True


@pytest.mark.aux
def test_reads_a_real_long_term_b_subset_and_keeps_the_symplectic_form() -> None:
    """真实的长期准 Floquet 变换 B(t) 子集按新 schema 读回，节点与采样上的 B^T J B 仍是 J_s。"""
    directory = _FIXTURES / "long_term_b"
    manifest = read_manifest(directory / "manifest.json", tool="long_term_b")
    with np.load(directory / LONG_TERM_B_PRODUCT) as data:
        result = LongTermB.from_arrays(data)
    assert result.node_et.size == 10
    assert result.sample_et.size == 37
    assert result.select_window == (
        float(manifest["window"]["start_years"]),
        float(manifest["window"]["end_years"]),
    )

    for matrix in (result.node_b, result.sample_b):
        defect = matrix.transpose(0, 2, 1) @ SYMPLECTIC_J @ matrix - J_S
        assert float(np.max(np.abs(defect))) < 1e-9
    assert result.kappa < 0.0


@pytest.mark.aux
def test_a_modified_product_is_rejected(tmp_path: Path) -> None:
    """结果文件被改动后校验和不符，读取时报错。"""
    directory = tmp_path / "floquet_start"
    shutil.copytree(_FIXTURES / "floquet_start", directory)
    product = directory / "floquet_start.npz"
    product.write_bytes(product.read_bytes() + b"\x00")

    with pytest.raises(ChecksumMismatchError, match="校验和"):
        load_floquet(directory / "manifest.json")


@pytest.mark.aux
def test_an_unknown_schema_is_rejected(tmp_path: Path) -> None:
    """schema 不在登记表里时给出明确版本错误。"""
    directory = tmp_path / "reference_orbit"
    shutil.copytree(_FIXTURES / "reference_orbit", directory)
    manifest_path = directory / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["schema"] = "e2m2e.dro_model/99"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(SchemaVersionError, match="dro_model/99"):
        read_manifest(manifest_path, tool="ephem_dro_reference")


@pytest.mark.aux
def test_a_manifest_read_by_the_wrong_tool_is_rejected() -> None:
    """统一 schema 的 manifest 记了生成它的工具，按别的工具读取时报错。"""
    manifest_path = _FIXTURES / "reference_orbit" / "manifest.json"
    with pytest.raises(SchemaVersionError, match="tool"):
        read_manifest(manifest_path, tool="long_term_b")
