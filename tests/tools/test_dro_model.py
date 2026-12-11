"""共享模型包的单元回归（#1003）。

覆盖统一 manifest 的读写与拒绝路径，以及四个数据类的 npz 映射在缺字段、旧字段与多窗口
多示例上的行为。真实结果文件的完整读取流程核对见 ``test_dro_model_artifacts.py``。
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

from scripts.research.dro_model.errors import (  # noqa: E402
    ChecksumMismatchError,
    ProductFileError,
)
from scripts.research.dro_model.manifest import (  # noqa: E402
    LEGACY_SCHEMAS,
    SCHEMA,
    file_entry,
    read_manifest,
    write_manifest,
    write_sums,
)
from scripts.research.dro_model.products import (  # noqa: E402
    CharacterizationParameters,
    ExampleResult,
    LongTermB,
    PhysicalScales,
    QpfitResult,
    ReferenceOrbit,
    ReferenceOrbitPreset,
    SixParameter,
    Torus,
    TorusWindow,
)


def _preset() -> ReferenceOrbitPreset:
    return ReferenceOrbitPreset(
        name="S46m",
        x0=np.arange(6, dtype=float),
        nu_p=0.94,
        nu_v=0.72,
        mean_moon_distance_km=46087.0,
        expect={},
    )


def _long_term_b_values(window: bool) -> dict[str, object]:
    """长期准 Floquet 变换 B(t) 的最小字段集合，窗口字段可选。"""
    values: dict[str, object] = {
        "b0": np.eye(6),
        "d": np.zeros((6, 6)),
        "kappa": -0.7,
        "nu_p": 0.94,
        "nu_v": 0.72,
        "theta": np.zeros(24),
        "ratio": 1.2,
        "lambda0": 1.1,
        "stride": 8,
        "node_et": np.array([0.0, 1.0, 2.0]),
        "sample_et": np.array([0.0, 0.25, 0.5, 0.75, 1.0]),
        "node_b": np.repeat(np.eye(6)[None], 3, axis=0),
        "sample_b": np.repeat(np.eye(6)[None], 5, axis=0),
        "sample_states": np.zeros((5, 6)),
        "anchor_index": 1,
        "continuity": np.array([1e-15, 1e-15]),
        "symplectic": np.zeros(5),
        "normalized_defect": np.zeros(5),
        "node_defect": 1e-15,
        "sample_defect": 1e-15,
        "cost0": 3.0,
        "cost_stage1": 2.0,
        "cost1": 1.0,
        "lm_evaluations": np.array([4, 4, 4, 4]),
        "lm_status": np.array([0, 0, 0, 0]),
        "stm_defect_before": 1e-14,
        "stm_defect_after": 1e-15,
    }
    if window:
        values["select_window"] = np.array([-1.0, 1.0])
    return values


def _fit() -> QpfitResult:
    return QpfitResult(
        m=np.array([1, 2]),
        k=np.zeros((2, 4), dtype=int),
        omega=np.array([3.5, 7.0]),
        order=np.array([1.0, 2.0]),
        w_d=3.5,
        a_phase=np.array([0.1]),
        tm=10.0,
        pois_deg=1,
        we=np.zeros(4),
        beta_e=np.zeros(4),
        tc=0.0,
        c0=np.array([1.0]),
        cos_coef=np.array([[0.2], [0.1]]),
        sin_coef=np.array([[0.3], [0.4]]),
        poisson=np.zeros((2, 1)),
        history=np.zeros((1, 3)),
        rms=np.array([0.01]),
        sig=np.array([0.02]),
        ray=1e-3,
        n_skip=0,
    )


def _parameters(mode: str = "sync") -> CharacterizationParameters:
    return CharacterizationParameters(
        z=np.arange(6, dtype=float),
        x=np.arange(6, dtype=float),
        q1=0.1,
        p1=0.2,
        ip=0.3,
        thp=0.4,
        iv=0.5,
        thv=0.6,
        d_theta=0.7,
        d_s=1.0,
        d_r=2.0,
        a_p=3.0,
        a_v=4.0,
        mode=mode,
    )


@pytest.mark.aux
def test_manifest_round_trip(tmp_path: Path) -> None:
    """统一 manifest 写出外壳字段与文件校验和，读回一致。"""
    product = tmp_path / "data.npz"
    product.write_bytes(b"payload")
    path = write_manifest(
        tmp_path / "manifest.json",
        tool="long_term_b",
        sections={"window": {"node_count": 3}},
        files=[product],
    )

    manifest = read_manifest(path, tool="long_term_b")
    assert manifest["schema"] == SCHEMA
    assert manifest["tool"] == "long_term_b"
    assert manifest["window"] == {"node_count": 3}
    assert manifest["files"] == [file_entry(product)]
    assert manifest["created_utc"].endswith("Z")


@pytest.mark.aux
@pytest.mark.parametrize(
    ("tool", "legacy_schema"),
    [
        ("modal_projection_newton", "e2m2e.long_window_mpn/1"),
        ("s46b_pipeline", "e2m2e.s46b_chain/1"),
    ],
)
def test_renamed_tool_reads_manifest_written_before_rename(
    tmp_path: Path, tool: str, legacy_schema: str
) -> None:
    """脚本改名前写出的旧编号结果文件仍按新工具名读回（#1006）。

    旧编号按工具名查表，改名后表中若只剩新编号，既有结果文件会报 schema 不被接受，
    按 schema 反查工具名的读取路径同样失效。
    """
    product = tmp_path / "data.npz"
    product.write_bytes(b"payload")
    path = write_manifest(tmp_path / "manifest.json", tool=tool, sections={}, files=[product])
    payload = json.loads(path.read_text(encoding="utf-8"))
    payload.pop("tool")
    payload["schema"] = legacy_schema
    path.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")

    assert legacy_schema in LEGACY_SCHEMAS[tool]
    assert read_manifest(path, tool=tool)["schema"] == legacy_schema


@pytest.mark.aux
def test_write_manifest_rejects_shell_fields(tmp_path: Path) -> None:
    """工具节不能覆盖 schema、tool、created_utc 与 files。"""
    with pytest.raises(ValueError, match="外壳字段"):
        write_manifest(
            tmp_path / "manifest.json",
            tool="long_term_b",
            sections={"schema": "e2m2e.other/1"},
            files=[],
        )


@pytest.mark.aux
def test_sums_file_lists_relative_names(tmp_path: Path) -> None:
    """SHA256SUMS 每行是校验和加相对路径。"""
    nested = tmp_path / "sub"
    nested.mkdir()
    nested_file = nested / "part.npz"
    nested_file.write_bytes(b"x")
    root_file = tmp_path / "root.npz"
    root_file.write_bytes(b"y")

    sums = write_sums(tmp_path / "SHA256SUMS", [root_file, nested_file], root=tmp_path)
    lines = sums.read_text(encoding="utf-8").splitlines()
    assert [line.split("  ")[1] for line in lines] == ["root.npz", "sub/part.npz"]


@pytest.mark.aux
def test_manifest_records_nested_products_relative_to_the_root(tmp_path: Path) -> None:
    """子目录里的多份结果文件按相对根目录的路径记录，同名文件不冲突。"""
    for name in ("floquet", "long_term_b", "long_term_b_p300"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "long_term_b.npz").write_bytes(name.encode())
    files = sorted(tmp_path.rglob("*.npz"))
    path = write_manifest(
        tmp_path / "manifest.json",
        tool="s46b_pipeline",
        sections={"stage": "chain"},
        files=files,
        root=tmp_path,
    )

    manifest = read_manifest(path, tool="s46b_pipeline", verify=False)
    assert [entry["name"] for entry in manifest["files"]] == [
        "floquet/long_term_b.npz",
        "long_term_b/long_term_b.npz",
        "long_term_b_p300/long_term_b.npz",
    ]
    read_manifest(path, tool="s46b_pipeline")


@pytest.mark.aux
def test_a_missing_product_file_is_rejected(tmp_path: Path) -> None:
    """manifest 记了结果文件而文件不在时明确报错。"""
    product = tmp_path / "gone.npz"
    product.write_bytes(b"x")
    path = write_manifest(
        tmp_path / "manifest.json", tool="long_term_b", sections={}, files=[product]
    )
    product.unlink()

    with pytest.raises(ChecksumMismatchError, match="gone.npz"):
        read_manifest(path, tool="long_term_b")


@pytest.mark.aux
def test_long_term_b_reads_without_select_window() -> None:
    """第一版结果文件没有 select_window，调用方按节点跨度补齐。"""
    result = LongTermB.from_arrays(_long_term_b_values(window=False), select_window=(-1.0, 1.0))
    assert result.select_window == (-1.0, 1.0)
    assert result.max_evaluations == 100_000

    with pytest.raises(ProductFileError, match="select_window"):
        LongTermB.from_arrays(_long_term_b_values(window=False))


@pytest.mark.aux
def test_long_term_b_reports_missing_fields() -> None:
    """缺必需字段时报出字段名。"""
    values = _long_term_b_values(window=True)
    del values["node_b"]
    with pytest.raises(ProductFileError, match="node_b"):
        LongTermB.from_arrays(values)


@pytest.mark.aux
def test_long_term_b_arrays_round_trip(tmp_path: Path) -> None:
    """长期准 Floquet 变换 B(t) 写出 npz 后逐字段读回。"""
    result = LongTermB.from_arrays(_long_term_b_values(window=True))
    product = tmp_path / "long_term_b.npz"
    np.savez_compressed(product, **result.arrays())

    with np.load(product) as data:
        loaded = LongTermB.from_arrays(data)
    assert loaded.select_window == result.select_window
    assert loaded.lm_evaluations == result.lm_evaluations
    assert np.array_equal(loaded.sample_b, result.sample_b)


@pytest.mark.aux
def test_torus_arrays_round_trip() -> None:
    """环面按窗口数推断读回，多窗口的字段前缀对应各自的窗口。"""
    torus = Torus(
        tag="S46m",
        we=np.arange(4, dtype=float),
        lu=384747.981,
        tu=375699.843898365,
        half_years=60.0,
        omega_d=3.5,
        windows=(
            TorusWindow(
                tc=0.0,
                center_years=0.0,
                in_plane=_fit(),
                vertical=_fit(),
                sample_count=10,
                year_start=-60.0,
                year_end=60.0,
                rms_km=3.0,
                max_km=8.0,
                max_km_inner=7.0,
                rms_km_z=2.0,
            ),
            TorusWindow(
                tc=1.0,
                center_years=80.0,
                in_plane=_fit(),
                vertical=_fit(),
                sample_count=10,
                year_start=20.0,
                year_end=140.0,
                rms_km=4.0,
                max_km=9.0,
                max_km_inner=8.0,
                rms_km_z=2.5,
            ),
        ),
    )
    loaded = Torus.from_arrays(torus.arrays())
    assert loaded.centers == (0.0, 80.0)
    assert loaded.windows[1].year_end == 140.0
    assert np.array_equal(loaded.windows[0].in_plane.cos_coef, torus.windows[0].in_plane.cos_coef)
    assert loaded.windows[1].in_plane.resid is None


@pytest.mark.aux
def test_six_parameter_arrays_round_trip() -> None:
    """六参数按示例数推断读回。"""
    scales = PhysicalScales(
        c_theta=8.0,
        c_theta_rel_resid_median=1e-4,
        c_theta_rel_resid_max=2e-4,
        s_a=46122.0,
        s_r=326768.0,
        tangent_mean_radial=-0.1,
        k_p=495893.0,
        k_v=164430.0,
        kappa=-3.46,
        omega_d=3.588,
    )
    example = ExampleResult(
        mode="sync",
        t=0.37,
        target=_parameters(),
        state=np.arange(6, dtype=float),
        recovered=_parameters(),
        params_relative_error=1e-10,
        state_position_error_km=1e-6,
    )
    product = SixParameter(scales=scales, examples=(example,))
    loaded = SixParameter.from_arrays(product.arrays())
    assert loaded.scales == scales
    assert len(loaded.examples) == 1
    assert loaded.examples[0].mode == "sync"
    assert loaded.examples[0].recovered.q1_residual == 0.0


@pytest.mark.aux
def test_reference_orbit_legacy_scalars_are_derived() -> None:
    """旧结果文件缺 x0 与 anchor_index 时，取预设初值并按节点网格推导锚定节点。"""
    node_et = np.array([-2.5, -0.5, 1.5, 3.5])
    data = {
        "node_et": node_et,
        "node_states": np.zeros((4, 6)),
        "defects": np.zeros((3, 6)),
        "sample_et": np.arange(13, dtype=float),
        "sample_states": np.zeros((13, 6)),
        "sample_axes": np.repeat(np.eye(3)[None], 13, axis=0),
        "moon_relative_position": np.zeros((13, 3)),
        "moon_relative_velocity": np.zeros((13, 3)),
        "stm_rotating": np.repeat(np.eye(6)[None, None], 3, axis=0),
        "segment_symplectic_defect": np.zeros(3),
    }
    orbit = ReferenceOrbit.from_arrays(data, preset=_preset(), tolerance=1e-14, converged=False)
    assert np.array_equal(orbit.x0, _preset().x0)
    assert orbit.anchor_index == 1
    assert orbit.converged is False
    assert orbit.tolerance == 1e-14

    with pytest.raises(ProductFileError, match="convergence"):
        ReferenceOrbit.from_arrays(data, preset=_preset())
