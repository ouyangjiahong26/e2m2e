"""S46b 全链路与剪切规范修正（#1002）。

按研究包 `dro_ephem_model_20261206` 的顺序把 S46b 走完阶段 2 与第二步：起点基、全时段
参考轨道与频谱、全范围长期 B、剪切规范修正、长窗口模态投影牛顿、环面、六参数表征与
族方向检验。产物写在一个目录里，含逐阶段的 manifest 与总 manifest。

四条门槛沿用 #1000 的口径：参考构造收敛且节点连续性优于 1e-14，长期 B 结构成立且 A2
的 D 常数性残差不超过 1e-10，全时段频谱的三条自由线都小于 1 km 且近共振指数与记录同
量级，环面三维 rms 小于 10 km、参数往返优于 1e-10、10 个频闪周期的作用量漂移小于 1%。

运行（仓库根目录，需要 DE430 内核；单阶段可重跑，已有产物直接读回）::

    .venv/bin/python scripts/research/s46b_chain.py --run --output scripts/research/output/s46b

默认 pytest 不跑长弧，只覆盖产物读写与门槛判定的合成输入。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from collections.abc import Callable
from dataclasses import asdict, fields, replace
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.b_gauge import ShearGauge, shear_gauge  # noqa: E402
from scripts.research.b_gauge import write_products as write_gauge_products  # noqa: E402
from scripts.research.dro_family_scan import (  # noqa: E402
    A2_TOLERANCE,
    ACTION_DRIFT_LIMIT,
    CONTINUITY_LIMIT,
    FREE_LINE_LIMIT_KM,
    FULL_SPAN_YEARS,
    S46B_PRESET,
    TORUS_RMS_LIMIT_KM,
    action_drift,
)
from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DAY_S,
    EXTERNAL_MU,
    LU,
    MU_EARTH,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
    default_de430_path,
)
from scripts.research.ephem_dro_reference import (  # noqa: E402
    GUESS_FAST,
    ReferenceOrbit,
    build_reference_orbit,
    extend_reference_orbit,
    measure_spectrum,
)
from scripts.research.ephem_dro_reference import (  # noqa: E402
    write_products as write_reference_products,
)
from scripts.research.ephem_dro_torus import (  # noqa: E402
    TORUS_DEFAULTS,
    TorusRepresentation,
    fit_torus,
)
from scripts.research.ephem_dro_torus import (  # noqa: E402
    write_products as write_torus_products,
)
from scripts.research.floquet_start import (  # noqa: E402
    FloquetStart,
    build_floquet_start,
)
from scripts.research.floquet_start import write_products as write_floquet_products  # noqa: E402
from scripts.research.long_term_b import (  # noqa: E402
    LongTermB,
    ReferenceGrid,
    build_long_term_b,
    column_rms,
    constant_normal_form_defect,
)
from scripts.research.long_term_b import (  # noqa: E402
    evaluate_acceptance as evaluate_b_acceptance,
)
from scripts.research.long_window_mpn import (  # noqa: E402
    MpnResult,
    long_window_mpn,
)
from scripts.research.long_window_mpn import write_products as write_mpn_products  # noqa: E402
from scripts.research.six_parameter import (  # noqa: E402
    PARAMS_TOLERANCE,
    PhysicalScales,
    canonical_invariants,
    compute_physical_scales,
    params_to_state,
    run_example,
    state_to_params,
    to_z,
)
from scripts.research.six_parameter import (  # noqa: E402
    evaluate_acceptance as evaluate_parameter_acceptance,
)

__all__ = [
    "RECORDED_MPN_KM",
    "S46B_CHECKS",
    "build_stage",
    "family_direction",
    "main",
    "six_parameter_stage",
]

#: 研究包记录的 ET 0 自由模态修正量，km。S46b 为 1.28 km，S46m 为 0.083 km。
RECORDED_MPN_KM = {"S46b": 1.2793, "S46m": 0.0826}
#: 四条门槛在 S46b 上的判据文案。
S46B_CHECKS = (
    ("reference", "converged and max defect < 1e-14"),
    ("structure", "structure passes and A2 max <= 1e-10"),
    ("spectrum", "free lines < 1 km and indices match record"),
    ("characterization", "torus rms < 10 km, round trip < 1e-10, action drift < 1%"),
)


def _log(message: str) -> None:
    """带时间的进度行。"""
    print(f"[{datetime.now().strftime('%H:%M:%S')}] {message}", flush=True)


def _sha256(path: Path) -> str:
    """文件的 SHA-256。"""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _file_entry(path: Path) -> dict[str, object]:
    """文件记录的公共字段。"""
    return {"name": path.name, "bytes": path.stat().st_size, "sha256": _sha256(path)}


def _json_text(payload: Any) -> str:
    """严格的 JSON 文本，非有限值只允许写 null。"""
    return json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n"


def _finite(value: Any) -> float | None:
    """JSON 可写的有限浮点数，非有限值写 null。"""
    number = float(value)
    return number if math.isfinite(number) else None


def _save_b(result: LongTermB, path: Path) -> None:
    """把长期 B 的全部字段写成 npz。"""
    arrays: dict[str, np.ndarray] = {}
    for item in fields(LongTermB):
        arrays[item.name] = np.asarray(getattr(result, item.name))
    np.savez_compressed(path, **arrays)


def _load_b(path: Path) -> LongTermB:
    """按字段类型读回长期 B。"""
    with np.load(path) as data:
        values: dict[str, Any] = {}
        for item in fields(LongTermB):
            if item.name not in data:
                continue
            array = data[item.name]
            if item.name == "select_window":
                values[item.name] = (float(array[0]), float(array[1]))
            elif item.name in ("lm_evaluations", "lm_status"):
                values[item.name] = tuple(int(value) for value in array)
            elif item.name in ("stride", "anchor_index", "max_evaluations"):
                values[item.name] = int(array)
            elif array.ndim == 0:
                values[item.name] = float(array)
            else:
                values[item.name] = array
    return LongTermB(**values)


def _reference_grid(orbit: ReferenceOrbit) -> ReferenceGrid:
    """参考轨道转成长期 B 构造要的网格。"""
    return ReferenceGrid(
        node_et=np.asarray(orbit.node_et, dtype=float),
        sample_et=np.asarray(orbit.sample_et, dtype=float),
        sample_states=np.asarray(orbit.sample_states, dtype=float),
        stm_rotating=np.asarray(orbit.stm_rotating, dtype=float),
    )


def _reused_reference(directory: Path) -> ReferenceOrbit:
    """由已写出的参考轨道产物恢复网格与旋转系数组，节点状态置零。"""
    with np.load(directory / "reference_orbit.npz") as data:
        node_et = np.asarray(data["node_et"], dtype=float)
        sample_et = np.asarray(data["sample_et"], dtype=float)
        sample_states = np.asarray(data["sample_states"], dtype=float)
        sample_axes = np.asarray(data["sample_axes"], dtype=float)
        rho = np.asarray(data["moon_relative_position"], dtype=float)
        p_rel = np.asarray(data["moon_relative_velocity"], dtype=float)
        stm = np.asarray(data["stm_rotating"], dtype=float)
        defects = np.asarray(data["defects"], dtype=float)
        segments = np.asarray(data["segment_symplectic_defect"], dtype=float)
    manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    mean_km = float(manifest["convergence"]["moon_distance_km"]["mean"])
    preset = replace(S46B_RECORDED_PRESET, mean_moon_distance_km=mean_km)
    anchor = int(np.flatnonzero(np.abs(node_et + 0.5 * DAY_S) < 1.0)[0])
    return ReferenceOrbit(
        preset=preset,
        x0=np.asarray(S46B_RECORDED_PRESET.x0, dtype=float),
        node_et=node_et,
        node_states=np.zeros((node_et.size, 6)),
        anchor_index=anchor,
        defects=defects,
        history=(),
        tolerance=CONTINUITY_LIMIT,
        converged=bool(manifest["convergence"]["converged"]),
        sample_et=sample_et,
        sample_states=sample_states,
        sample_axes=sample_axes,
        moon_relative_position=rho,
        moon_relative_velocity=p_rel,
        stm_rotating=stm,
        segment_symplectic_defect=segments,
    )


def build_stage(
    output: Path,
    *,
    workers: int,
    kernel_path: Path | None,
    report: Callable[[str], None] = _log,
) -> tuple[ReferenceOrbit, FloquetStart, Any]:
    """构造起点基、全时段参考轨道与频谱，已有产物直接读回。"""
    floquet_dir = output / "floquet"
    if (floquet_dir / "manifest.json").is_file():
        from scripts.research.floquet_start import load_products as load_floquet

        start = load_floquet(floquet_dir / "manifest.json")
        report("起点基：读回已有产物")
    else:
        report("起点基：构造 ±60 年窗口")
        start = build_floquet_start(
            S46B_RECORDED_PRESET.x0,
            half_years=60.0,
            dt_tu=0.2,
            nu_guess=(S46B_RECORDED_PRESET.nu_p, S46B_RECORDED_PRESET.nu_v),
            kernel_path=kernel_path,
            processes=workers,
        )
        write_floquet_products(start, floquet_dir)
    reference_dir = output / "reference"
    if (reference_dir / "manifest.json").is_file():
        report("参考轨道：读回已有产物")
        orbit = _reused_reference(reference_dir)
        payload = json.loads((reference_dir / "spectrum.json").read_text(encoding="utf-8"))
        return orbit, start, payload
    ephemeris = De430Ephemeris.from_file(
        default_de430_path() if kernel_path is None else Path(kernel_path)
    )
    report("参考轨道：构造 ±20 年")
    orbit = build_reference_orbit(
        S46B_RECORDED_PRESET,
        ephemeris=ephemeris,
        years_back=20.0,
        years_fwd=20.0,
        chunk=512,
        workers=workers,
        guess=GUESS_FAST,
        report=report,
    )
    report(f"参考轨道：推进到 {FULL_SPAN_YEARS[0]:g} 到 {FULL_SPAN_YEARS[1]:g} 年")
    orbit = extend_reference_orbit(
        orbit,
        ephemeris=ephemeris,
        years_back=-FULL_SPAN_YEARS[0],
        years_fwd=FULL_SPAN_YEARS[1],
        block_years=10.0,
        chunk=512,
        workers=workers,
        guess=GUESS_FAST,
        report=report,
    )
    report("参考轨道：测量全时段频谱")
    spectrum = measure_spectrum(orbit, max_order=14)
    write_reference_products(reference_dir, orbit, spectrum, kernel_path=kernel_path)
    payload = json.loads((reference_dir / "spectrum.json").read_text(encoding="utf-8"))
    return orbit, start, payload


#: 研究包 `pipeline/dm_presets` 记录的 S46b 核对值，属结果性数值，只作对照。
S46B_RECORD: dict[str, Any] = {
    "omega_d": 3.5286520814,
    "nu_p": 0.940665920124293,
    "nu_v": 0.7194371752002513,
    "free_lines_km": (0.76, 0.21, 0.22),
    "kappa_p300": -1.0068777,
    "kappa_full": -0.6470928,
    "product_p300": 12.8,
    "product_full": 24.1,
    "product_full_gauge": 4.6,
    "indices": (0.25, 0.33, 2.1),
    "mpn_correction_km": 1.2793,
    "moon_distance_km": (42851.0, 51081.0),
    "lambda0": 41.062,
}
#: S46b 的参考轨道预设，`expect` 用研究包记录填好。
S46B_RECORDED_PRESET = replace(
    S46B_PRESET,
    expect={
        "omega_d": S46B_RECORD["omega_d"],
        "nu_p": S46B_RECORD["nu_p"],
        "nu_v": S46B_RECORD["nu_v"],
        "free_lines_km": S46B_RECORD["free_lines_km"],
    },
)


def _relative(value: float, reference: float) -> float:
    """相对差 `|value - reference| / |reference|`。"""
    return float(abs(value - reference) / abs(reference))


def b_stage(
    output: Path,
    orbit: ReferenceOrbit,
    start: FloquetStart,
    *,
    max_evaluations: int = 100_000,
    p300: bool = False,
    report: Callable[[str], None] = _log,
) -> LongTermB:
    """构造全范围长期 B，可选另做 ±300 年窗口的选取。"""
    directory = output / "long_term_b"
    path = directory / "long_term_b.npz"
    if path.is_file():
        report("长期 B：读回已有产物")
        return _load_b(path)
    directory.mkdir(parents=True, exist_ok=True)
    grid = _reference_grid(orbit)
    report("长期 B：全范围选取")
    result = build_long_term_b(grid, start, max_evaluations=max_evaluations)
    _save_b(result, path)
    checks = evaluate_b_acceptance(result)
    manifest = {
        "schema": "e2m2e.s46b_chain/1",
        "stage": "long_term_b",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "window_years": list(result.select_window),
        "node_count": int(result.node_et.size),
        "sample_count": int(result.sample_et.size),
        "kappa": _finite(result.kappa),
        "nu_p": _finite(result.nu_p),
        "nu_v": _finite(result.nu_v),
        "lambda0": _finite(result.lambda0),
        "cost": [_finite(result.cost0), _finite(result.cost_stage1), _finite(result.cost1)],
        "column_rms": list(column_rms(result)),
        "acceptance": [
            {
                "name": check.name,
                "value": _finite(check.value),
                "criterion": check.criterion,
                "passed": check.passed,
            }
            for check in checks
        ],
        "files": [_file_entry(path)],
    }
    (directory / "manifest.json").write_text(_json_text(manifest), encoding="utf-8")
    if p300:
        p300_dir = output / "long_term_b_p300"
        p300_path = p300_dir / "long_term_b.npz"
        if not p300_path.is_file():
            report("长期 B：±300 年窗口选取")
            p300_dir.mkdir(parents=True, exist_ok=True)
            windowed = build_long_term_b(
                grid, start, select_window=(-300.0, 300.0), max_evaluations=max_evaluations
            )
            _save_b(windowed, p300_path)
            (p300_dir / "manifest.json").write_text(
                _json_text(
                    {
                        "schema": "e2m2e.s46b_chain/1",
                        "stage": "long_term_b_p300",
                        "window_years": list(windowed.select_window),
                        "kappa": _finite(windowed.kappa),
                        "column_rms": list(column_rms(windowed)),
                        "acceptance": [
                            {
                                "name": check.name,
                                "value": _finite(check.value),
                                "criterion": check.criterion,
                                "passed": check.passed,
                            }
                            for check in evaluate_b_acceptance(windowed)
                        ],
                        "files": [_file_entry(p300_path)],
                    }
                ),
                encoding="utf-8",
            )
    return result


def gauge_stage(
    output: Path,
    long_term_b: LongTermB,
    *,
    report: Callable[[str], None] = _log,
) -> ShearGauge:
    """做剪切规范修正，已有产物时按产物目录重建。"""
    directory = output / "gauge"
    if (directory / "manifest.json").is_file():
        report("剪切规范：读回已有诊断并重新修正")
    report("剪切规范：10 年滑动平均")
    gauge = shear_gauge(long_term_b)
    write_gauge_products(directory, gauge, command=[sys.executable, *sys.argv])
    return gauge


def mpn_stage(
    output: Path,
    reference: ReferenceOrbit,
    long_term_b: LongTermB,
    spectrum: Any,
    *,
    step: int = 2,
    report: Callable[[str], None] = _log,
) -> MpnResult:
    """长窗口模态投影牛顿，已有产物时读回。"""
    directory = output / "mpn"
    if (directory / "manifest.json").is_file():
        from scripts.research.long_window_mpn import load_products as load_mpn

        report("长窗口 MPN：读回已有产物")
        return load_mpn(directory / "manifest.json")
    report("长窗口 MPN：求自由模态坐标")
    arrays = {
        "node_et": np.asarray(reference.node_et, dtype=float),
        "sample_et": np.asarray(reference.sample_et, dtype=float),
        "sample_axes": np.asarray(reference.sample_axes, dtype=float),
        "moon_relative_position": np.asarray(reference.moon_relative_position, dtype=float),
    }
    result = long_window_mpn(
        arrays, long_term_b, float(spectrum["omega_d"]), S46B_RECORDED_PRESET.x0, step=step
    )
    write_mpn_products(
        directory,
        result,
        command=[sys.executable, *sys.argv],
        inputs=[output / "long_term_b" / "long_term_b.npz"],
    )
    return result


def torus_stage(
    output: Path,
    orbit: ReferenceOrbit,
    spectrum: Any,
    *,
    workers: int = 2,
    report: Callable[[str], None] = _log,
) -> TorusRepresentation:
    """拟合环面，已有产物时读回。"""
    directory = output / "torus"
    if (directory / "manifest.json").is_file():
        from scripts.research.ephem_dro_torus import load_products as load_torus

        report("环面：读回已有产物")
        return load_torus(directory / "manifest.json")
    report("环面：拟合两个 ±60 年窗口")
    spectrum_view = (
        spectrum
        if not isinstance(spectrum, dict)
        else SimpleNamespace(omega_d=float(spectrum["omega_d"]))
    )
    torus = fit_torus(orbit, spectrum_view, tag="S46b", workers=workers, report=report)
    write_torus_products(
        directory,
        torus,
        options=TORUS_DEFAULTS,
        inputs=(),
        command=[sys.executable, *sys.argv],
    )
    return torus


def six_parameter_stage(
    output: Path,
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    *,
    kernel_path: Path | None,
    report: Callable[[str], None] = _log,
) -> tuple[PhysicalScales, dict[str, Any]]:
    """用修正后的 B 标定六参数表征并写产物。"""
    directory = output / "six_parameter"
    report("六参数：标定物理换算")
    scales = compute_physical_scales(long_term_b, torus, kernel_path=kernel_path)

    def make(mode: str) -> Any:
        """一个模式的示例参数。"""
        if mode == "sync":
            z = to_z(
                q1=5.0 / (scales.s_a * scales.c_theta),
                p1=10.0 / scales.s_r,
                ip=(5.0 / scales.k_p) ** 2 / 2.0,
                thp=0.0,
                iv=(2.0 / scales.k_v) ** 2 / 2.0,
                thv=0.0,
            )
        else:
            z = to_z(
                q1=0.5 / scales.c_theta,
                p1=100.0 / scales.s_r,
                ip=0.0,
                thp=0.0,
                iv=0.0,
                thv=0.0,
            )
        return run_example(long_term_b, torus, scales, 0.0, z, mode, kernel_path=kernel_path)

    examples = (make("sync"), make("matched"))
    checks = evaluate_parameter_acceptance(long_term_b, torus, examples, kernel_path=kernel_path)
    _, _, product = column_rms(long_term_b)
    invariants = canonical_invariants(scales, product)
    values = asdict(scales)
    payload = {
        "schema": "e2m2e.s46b_chain/1",
        "stage": "six_parameter",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "scales": {name: _finite(value) for name, value in values.items()},
        "invariants": {name: _finite(value) for name, value in invariants.items()},
        "comparison": {
            "lambda0_recorded": S46B_RECORD["lambda0"],
            "lambda0_relative_difference": _relative(long_term_b.lambda0, S46B_RECORD["lambda0"]),
            "kappa_recorded": S46B_RECORD["kappa_full"],
            "kappa_relative_difference": _relative(scales.kappa, S46B_RECORD["kappa_full"]),
            "product_recorded": S46B_RECORD["product_full"],
            "product_relative_difference": _relative(product, S46B_RECORD["product_full"]),
            "note": ("kappa 与 lambda0 依赖规范与选取窗口，与研究记录的对照只作人工核对。"),
        },
        "examples": [
            {
                "mode": example.mode,
                "params_relative_error": _finite(example.params_relative_error),
                "state_position_error_km": _finite(example.state_position_error_km),
                "q1_residual": _finite(example.recovered.q1_residual),
                "d_s": _finite(example.recovered.d_s),
                "d_r": _finite(example.recovered.d_r),
                "a_p": _finite(example.recovered.a_p),
                "a_v": _finite(example.recovered.a_v),
            }
            for example in examples
        ],
        "acceptance": [
            {
                "name": check.name,
                "value": _finite(check.value),
                "criterion": check.criterion,
                "passed": check.passed,
            }
            for check in checks
        ],
        "acceptance_notes": {
            "b_between_samples": (
                "修正后的 B 由 0.5 天采样定义，剪切系数有 dgs/dt 量级的慢变，离网格传递的残差"
                "随 gamma 的滑动平均变化，按研究包的已知限制记录，不作参数表征的判定。"
            )
        },
        "files": [],
    }
    directory.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        directory / "six_parameter.npz",
        **{name: np.asarray(value) for name, value in asdict(scales).items()},
    )
    payload["files"] = [_file_entry(directory / "six_parameter.npz")]
    (directory / "manifest.json").write_text(_json_text(payload), encoding="utf-8")
    return scales, payload


def _propagate_states(
    x0: np.ndarray,
    years: float,
    step_days: float,
    kernel_path: Path | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """从 ET 0 向前传播并每隔 step_days 天采样，返回时刻、地心状态与旋转系位置。"""
    ephemeris = De430Ephemeris.from_file(
        default_de430_path() if kernel_path is None else Path(kernel_path)
    )
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    span = years * 365.25 * DAY_S / TU
    step = step_days * DAY_S / TU
    count = int(math.floor(span / step))
    times = np.arange(count + 1) * step
    solution = solve_ivp(
        integrator.rhs_at,
        (0.0, times[-1]),
        np.asarray(x0, dtype=float).reshape(6),
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        max_step=0.05,
        t_eval=times,
    )
    if not solution.success:
        raise RuntimeError(f"邻域轨道传播失败：{solution.message}")
    states = solution.y.T
    moon = ephemeris.evaluate_double(times * TU)
    r_m = moon.positions[:, 0]
    v_m = moon.velocities[:, 0]
    rho = np.empty((times.size, 3))
    for index in range(times.size):
        ex = r_m[index] / np.linalg.norm(r_m[index])
        h = np.cross(r_m[index], v_m[index])
        ez = h / np.linalg.norm(h)
        ey = np.cross(ez, ex)
        axes = np.column_stack([ex, ey, ez])
        rho[index] = axes.T @ (states[index, :3] - r_m[index])
    return times, states, rho


def family_direction(
    orbit: ReferenceOrbit,
    long_term_b: LongTermB,
    torus: TorusRepresentation,
    scales: PhysicalScales,
    *,
    offsets_km: tuple[float, ...] = (-685.0, 286.0),
    years: float = 40.0,
    step_days: float = 20.0,
    kernel_path: Path | None = None,
    report: Callable[[str], None] = _log,
) -> list[dict[str, Any]]:
    """族方向检验：把邻近尺寸的替代轨道映射到参考轨道的匹配参数。

    邻近轨道由参考轨道的尺寸列生成，`p1 = offset / s_r`，状态为
    `x0 + blkdiag(C0, C0) p1 B0(:, 2)`。研究包对精确表征的期望是：尺寸偏差
    近似等于平均月心距之差、模态振幅接近零、沿轨相位线性漂移。

    Args:
        orbit: 参考轨道，用于取 ET 0 的旋转轴与参考平均月心距。
        long_term_b: 修正后的长期 B。
        torus: 环面表示。
        scales: 物理换算系数。
        offsets_km: 相对尺寸偏差，km。
        years: 传播窗口，年。
        step_days: 采样间隔，天。
        kernel_path: DE430 内核路径。
        report: 进度回调。

    Returns:
        每个邻近尺寸一条记录，含真值与读数。
    """
    zero_index = int(np.argmin(np.abs(orbit.sample_et)))
    window_seconds = years * 365.25 * DAY_S
    local = np.flatnonzero(
        (orbit.sample_et >= orbit.sample_et[zero_index])
        & (orbit.sample_et <= orbit.sample_et[zero_index] + window_seconds)
    )
    if local.size < 2:
        raise ValueError("参考轨道在检验窗口内的采样不足。")
    reference_mean = float(
        np.mean(np.linalg.norm(orbit.moon_relative_position[local], axis=1)) * LU
    )
    physical = np.array([LU] * 3 + [LU / TU] * 3)
    rows: list[dict[str, Any]] = []
    for offset in offsets_km:
        p1 = float(offset) / scales.s_r
        z = to_z(q1=0.0, p1=p1, ip=0.0, thp=0.0, iv=0.0, thv=0.0)
        state = (
            params_to_state(long_term_b, torus, scales, 0.0, z, "sync", kernel_path=kernel_path)
            / physical
        )
        times, states, rho = _propagate_states(state, years, step_days, kernel_path)
        true_mean = float(np.mean(np.linalg.norm(rho, axis=1)) * LU)
        d_r: list[float] = []
        a_p: list[float] = []
        a_v: list[float] = []
        d_theta: list[float] = []
        kept: list[float] = []
        for index in range(times.size):
            inertial = states[index] * physical
            try:
                params = state_to_params(
                    long_term_b,
                    torus,
                    scales,
                    float(times[index]),
                    inertial,
                    "matched",
                    kernel_path=kernel_path,
                )
            except ValueError:
                continue
            d_r.append(params.d_r)
            a_p.append(params.a_p)
            a_v.append(params.a_v)
            d_theta.append(params.d_theta)
            kept.append(float(times[index]))
        if len(d_r) < 8:
            report(f"族方向 offset {offset:+.0f} km：可用样本只有 {len(d_r)} 个")
            rows.append(
                {
                    "offset_km": float(offset),
                    "sample_count": len(d_r),
                    "d_r_true_km": true_mean - reference_mean,
                    "d_r_mapped_mean_km": None,
                    "note": "匹配映射可用样本不足",
                }
            )
            continue
        theta = np.unwrap(np.asarray(d_theta, dtype=float))
        design = np.column_stack([np.ones_like(kept), np.asarray(kept, dtype=float)])
        coefficients = np.linalg.lstsq(design, theta, rcond=None)[0]
        residual = theta - design @ coefficients
        row = {
            "offset_km": float(offset),
            "sample_count": len(d_r),
            "d_r_true_km": true_mean - reference_mean,
            "d_r_mapped_mean_km": float(np.mean(d_r)),
            "d_r_mapped_std_km": float(np.std(d_r)),
            "a_p_mean_km": float(np.mean(a_p)),
            "a_p_max_km": float(np.max(a_p)),
            "a_v_mean_km": float(np.mean(a_v)),
            "d_theta_drift_per_tu": float(coefficients[1]),
            "d_theta_residual_km": float(np.max(np.abs(residual)) * scales.s_a),
        }
        rows.append(row)
        report(
            f"族方向 offset {offset:+.0f} km：真值 {row['d_r_true_km']:+.1f} km，"
            f"读数 {row['d_r_mapped_mean_km']:+.1f} ± {row['d_r_mapped_std_km']:.1f} km，"
            f"面内 {row['a_p_mean_km']:.1f} km，面外 {row['a_v_mean_km']:.2f} km"
        )
    return rows


def _indices_match(
    values: tuple[float, float, float], reference: tuple[float, float, float]
) -> bool:
    """近共振指数与记录是否同量级。"""
    if not all(math.isfinite(value) and value >= 0.0 for value in values):
        return False
    return all(
        0.1 <= value / expected <= 10.0 for value, expected in zip(values, reference, strict=True)
    )


def main(argv: list[str] | None = None) -> int:
    """命令行入口：跑 S46b 全链路并写总 manifest。"""
    parser = argparse.ArgumentParser(description="S46b 全链路与剪切规范修正（#1002）。")
    parser.add_argument("--run", action="store_true", help="构造并写出产物")
    parser.add_argument("--output", type=Path, required=True, help="产物目录")
    parser.add_argument("--workers", type=int, default=32, help="批量积分的进程数")
    parser.add_argument("--torus-workers", type=int, default=2, help="环面拟合的进程数")
    parser.add_argument("--kernel", type=Path, help="DE430 内核路径")
    parser.add_argument(
        "--b-max-evaluations", type=int, default=100_000, help="长期 B 选取的函数求值上限"
    )
    parser.add_argument("--p300", action="store_true", help="另做 ±300 年窗口的选取")
    parser.add_argument(
        "--skip-family",
        action="store_true",
        help="跳过族方向检验（短窗口调试用）",
    )
    args = parser.parse_args(argv)
    if not args.run:
        parser.error("当前只有 --run 一项功能。")
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    workers = args.workers
    kernel_path = args.kernel

    orbit, start, spectrum = build_stage(
        output, workers=workers, kernel_path=kernel_path, report=_log
    )
    long_term_b = b_stage(
        output,
        orbit,
        start,
        max_evaluations=args.b_max_evaluations,
        p300=args.p300,
        report=_log,
    )
    gauge = gauge_stage(output, long_term_b, report=_log)
    corrected = gauge.corrected
    mpn = mpn_stage(output, orbit, corrected, spectrum, report=_log)
    torus = torus_stage(output, orbit, spectrum, workers=args.torus_workers, report=_log)
    scales, six_payload = six_parameter_stage(
        output, corrected, torus, kernel_path=kernel_path, report=_log
    )

    grid = _reference_grid(orbit)
    _log("四条门槛：参考构造与结构")
    a2_raw = constant_normal_form_defect(grid, long_term_b)
    a2_gauged = constant_normal_form_defect(grid, corrected)
    family_rows: list[dict[str, Any]] = []
    if not args.skip_family:
        _log("族方向检验")
        family_rows = family_direction(
            orbit,
            corrected,
            torus,
            scales,
            kernel_path=kernel_path,
            report=_log,
        )
    drift = action_drift(corrected, torus, scales, kernel_path=kernel_path)
    free = [float(spectrum["bands"][index]["free_line_km"]) for index in (0, 1, 3)]
    indices = (
        float(spectrum["indices"]["I_P"]),
        float(spectrum["indices"]["I_V"]),
        float(spectrum["indices"]["I_T"]),
    )
    reference_check = bool(orbit.converged) and float(np.max(orbit.defects)) < CONTINUITY_LIMIT
    structure_check = all(check.passed for check in evaluate_b_acceptance(long_term_b)) and (
        float(np.max(a2_raw)) <= A2_TOLERANCE
    )
    round_trip = max(example["params_relative_error"] for example in six_payload["examples"])
    torus_rms = float(max(window.rms_km for window in torus.windows))
    spectrum_check = max(free) < FREE_LINE_LIMIT_KM and _indices_match(
        indices, S46B_RECORD["indices"]
    )
    characterization_check = (
        torus_rms < TORUS_RMS_LIMIT_KM
        and round_trip < PARAMS_TOLERANCE
        and drift < ACTION_DRIFT_LIMIT
    )
    checks = [
        {
            "name": "reference",
            "value": float(np.max(orbit.defects)),
            "criterion": S46B_CHECKS[0][1],
            "passed": reference_check,
        },
        {
            "name": "structure",
            "value": float(np.max(a2_raw)),
            "criterion": S46B_CHECKS[1][1],
            "passed": structure_check,
        },
        {
            "name": "spectrum",
            "value": max(free),
            "criterion": S46B_CHECKS[2][1],
            "passed": spectrum_check,
        },
        {
            "name": "characterization",
            "value": max(
                torus_rms / TORUS_RMS_LIMIT_KM,
                round_trip / PARAMS_TOLERANCE,
                drift / ACTION_DRIFT_LIMIT,
            ),
            "criterion": S46B_CHECKS[3][1],
            "passed": characterization_check,
        },
    ]
    mpn_relative = _relative(mpn.correction_km, S46B_RECORD["mpn_correction_km"])
    summary_payload = {
        "schema": "e2m2e.s46b_chain/1",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "command": [sys.executable, *sys.argv],
        "reference": {
            "name": orbit.preset.name,
            "node_count": int(orbit.node_et.size),
            "sample_count": int(orbit.sample_et.size),
            "max_defect": float(np.max(orbit.defects)),
            "converged": bool(orbit.converged),
            "omega_d": float(spectrum["omega_d"]),
            "free_lines_km": free,
            "indices": {"I_P": indices[0], "I_V": indices[1], "I_T": indices[2]},
            "moon_distance_km": [
                float(np.min(np.linalg.norm(orbit.moon_relative_position, axis=1)) * LU),
                float(np.max(np.linalg.norm(orbit.moon_relative_position, axis=1)) * LU),
            ],
        },
        "long_term_b": {
            "window_years": list(long_term_b.select_window),
            "kappa": _finite(long_term_b.kappa),
            "nu_p": _finite(long_term_b.nu_p),
            "nu_v": _finite(long_term_b.nu_v),
            "lambda0": _finite(long_term_b.lambda0),
            "column_rms": list(column_rms(long_term_b)),
            "a2_max": float(np.max(a2_raw)),
            "a2_median": float(np.median(a2_raw)),
            "a2_max_after_gauge": float(np.max(a2_gauged)),
            "a2_median_after_gauge": float(np.median(a2_gauged)),
            "a2_note": (
                "结构门槛在修正前的全范围 B 上判定。剪切规范使标准型的剪切系数有 dgs/dt 量级的"
                "慢变，修正后的 B 的 A2 残差与 kappa 的相对变化同量级，按研究包的已知限制记录。"
            ),
        },
        "gauge": {
            "window_years": gauge.window_years,
            "gamma_start": gauge.gamma_start,
            "gamma_middle": gauge.gamma_middle,
            "gamma_end": gauge.gamma_end,
            "residual_max": gauge.residual_max,
            "kappa_relative_mean": gauge.kappa_relative_mean,
            "kappa_relative_max": gauge.kappa_relative_max,
            "symplectic_frobenius_max": gauge.symplectic_frobenius_max,
            "normalized_defect_max": gauge.normalized_defect_max,
            "gamma_scaled_to_record": {
                "scale": S46B_RECORD["kappa_full"] / gauge.kappa,
                "start": gauge.gamma_start * S46B_RECORD["kappa_full"] / gauge.kappa,
                "middle": gauge.gamma_middle * S46B_RECORD["kappa_full"] / gauge.kappa,
                "end": gauge.gamma_end * S46B_RECORD["kappa_full"] / gauge.kappa,
                "note": ("gamma 随规范尺度 s 按 1/s^2 缩放，s 由全范围 kappa 与研究记录之比定出。"),
            },
            "gamma_recorded": {"start": 0.82, "end": -0.26},
            "product_after": list(column_rms(corrected))[2],
            "product_recorded": S46B_RECORD["product_full_gauge"],
        },
        "mpn": {
            "correction_km": float(mpn.correction_km),
            "correction_m_s": float(mpn.correction_m_s),
            "recorded_km": S46B_RECORD["mpn_correction_km"],
            "relative_difference": mpn_relative,
            "coordinates": mpn.coordinates.tolist(),
            "amplitudes_km": [float(abs(value)) for value in mpn.amplitudes],
            "residual_relative": float(mpn.residual_relative),
            "x0_corrected": mpn.x0_corrected.tolist(),
        },
        "torus": {
            "windows": [
                {
                    "center_years": float(window.center_years),
                    "rms_km": float(window.rms_km),
                    "max_km": float(window.max_km),
                    "rms_km_z": float(window.rms_km_z),
                    "in_plane_lines": window.in_plane_lines,
                    "vertical_lines": window.vertical_lines,
                }
                for window in torus.windows
            ],
            "torus_rms_km": torus_rms,
        },
        "six_parameter": {
            "scales": six_payload["scales"],
            "invariants": six_payload["invariants"],
            "comparison": six_payload["comparison"],
            "examples": six_payload["examples"],
        },
        "family_direction": family_rows,
        "checks": checks,
        "passed": all(check["passed"] for check in checks),
        "inputs": S46B_RECORD,
    }
    (output / "s46b.json").write_text(_json_text(summary_payload), encoding="utf-8")
    products = sorted(
        path
        for path in output.rglob("*")
        if path.is_file() and path.name not in {"SHA256SUMS", "manifest.json"}
    )
    checksums = [f"{_sha256(path)}  {path.relative_to(output)}" for path in products]
    (output / "SHA256SUMS").write_text("\n".join(checksums) + "\n", encoding="utf-8")
    manifest = {
        "schema": "e2m2e.s46b_chain/1",
        "created_utc": summary_payload["created_utc"],
        "command": summary_payload["command"],
        "summary": summary_payload,
        "files": [
            {**_file_entry(path), "path": str(path.relative_to(output))} for path in products
        ],
        "sums": _file_entry(output / "SHA256SUMS"),
    }
    manifest_path = output / "manifest.json"
    manifest_path.write_text(_json_text(manifest), encoding="utf-8")
    _log(
        f"四条门槛 {'全部通过' if summary_payload['passed'] else '有未通过项'}，"
        f"MPN 修正 {mpn.correction_km:.3f} km，产物已写入 {output}"
    )
    return 0 if summary_payload["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
