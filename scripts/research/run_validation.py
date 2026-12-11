"""研究包三组验证的复现入口（#1004）。

按研究包 ``validation/dm_val_*`` 的定义运行 A1、A3、B2、B3、B4 与 C0a，写出 npz 结果文件、
各阶段的 JSON 摘要与带校验和的 manifest，并可由摘要生成复现报告。

S46m 与 S46b 的结果文件来源不同：S46m 的采样状态取自长期准 Floquet 变换 B(t) 的结果
文件，S46b 另有参考轨道结果文件。
两条参考轨道都要显式给出长期准 Floquet 变换 B(t)、环面与六参数表征的 manifest 路径。

运行（仓库根目录，100 年长弧，重计算）::

    .venv/bin/python scripts/research/run_validation.py \
        --reference S46m \
        --long-term-b /path/to/long_term_b/manifest.json \
        --torus /path/to/torus/manifest.json \
        --six-parameter /path/to/six_parameter/manifest.json \
        --stages a1,a3,b2,b3,c0a --years 100 --workers 22 \
        --output scripts/research/output/validation_s46m

族方向检验需要邻近参考轨道的结果文件::

    .venv/bin/python scripts/research/run_validation.py \
        --reference S46m ... --stages b4 \
        --neighbor-name S46b --neighbor-orbit /path/to/reference/manifest.json \
        --output scripts/research/output/validation_s46m

生成报告::

    .venv/bin/python scripts/research/run_validation.py --report \
        --report-from scripts/research/output/validation_s46m \
                      scripts/research/output/validation_s46b \
        --output docs/plans/dro-model-validation.md

默认 pytest 不执行这些长弧，只覆盖合成数据与短弧。
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.dro_model.manifest import (  # noqa: E402
    read_manifest,
    write_manifest,
    write_sums,
)
from scripts.research.validation import (  # noqa: E402
    A1_RECORD,
    A3_RECORD,
    B2_RECORD,
    B3_RECORD,
    B3_SHIFTS,
    B4_RECORD,
    C0A_RECORD,
    ActionDrift,
    NonlinearValidation,
    action_drift,
    build_context,
    family_direction,
    fourier_validation,
    load_reference_arrays,
    nonlinear_validation,
    phase_shift_validation,
    target_comparison,
)

__all__ = ["build_report", "main"]


def _jsonable(value: Any) -> Any:
    """递归把 NaN 与非有限值换成 None，便于写 JSON。"""
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, (np.ndarray,)):
        return [_jsonable(item) for item in value.tolist()]
    if isinstance(value, (np.floating, float)):
        number = float(value)
        return number if math.isfinite(number) else None
    if isinstance(value, (np.integer, int)) and not isinstance(value, bool):
        return int(value)
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    return value


def _write_json(path: Path, payload: Any) -> None:
    """写 JSON，非有限值写 null。"""
    path.write_text(
        json.dumps(_jsonable(payload), ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def _log(message: str) -> None:
    """一行进度。"""
    print(message, flush=True)


def _sections(out: Path) -> dict[str, Any]:
    """读回已有 manifest 的自定义节，没有时返回空字典。"""
    path = out / "manifest.json"
    if not path.is_file():
        return {}
    payload = read_manifest(path, tool="validation")
    return {
        key: value
        for key, value in payload.items()
        if key not in ("schema", "tool", "created_utc", "files")
    }


def _write_manifest(out: Path, sections: dict[str, Any], command: list[str]) -> Path:
    """写 manifest 与校验和清单，结果文件为目录下的全部 npz、json 与 md。

    ``c0a_states.npz`` 是可重建的中间缓存，内容会随缓存逻辑覆盖，不登记。
    """
    out.mkdir(parents=True, exist_ok=True)
    files = sorted(
        path
        for path in out.iterdir()
        if path.is_file() and path.name not in ("manifest.json", "SHA256SUMS", "c0a_states.npz")
    )
    payload = _jsonable(
        {
            "command": command,
            **{key: value for key, value in sections.items() if key != "command"},
        }
    )
    path = write_manifest(
        out / "manifest.json", tool="validation", sections=payload, files=files, root=out
    )
    write_sums(out / "SHA256SUMS", files, root=out)
    return path


def _summary_a1(result: Any) -> dict[str, Any]:
    """A1 的 JSON 摘要。"""
    in_plane = result.column_residual[:4]
    vertical = result.column_residual[4:]
    return {
        "tag": result.tag,
        "half_years": result.half_years,
        "n_lines": result.n_lines,
        "omega_d": result.omega_d,
        "lattice_fraction": result.lattice_fraction,
        "first_line_fraction": result.first_line_fraction,
        "lattice_lines": result.lattice_line_count,
        "total_lines": result.total_line_count,
        "residual": result.residual,
        "column_residual": result.column_residual,
        "in_plane_residual_min": float(np.min(in_plane)),
        "in_plane_residual_max": float(np.max(in_plane)),
        "vertical_residual_max": float(np.max(vertical)),
        "record": A1_RECORD,
    }


def _summary_a3(result: NonlinearValidation) -> dict[str, Any]:
    """A3 的 JSON 摘要。"""
    relative = result.relative_errors(0, 1.0)
    table = []
    for column in range(result.meta.shape[0]):
        index = int(np.argmin(np.abs(result.yr - 1.0)))
        norm = result.predicted_norm[index, column]
        table.append(
            {
                "direction": result.direction_names[int(result.meta[column, 0])],
                "amplitude_km": float(result.meta[column, 1]),
                "relative_error_1y": float(
                    result.err_nl[index, column] / max(norm, np.finfo(float).eps)
                ),
                "linear_relative_error_1y": float(
                    result.err_lin[index, column] / max(norm, np.finfo(float).eps)
                ),
            }
        )
    return {
        "tag": result.tag,
        "years": result.years,
        "direction_names": list(result.direction_names),
        "relative_error_in_plane_1km": relative,
        "table": table,
        "record": A3_RECORD,
    }


def _summary_b2(result: ActionDrift) -> dict[str, Any]:
    """B2 的 JSON 摘要。"""
    return {
        "tag": result.btag,
        "kappa": result.kappa,
        "coef_by_direction": {str(key): value for key, value in result.coef_by_direction.items()},
        "coef_spread": {str(key): value for key, value in result.coef_spread.items()},
        "joint_fit": result.joint_fit,
        "joint_relative_residual": float(
            np.linalg.norm(result.joint_residual)
            / max(
                np.linalg.norm(result.joint_rows @ result.joint_fit + result.joint_residual),
                np.finfo(float).eps,
            )
        )
        if result.joint_rows.size
        else None,
        "drift_km_per_year_1km": result.drift_km_per_year_1km,
        "conservation_median": {
            "a_p": float(
                np.nanmedian(
                    result.conservation[(result.meta[:, 0] == 0) | (result.meta[:, 0] == 3)][
                        :, 0, :
                    ]
                )
            ),
            "a_v": float(
                np.nanmedian(
                    result.conservation[(result.meta[:, 0] == 1) | (result.meta[:, 0] == 3)][
                        :, 1, :
                    ]
                )
            ),
            "d_r_km": float(np.nanmedian(result.conservation[result.meta[:, 0] == 2][:, 2, :])),
        },
        "t_valid_median": float(np.nanmedian(result.t_valid)),
        "record": B2_RECORD,
    }


def _summary_b3(result: Any) -> dict[str, Any]:
    """B3 的 JSON 摘要。"""
    return {
        "tag": result.tag,
        "shifts": result.shifts,
        "defect": result.defect,
        "torus_km": result.torus_km,
        "omega_d": result.omega_d,
        "record": {"shifts": B3_SHIFTS, "defect": B3_RECORD},
    }


def _summary_b4(result: Any) -> dict[str, Any]:
    """B4 的 JSON 摘要。"""
    return {
        "reference": result.reference,
        "neighbor": result.neighbor,
        "reference_mean_km": result.reference_mean_km,
        "neighbor_mean_km": result.neighbor_mean_km,
        "d_r_true_km": result.d_r_true_km,
        "d_r_mean_km": result.d_r_mean_km,
        "d_r_std_km": result.d_r_std_km,
        "a_p_mean_km": result.a_p_mean_km,
        "a_p_max_km": result.a_p_max_km,
        "a_v_mean_km": result.a_v_mean_km,
        "d_omega_true": result.d_omega_true,
        "d_omega_measured": result.d_omega_measured,
        "theta_residual_km": result.theta_residual_km,
        "sample_count": result.sample_count,
        "relative_difference": float(result.d_r_mean_km / result.d_r_true_km - 1.0)
        if result.d_r_true_km != 0.0
        else None,
        "record": B4_RECORD,
    }


def _summary_c0a(result: Any) -> dict[str, Any]:
    """C0a 的 JSON 摘要。"""
    return {
        "reference": result.reference,
        "years": result.years,
        "labels": list(result.labels),
        "true_d_r_km": result.true_d_r_km,
        "true_a_p_km": result.true_a_p_km,
        "true_a_v_km": result.true_a_v_km,
        "true_d_s_km": result.true_d_s_km,
        "d_r_true_km": result.d_r_true_km,
        "d_r_true_10": result.d_r_true_10,
        "reference_mean_km": result.reference_mean_km,
        "floor": result.floor,
        "accuracy": result.accuracy(),
        "valid_fraction": float(np.mean(result.matched_valid)),
        "record": C0A_RECORD,
    }


def _load_a3(out: Path) -> NonlinearValidation:
    """从结果文件目录读回 A3 的结果。"""
    with np.load(out / "a3_nonlinear.npz") as data:
        values = {name: np.asarray(data[name]) for name in data.files}
    summary = json.loads((out / "a3_nonlinear.json").read_text(encoding="utf-8"))
    meta = values["meta"]
    return NonlinearValidation(
        tag=str(summary["tag"]),
        years=float(summary["years"]),
        amps_km=np.unique(meta[:, 1]),
        directions=values["directions"],
        direction_names=tuple(summary["direction_names"]),
        meta=meta,
        z0=values["z0"],
        t_tu=values["t_tu"],
        yr=values["yr"],
        err_nl=values["err_nl"],
        err_lin=values["err_lin"],
        predicted_norm=values["predicted_norm"],
        z_nl=values["z_nl"],
        d=values["d"],
        t0_tu=float(summary["t0_tu"]),
        node_count=int(summary["node_count"]),
    )


def _spectrum_omega(path: Path) -> float:
    """从参考轨道 manifest 或同目录的 spectrum.json 读 omega_D。"""
    payload = json.loads(path.read_text(encoding="utf-8"))
    spectrum = payload.get("spectrum")
    if isinstance(spectrum, dict) and "omega_d" in spectrum:
        return float(spectrum["omega_d"])
    candidate = path.parent / "spectrum.json"
    if candidate.is_file():
        return float(json.loads(candidate.read_text(encoding="utf-8"))["omega_d"])
    raise ValueError(f"{path} 没有 omega_D，需另给 --neighbor-omega-d。")


def _run_stages(args: argparse.Namespace) -> int:
    """执行请求的阶段并写结果文件。"""
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    sections = _sections(out)
    stages = {item.strip() for item in args.stages.split(",") if item.strip()}
    context = build_context(
        args.reference,
        args.long_term_b,
        args.torus,
        args.six_parameter,
        reference_path=args.orbit,
        kernel_path=args.kernel,
        corrected=args.corrected,
    )
    command = [sys.executable, *sys.argv]
    if "a1" in stages:
        _log("A1：Fourier 与格点")
        result = fourier_validation(
            context, half_years=args.half_years, n_lines=args.n_lines, report=_log
        )
        np.savez_compressed(out / "a1_fourier.npz", **result.arrays())
        summary = _summary_a1(result)
        _write_json(out / "a1_fourier.json", summary)
        sections["a1_fourier"] = summary
        _write_manifest(out, sections, command)
        _log(f"A1 完成：格点平方幅度占比 {summary['lattice_fraction']:.4f}")
    if "a3" in stages or ("b2" in stages and not (out / "a3_nonlinear.npz").is_file()):
        _log("A3：20 条扰动轨道的 100 年传播")
        result = nonlinear_validation(context, years=args.years, report=_log)
        arrays = {
            "directions": result.directions,
            "meta": result.meta,
            "z0": result.z0,
            "t_tu": result.t_tu,
            "yr": result.yr,
            "err_nl": result.err_nl,
            "err_lin": result.err_lin,
            "predicted_norm": result.predicted_norm,
            "z_nl": result.z_nl,
            "d": result.d,
        }
        np.savez_compressed(out / "a3_nonlinear.npz", **arrays)
        summary = _summary_a3(result)
        summary["t0_tu"] = result.t0_tu
        summary["node_count"] = result.node_count
        _write_json(out / "a3_nonlinear.json", summary)
        sections["a3_nonlinear"] = summary
        _write_manifest(out, sections, command)
        _log(
            "A3 完成：1 km 面内 100 年相对误差 "
            f"{summary['relative_error_in_plane_1km']['100y']:.2e}"
        )
    if "b2" in stages:
        _log("B2：作用量与二阶漂移")
        nonlinear = _load_a3(out)
        result = action_drift(nonlinear, context.scales)
        arrays = {
            "meta": result.meta,
            "yr": result.yr,
            "conservation": result.conservation,
            "t_valid": result.t_valid,
            "a0": result.a0,
            "d_s": result.d_s,
            "a_p": result.a_p,
            "a_v": result.a_v,
            "d_r": result.d_r,
            "slope": result.slope,
            "coef_direction": result.coef_direction,
            "dnu_p": result.dnu_p,
            "dnu_v": result.dnu_v,
            "joint_rows": result.joint_rows,
            "joint_fit": result.joint_fit,
            "joint_residual": result.joint_residual,
            "t_exceed": result.t_exceed,
            "pred_err_linear": result.pred_err_linear,
            "pred_err_second": result.pred_err_second,
        }
        np.savez_compressed(out / "b2_action_drift.npz", **arrays)
        summary = _summary_b2(result)
        _write_json(out / "b2_action_drift.json", summary)
        sections["b2_action_drift"] = summary
        _write_manifest(out, sections, command)
        _log(f"B2 完成：面内系数 {summary['coef_by_direction']['0']:.3f}")
    if "b3" in stages:
        _log("B3：时间平移变换的 Floquet 缺陷")
        result = phase_shift_validation(context, report=_log)
        np.savez_compressed(
            out / "b3_phase_shift.npz",
            shifts=result.shifts,
            defect=result.defect,
            torus_km=result.torus_km,
            d=result.d,
        )
        summary = _summary_b3(result)
        _write_json(out / "b3_phase_shift.json", summary)
        sections["b3_phase_shift"] = summary
        _write_manifest(out, sections, command)
        _log(f"B3 完成：最大缺陷 {float(np.max(result.defect)):.3f}")
    if "b4" in stages:
        _log("B4：族方向")
        if args.neighbor_orbit is None or args.neighbor_name is None:
            raise SystemExit("B4 需要 --neighbor-name 与 --neighbor-orbit。")
        neighbor = load_reference_arrays(args.neighbor_orbit)
        assert neighbor is not None
        omega = (
            float(args.neighbor_omega_d)
            if args.neighbor_omega_d is not None
            else _spectrum_omega(Path(args.neighbor_orbit))
        )
        result = family_direction(
            context,
            neighbor_name=args.neighbor_name,
            neighbor_sample_et=neighbor["sample_et"],
            neighbor_states=neighbor["sample_states"],
            neighbor_rho=neighbor["moon_relative_position"],
            neighbor_omega_d=omega,
            years=(args.family_start, args.family_end),
            step_days=args.family_step_days,
            report=_log,
        )
        np.savez_compressed(
            out / "b4_family.npz",
            t_tu=result.t_tu,
            yr=result.yr,
        )
        summary = _summary_b4(result)
        _write_json(out / "b4_family.json", summary)
        sections["b4_family"] = summary
        _write_manifest(out, sections, command)
        _log(f"B4 完成：参数读数 {result.d_r_mean_km:+.1f} km")
    if "c0a" in stages:
        _log("C0a：22 个检验目标")
        result = target_comparison(
            context,
            years=args.years,
            stride_days=args.stride_days,
            workers=args.workers,
            cache=out / "c0a_states.npz",
            report=_log,
        )
        arrays = {
            "times_tu": result.times_tu,
            "yr": result.yr,
            "x0": result.x0,
            "true_d_r_km": result.true_d_r_km,
            "true_a_p_km": result.true_a_p_km,
            "true_a_v_km": result.true_a_v_km,
            "true_d_s_km": result.true_d_s_km,
            "sync_d_r": result.sync_d_r,
            "sync_a_p": result.sync_a_p,
            "sync_a_v": result.sync_a_v,
            "sync_d_s": result.sync_d_s,
            "sync_d_theta": result.sync_d_theta,
            "matched_d_r": result.matched_d_r,
            "matched_a_p": result.matched_a_p,
            "matched_a_v": result.matched_a_v,
            "matched_d_s": result.matched_d_s,
            "matched_d_theta": result.matched_d_theta,
            "matched_valid": result.matched_valid,
            "d_r_true_km": result.d_r_true_km,
            "d_r_true_10": result.d_r_true_10,
        }
        np.savez_compressed(out / "c0a_targets.npz", **arrays)
        summary = _summary_c0a(result)
        _write_json(out / "c0a_targets.json", summary)
        sections["c0a_targets"] = summary
        _write_manifest(out, sections, command)
        _log(
            f"C0a 完成：下限 尺寸 {summary['floor']['size_km']:.2f} km，"
            f"面内 {summary['floor']['in_plane_km']:.2f} km"
        )
    return 0


def _fmt(value: Any, digits: int = 3) -> str:
    """表格里的数值格式。"""
    if value is None:
        return "—"
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    number = float(value)
    if not math.isfinite(number):
        return "—"
    if number != 0.0 and (abs(number) < 1e-3 or abs(number) >= 1e5):
        return f"{number:.{digits}e}"
    return f"{number:.{digits}f}"


def _relative(measured: float | None, record: float | None) -> str:
    """相对差，记录为零时给绝对差。"""
    if measured is None or record is None:
        return "—"
    if record == 0.0:
        return f"{measured - record:+.3g}"
    return f"{(measured / record - 1.0) * 100.0:+.1f}%"


def _first_line_fraction(directory: Path) -> float | None:
    """从 A1 结果文件读回各元素最强一条谱线的格点平方幅度占比。"""
    path = directory / "a1_fourier.npz"
    if not path.is_file():
        return None
    try:
        with np.load(path) as data:
            amplitude = np.asarray(data["amplitude"], dtype=float)
            is_lattice = np.asarray(data["is_lattice"], dtype=bool)
    except (OSError, ValueError, KeyError):
        return None
    total = float(np.nansum(amplitude[:, 0] ** 2))
    on_lattice = float(np.nansum(amplitude[:, 0] ** 2 * is_lattice[:, 0]))
    return on_lattice / max(total, np.finfo(float).eps)


def build_report(directories: list[Path]) -> str:
    """由各参考轨道的验证 manifest 生成复现报告。"""
    manifests = []
    for directory in directories:
        payload = read_manifest(directory / "manifest.json", tool="validation")
        section = payload.get("a1_fourier")
        if section is not None and "first_line_fraction" not in section:
            section["first_line_fraction"] = _first_line_fraction(directory)
        manifests.append(payload)
    lines: list[str] = []
    lines.append("# 星历 DRO 模型的三组验证复现（A1 到 C0a）")
    lines.append("")
    lines.append(
        "研究包 `dro_ephem_model_20261206` 的 `validation/dm_val_*` 是复现所依据的原始定义。"
    )
    lines.append("本报告由 `scripts/research/run_validation.py` 的结果文件摘要生成，")
    lines.append("表格给出实测值、研究记录与相对差。研究记录按 ADR 0055 只作人工对照，不属于断言。")
    lines.append("")
    lines.append("## 数据与定义")
    lines.append("")
    lines.append("| 参考轨道 | 结果文件目录 | 字段 |")
    lines.append("| --- | --- | --- |")
    for payload, directory in zip(manifests, directories, strict=True):
        tag = directory.name
        for section in payload.values():
            if isinstance(section, dict) and "tag" in section:
                tag = str(section["tag"])
                break
        keys = "、".join(
            sorted(
                key
                for key in payload
                if key
                not in ("schema", "tool", "created_utc", "files", "command", "reference", "inputs")
            )
        )
        lines.append(f"| {tag} | `{directory}` | {keys} |")
    lines.append("")
    lines.append("## A1：B 元素的 Fourier 与格点")
    lines.append("")
    lines.append(
        "格点比例给出两种定义：全部正频率谱线的平方幅度占比，以及各元素最强一条谱线的占比。"
        "研究记录没有写明用的是哪一种。"
    )
    lines.append("")
    lines.append(
        "| 参考轨道 | 格点平方幅度占比 | 首线占比 | 格点谱线 / 总谱线 | 面内列截断残差 | "
        "面外列截断残差 |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- |")
    for payload in manifests:
        section = payload.get("a1_fourier")
        if not section:
            continue
        in_plane = (
            f"{_fmt(section['in_plane_residual_min'])} 到 {_fmt(section['in_plane_residual_max'])}"
        )
        lines.append(
            f"| {section['tag']} | {_fmt(section['lattice_fraction'], 4)} | "
            f"{_fmt(section.get('first_line_fraction'), 4)} | "
            f"{section['lattice_lines']} / {section['total_lines']} | "
            f"{in_plane} | {_fmt(section['vertical_residual_max'])} |"
        )
    lines.append("")
    lines.append(
        f"研究记录（S46m）：平方幅度的 {A1_RECORD['lattice_fraction']:.1%} 在格点上，"
        f"面内列截断残差 {A1_RECORD['in_plane_residual_min']:.0%} 到 "
        f"{A1_RECORD['in_plane_residual_max']:.0%}。"
    )
    lines.append(
        "S46m 的长期准 Floquet 变换 B(t) 取自 #992 的 ±140 年选取，尺寸列带剪切漂移。"
        "对同一 B 做 10 年剪切规范修正后，全部谱线与首线两种定义下分别升到 0.69 与 0.91，"
        "说明余下的差异主要来自 B 的选取窗口与规范，不是格点分类的定义。"
    )
    lines.append("")
    lines.append("## A3：非线性传播")
    lines.append("")
    lines.append("1 km 面内轨迹的相对位置误差，取完整模型结果与标准形预测之差。")
    lines.append("研究记录取自 S46m，S46b 行只作量级对照。")
    lines.append(
        "S46m 离 8 阶面内共振只有约 4 km，二阶漂移系数对参考轨道与共振点的距离很敏感，"
        "两条参考轨道是各自独立构造的，残余误差的相对差不宜按逐位一致要求。"
    )
    lines.append("")
    lines.append(
        "| 参考轨道 | 10 天 | 1 年 | 100 年 | 记录（S46m）10 天 | 记录 1 年 | 记录 100 年 |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- |")
    for payload in manifests:
        section = payload.get("a3_nonlinear")
        if not section:
            continue
        relative = section["relative_error_in_plane_1km"]
        lines.append(
            f"| {section['tag']} | {_fmt(relative['10d'])} | {_fmt(relative['1y'])} | "
            f"{_fmt(relative['100y'])} | {_fmt(A3_RECORD['relative_error_10d'])} | "
            f"{_fmt(A3_RECORD['relative_error_1y'])} | {_fmt(A3_RECORD['relative_error_100y'])} |"
        )
    lines.append("")
    lines.append("各方向 1 年的相对误差：")
    lines.append("")
    lines.append("| 参考轨道 | 方向 | 振幅 km | 完整模型 | 线性模型 |")
    lines.append("| --- | --- | --- | --- | --- |")
    for payload in manifests:
        section = payload.get("a3_nonlinear")
        if not section:
            continue
        for row in section["table"]:
            lines.append(
                f"| {section['tag']} | {row['direction']} | {_fmt(row['amplitude_km'], 1)} | "
                f"{_fmt(row['relative_error_1y'])} | {_fmt(row['linear_relative_error_1y'])} |"
            )
    lines.append("")
    lines.append("## B2：作用量守恒与二阶漂移")
    lines.append("")
    lines.append("系数随 B 的规范缩放，不同窗口的 B 不能直接比较。")
    lines.append("")
    lines.append(
        "| 参考轨道 | 面内系数 | 面外系数 | 混合系数 | 记录（S46m）面内 | 记录面外 | 记录混合 |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- |")
    for payload in manifests:
        section = payload.get("b2_action_drift")
        if not section:
            continue
        coef = section["coef_by_direction"]
        lines.append(
            f"| {section.get('tag', '—')} | {_fmt(coef.get('0'))} | {_fmt(coef.get('1'))} | "
            f"{_fmt(coef.get('3'))} | {_fmt(B2_RECORD['in_plane'])} | "
            f"{_fmt(B2_RECORD['vertical'])} | {_fmt(B2_RECORD['mixed'])} |"
        )
    lines.append("")
    for payload in manifests:
        section = payload.get("b2_action_drift")
        if not section:
            continue
        conservation = section["conservation_median"]
        name = section["tag"]
        lines.append(
            f"{name}：作用量相对变化中位数 Ap {_fmt(conservation['a_p'], 4)}，"
            f"Av {_fmt(conservation['a_v'], 4)}，尺寸 {_fmt(conservation['d_r_km'], 4)} km。"
            f"1 km 振幅的沿轨漂移（面内、面外、混合）"
            f"{_fmt(section['drift_km_per_year_1km'][0], 4)}、"
            f"{_fmt(section['drift_km_per_year_1km'][1], 4)}、"
            f"{_fmt(section['drift_km_per_year_1km'][2], 4)} km/年。"
        )
        lines.append("")
    lines.append("## B3：时间平移变换的 Floquet 缺陷")
    lines.append("")
    lines.append("| 参考轨道 | " + " | ".join(f"{shift:.3g}" for shift in B3_SHIFTS) + " |")
    lines.append("| --- | " + " | ".join("---" for _ in B3_SHIFTS) + " |")
    for payload in manifests:
        section = payload.get("b3_phase_shift")
        if not section:
            continue
        lines.append(
            f"| {section['tag']} | "
            + " | ".join(_fmt(value, 4) for value in section["defect"])
            + " |"
        )
    lines.append("| 研究记录（S46m） | " + " | ".join(_fmt(value, 4) for value in B3_RECORD) + " |")
    lines.append("")
    lines.append("相位偏移依次为 0、0.01、0.1、0.3、1、pi/2、pi rad。")
    lines.append("")
    lines.append("## B4：族方向")
    lines.append("")
    lines.append(
        "| 参考轨道 | 邻近轨道 | 真值 km | 参数读数 km | 标准差 km | 面内 km | 面外 km | 相对差 |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for payload in manifests:
        section = payload.get("b4_family")
        if not section:
            continue
        lines.append(
            f"| {section['reference']} | {section['neighbor']} | "
            f"{_fmt(section['d_r_true_km'], 1)} | {_fmt(section['d_r_mean_km'], 1)} | "
            f"{_fmt(section['d_r_std_km'], 1)} | "
            f"{_fmt(section['a_p_mean_km'], 1)} | {_fmt(section['a_v_mean_km'], 2)} | "
            f"{_relative(section['d_r_mean_km'], section['d_r_true_km'])} |"
        )
    lines.append("")
    lines.append(
        f"研究记录（S46m 参考）：S46b 真值 {B4_RECORD['S46b']['true_km']:.1f} km，"
        f"读出 {B4_RECORD['S46b']['read_km']:.1f} km，偏低 0.7%。"
    )
    lines.append("")
    lines.append("## C0a：22 个检验目标")
    lines.append("")
    lines.append("参数精度下限取参考轨道自身匹配模式参数读数的均方根抖动：")
    lines.append("")
    lines.append("| 参考轨道 | 尺寸 km | 面内 km | 面外 km | 沿轨 km | 记录尺寸 km | 记录面内 km |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- |")
    for payload in manifests:
        section = payload.get("c0a_targets")
        if not section:
            continue
        floor = section["floor"]
        record = C0A_RECORD.get(section["reference"], {})
        lines.append(
            f"| {section['reference']} | {_fmt(floor['size_km'], 2)} | "
            f"{_fmt(floor['in_plane_km'], 2)} | {_fmt(floor['out_of_plane_km'], 2)} | "
            f"{_fmt(floor['along_track_km'], 2)} | "
            f"{_fmt(record.get('size_km'))} | {_fmt(record.get('in_plane_km'))} |"
        )
    lines.append("")
    lines.append("各目标匹配模式的参数读数相对真值的均方根误差：")
    lines.append("")
    lines.append("| 参考轨道 | 编号 | 说明 | 有效样本 | 尺寸 km | 面内 km | 面外 km | 沿轨 km |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- |")
    for payload in manifests:
        section = payload.get("c0a_targets")
        if not section:
            continue
        for row, label in zip(section["accuracy"], section["labels"], strict=True):
            lines.append(
                f"| {section['reference']} | {int(row['index'])} | {label} | "
                f"{_fmt(row.get('valid'), 0)} | {_fmt(row.get('d_r_rms_km'), 2)} | "
                f"{_fmt(row.get('a_p_rms_km'), 2)} | {_fmt(row.get('a_v_rms_km'), 2)} | "
                f"{_fmt(row.get('d_s_rms_km'), 2)} |"
            )
    lines.append("")
    lines.append(
        "沿轨列把匹配模式的参数读数与目标构造时的真值相减：d_theta 为 0 的目标按同步模式构造，"
        "沿轨真值为 0，参数读数取匹配模式的 d_s，均方根反映两种模式之间的差而不是参数读数误差，"
        "沿轨精度以上表的精度下限为准。d_theta 不为 0 的目标两种模式下一致。"
    )
    lines.append("")
    fence = "```"
    lines.append("## 复跑")
    lines.append("")
    lines.append(
        "各参考轨道的运行命令取自结果文件 manifest 的 command 字段，输入 manifest 在命令里。"
    )
    lines.append("")
    for payload in manifests:
        command = payload.get("command")
        if command:
            lines.append(fence + "bash")
            lines.append(" ".join(str(item) for item in command))
            lines.append(fence)
            lines.append("")
    lines.append("报告由各结果文件目录的 manifest 生成：")
    lines.append("")
    lines.append(fence + "bash")
    lines.append(
        ".venv/bin/python scripts/research/run_validation.py --report --report-from "
        + " ".join(str(directory) for directory in directories)
        + " --output docs/plans/dro-model-validation.md"
    )
    lines.append(fence)
    lines.append("")
    lines.append("## 结论与限制")
    lines.append("")
    lines.append("- 三组验证都按研究包的定义重算，结果文件带 manifest 与校验和。")
    lines.append("- 研究记录只作人工对照。逐项数值的相对差随参考轨道、窗口与规范变化，")
    lines.append("  报告给出现值，不把研究记录写成断言。")
    lines.append(
        "- 100 年长弧不在默认 pytest 内。复跑命令见 "
        "`scripts/research/run_validation.py` 的模块文档。"
    )
    lines.append("")
    return "\n".join(lines)


def _run_report(args: argparse.Namespace) -> int:
    """由各参考轨道的结果文件目录生成报告。"""
    if not args.report_from:
        raise SystemExit("--report 需要至少一个 --report-from 目录。")
    text = build_report([Path(item) for item in args.report_from])
    path = Path(args.output)
    path.write_text(text, encoding="utf-8")
    _log(f"报告写入 {path}")
    return 0


def main(argv: list[str] | None = None) -> int:
    """命令行入口。"""
    parser = argparse.ArgumentParser(description="研究包 A1 到 C0a 验证的复现（#1004）。")
    parser.add_argument("--report", action="store_true", help="只由已有结果文件生成报告")
    parser.add_argument("--report-from", nargs="+", help="各参考轨道的结果文件目录")
    parser.add_argument("--output", type=Path, required=True, help="结果文件目录或报告路径")
    parser.add_argument("--reference", default="S46m", help="参考轨道名")
    parser.add_argument("--long-term-b", type=Path, help="长期准 Floquet 变换 B(t) 的 manifest")
    parser.add_argument("--torus", type=Path, help="环面结果文件的 manifest")
    parser.add_argument("--six-parameter", type=Path, help="六参数标定结果文件的 manifest")
    parser.add_argument("--orbit", type=Path, help="参考轨道结果文件的 manifest")
    parser.add_argument("--kernel", type=Path, help="DE430 内核路径")
    parser.add_argument("--stages", default="a1,a3,b2,b3,b4,c0a", help="要运行的阶段")
    parser.add_argument("--years", type=float, default=100.0, help="传播窗口，年")
    parser.add_argument("--stride-days", type=float, default=10.0, help="C0a 读取参数的间隔，天")
    parser.add_argument("--workers", type=int, default=1, help="C0a 参数读取的进程数")
    parser.add_argument("--half-years", type=float, default=100.0, help="A1 窗口半宽，年")
    parser.add_argument("--n-lines", type=int, default=15, help="A1 每个元素的正频率谱线数")
    parser.add_argument(
        "--corrected", action="store_true", help="对长期准 Floquet 变换 B(t) 做剪切规范修正"
    )
    parser.add_argument("--neighbor-name", help="族方向的邻近轨道名")
    parser.add_argument("--neighbor-orbit", type=Path, help="邻近轨道结果文件的 manifest")
    parser.add_argument("--neighbor-omega-d", type=float, help="邻近轨道的 omega_D")
    parser.add_argument("--family-start", type=float, default=0.0, help="族方向窗口起点，年")
    parser.add_argument("--family-end", type=float, default=40.0, help="族方向窗口终点，年")
    parser.add_argument("--family-step-days", type=float, default=20.0, help="族方向采样间隔，天")
    args = parser.parse_args(argv)
    if args.report:
        return _run_report(args)
    if args.long_term_b is None or args.torus is None or args.six_parameter is None:
        parser.error("运行阶段需要 --long-term-b、--torus 与 --six-parameter。")
    return _run_stages(args)


if __name__ == "__main__":
    raise SystemExit(main())
