"""全时段长窗口模态投影牛顿（#1002）。

研究包 `dro_ephem_model_20261206` 的 `substitute/dm_ms_mpn` 按 Python 重写。在 #998 的
全时段参考轨道与 #992 的长期 B 上，把自由线与只差 `6e-5` 到 `3e-4 rad/TU` 的受迫
格点线分开（±150 年窗口分不开，全时段可以），给出 ET 0 的自由模态坐标与修正后的初值。

- 自由模态模板：`s_j(t) = Phi(t, 0) B(0) e_j = B(t) e^{D t} e_j`，`j = 3..6`，
  取位置行，面内用 `x + i y`，面外用 `z`。
- 频带拟合：在载频（面内 `-nu_p`、`+nu_p`，面外 `nu_v`、`omega_D - nu_v`、
  `omega_D + nu_v`）附近解调，10 年 Hann 平方低通，30 天抽样，用载频处的自由线与
  ±5e-3 内阶数不超过 14 的全部格点线做最小二乘。
- 轨道与模板在同一组载频上的系数给出自由模态的四个实坐标 `y`。
- 修正 `x0 -> x0 - blkdiag(C0, C0) B(0) y`，修正量为零表示轨道已无残余自由模态。

运行（仓库根目录，需要参考轨道与长期 B 产物）::

    .venv/bin/python scripts/research/long_window_mpn.py --run --reference <参考轨道目录>
        --b <长期 B 产物目录> --output <产物目录> --x0 <六个初值分量>

默认 pytest 只跑合成信号与合成模板上的系数恢复，不读全时段产物。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_dro_kernel import DAY_S, LU, TU  # noqa: E402
from scripts.research.long_term_b import LongTermB  # noqa: E402

__all__ = [
    "BAND_HALF_WIDTH",
    "LATTICE_MAX_ORDER",
    "MpnResult",
    "band_coefficient",
    "long_window_mpn",
    "load_products",
    "main",
    "write_products",
]

#: 载频附近的搜索半宽，rad/TU，口径同研究包。
BAND_HALF_WIDTH = 5e-3
#: 格点线的阶数上限。
LATTICE_MAX_ORDER = 14
#: 低通核长度，年。
LOWPASS_YEARS = 10.0
#: 抽样间隔，天。
DECIMATION_DAYS = 30.0
#: 载频相对自由线的排除距离，rad/TU。
CARRIER_EXCLUSION = 1e-7
#: 格点线的合并容差，rad/TU。
LINE_MERGE_TOLERANCE = 2e-6
#: 地球、太阳与月球轨道三个方向的角速度，rad/TU。
OMEGA_E = np.array([0.99154828857, 0.07480066375, 0.92519871658, 1.00402177967])
#: 产物文件名。
PRODUCT_NAME = "long_window_mpn.npz"


@dataclass(frozen=True)
class MpnResult:
    """一次长窗口模态投影牛顿的结果。

    Attributes:
        omega_d: 格点基频，rad/TU。
        nu_p: 面内椭圆频率，rad/TU。
        nu_v: 面外椭圆频率，rad/TU。
        carriers: 五个载频，rad/TU。
        amplitudes: 轨道在五个载频上的自由线系数，km。
        template_response: 模板在五个载频、四个模态上的复响应，形状 `(5, 4)`。
        coordinates: 四个自由模态坐标。
        correction_rotating: 旋转系正则坐标下的初值修正，形状 `(6,)`。
        correction_inertial: 地心 J2000 下的初值修正，形状 `(6,)`。
        correction_km: 修正的位置模长，km。
        correction_m_s: 修正的速度模长，m/s。
        residual_relative: 拟合残差相对系数的比值。
        lines_per_band: 每个载频使用的格点线数。
        x0: 修正前的初值，LU 与 LU/TU。
        x0_corrected: 修正后的初值，LU 与 LU/TU。
        seconds: 计算耗时，s。
    """

    omega_d: float
    nu_p: float
    nu_v: float
    carriers: np.ndarray
    amplitudes: np.ndarray
    template_response: np.ndarray
    coordinates: np.ndarray
    correction_rotating: np.ndarray
    correction_inertial: np.ndarray
    correction_km: float
    correction_m_s: float
    residual_relative: float
    lines_per_band: np.ndarray
    x0: np.ndarray
    x0_corrected: np.ndarray
    seconds: float


def _lattice_basis() -> tuple[np.ndarray, np.ndarray]:
    """四维整数格点与它们的阶数，阶数不超过 14。"""
    axis = np.arange(-LATTICE_MAX_ORDER, LATTICE_MAX_ORDER + 1)
    mesh = np.meshgrid(axis, axis, axis, axis, indexing="ij")
    grid = np.stack(mesh, axis=-1).reshape(-1, 4)
    order = np.abs(grid).sum(axis=1)
    keep = order <= LATTICE_MAX_ORDER
    return grid[keep], order[keep]


_LATTICE, _LATTICE_ORDER = _lattice_basis()


def _hann_square(count: int) -> np.ndarray:
    """Hann 平方低通核，归一化和为 1。"""
    index = np.arange(1, count + 1)
    kernel = (1.0 + np.cos(2.0 * math.pi * (index - (count + 1) / 2.0) / (count + 1))) ** 2
    return kernel / np.sum(kernel)


def band_coefficient(
    t: np.ndarray,
    signal: np.ndarray,
    carrier: float,
    omega_d: float,
    parity: int,
) -> tuple[complex, int]:
    """载频处的自由线系数与同频带的格点线数。

    信号先按载频解调，10 年 Hann 平方低通，30 天抽样，再用常数项（载频处的自由线）
    与频带内格点线做最小二乘。距载频不足两个瑞利分辨率的格点线与载频不可分，一并
    计入载频项。

    Args:
        t: 采样时刻，TU，须等间距。
        signal: 实信号或复信号。
        carrier: 载频，rad/TU。
        omega_d: 格点基频，rad/TU。
        parity: 面外格点系数的奇偶性要求，面内取 0，面外取 1。

    Returns:
        载频处的复系数与使用的格点线数。
    """
    t = np.asarray(t, dtype=float).reshape(-1)
    signal = np.asarray(signal)
    if t.size != signal.size or t.size < 8:
        raise ValueError("时刻与信号长度须相同且不少于 8 个点。")
    step = float(t[1] - t[0])
    if not np.allclose(np.diff(t), step, rtol=1e-9, atol=1e-9):
        raise ValueError("采样时刻必须等间距。")
    demodulated = signal * np.exp(-1j * carrier * t)
    count = int(round(LOWPASS_YEARS * 365.25 * DAY_S / TU / step))
    if count < 1 or 2 * count + 8 > t.size:
        raise ValueError(f"低通核 {count} 个样本超过窗口长度 {t.size}。")
    kernel = _hann_square(count)
    filtered = np.convolve(demodulated, kernel, mode="same")
    stride = int(round(DECIMATION_DAYS * DAY_S / TU / step))
    if stride < 1:
        raise ValueError("抽样间隔小于采样步长。")
    selection = np.arange(count, t.size - count, stride)
    if selection.size < 8:
        raise ValueError("抽样后样本不足。")
    te = t[selection]
    observed = filtered[selection]
    span = float(te[-1] - te[0])
    weight = (1.0 + np.cos(2.0 * math.pi * (te - te.mean()) / span)) ** 2

    # 距离载频不足两个瑞利分辨率的格点线在数值上不可分，并入载频项。
    resolution = 2.0 / span
    exclusion = max(CARRIER_EXCLUSION, resolution)
    selected = _LATTICE[(_LATTICE[:, 3] % 2) == parity]
    selected_order = _LATTICE_ORDER[(_LATTICE[:, 3] % 2) == parity]
    wave = selected @ OMEGA_E
    frequencies: list[float] = []
    for multiple in range(-5, 6):
        offsets = multiple * omega_d + wave - carrier
        order = abs(multiple) + selected_order
        inside = (
            (np.abs(offsets) < BAND_HALF_WIDTH)
            & (np.abs(offsets) > exclusion)
            & (order <= LATTICE_MAX_ORDER)
        )
        frequencies.append(offsets[inside])
    joined = np.sort(np.concatenate(frequencies)) if frequencies else np.zeros(0)
    if joined.size:
        keep = np.concatenate([[True], np.diff(joined) > LINE_MERGE_TOLERANCE])
        joined = joined[keep]
    root_weight = np.sqrt(weight)
    design = np.column_stack([np.ones_like(te), np.exp(1j * np.outer(te, joined))])
    coefficients, _residuals, _rank, _singular = np.linalg.lstsq(
        design * root_weight[:, None], observed * root_weight, rcond=None
    )
    return complex(coefficients[0]), int(joined.size)


def _exp_plus(d: np.ndarray, t: np.ndarray) -> np.ndarray:
    """`exp(D t)` 的解析式，形状 `(N, 6, 6)`。"""
    t = np.asarray(t, dtype=float).reshape(-1)
    out = np.zeros((t.size, 6, 6))
    out[:, 0, 0] = 1.0
    out[:, 1, 1] = 1.0
    out[:, 0, 1] = d[0, 1] * t
    for start in (2, 4):
        angle = d[start + 1, start] * t
        out[:, start, start] = np.cos(angle)
        out[:, start + 1, start + 1] = np.cos(angle)
        out[:, start, start + 1] = -np.sin(angle)
        out[:, start + 1, start] = np.sin(angle)
    return out


def long_window_mpn(
    reference: dict[str, np.ndarray],
    long_term_b: LongTermB,
    omega_d: float,
    x0: np.ndarray,
    *,
    step: int = 2,
) -> MpnResult:
    """在全时段参考轨道上求自由模态坐标并给出修正初值。

    Args:
        reference: 参考轨道数组，须含 `sample_et`、`moon_relative_position`、
            `sample_axes` 与 `node_et`。
        long_term_b: 长期 B，节点与采样网格须与参考轨道一致。
        omega_d: 全时段频谱给出的格点基频，rad/TU。
        x0: 参考轨道在 ET 0 的地心 J2000 初值。
        step: 采样抽稀步长，缺省 2。

    Returns:
        自由模态坐标、修正量与诊断。

    Raises:
        ValueError: 网格不一致，或抽样后样本不足。
    """
    started = time.perf_counter()
    node_et = np.asarray(reference["node_et"], dtype=float)
    sample_et = np.asarray(reference["sample_et"], dtype=float)
    if node_et.shape != long_term_b.node_et.shape or not np.allclose(
        node_et, long_term_b.node_et, rtol=0.0, atol=1e-6
    ):
        raise ValueError("参考轨道与长期 B 的节点网格不一致。")
    if sample_et.shape != long_term_b.sample_et.shape or not np.allclose(
        sample_et, long_term_b.sample_et, rtol=0.0, atol=1e-6
    ):
        raise ValueError("参考轨道与长期 B 的采样网格不一致。")
    if step < 1:
        raise ValueError(f"抽稀步长 {step} 必须为正。")
    index = np.arange(0, sample_et.size, step)
    t = sample_et[index] / TU
    rho = np.asarray(reference["moon_relative_position"], dtype=float)[index]
    plane = rho[:, 0] + 1j * rho[:, 1]
    vertical = rho[:, 2]
    d = long_term_b.d
    nu_p = float(d[3, 2])
    nu_v = float(d[5, 4])
    generator = _exp_plus(d, t)
    basis = np.einsum("kij,kjl->kil", long_term_b.sample_b[index], generator)
    templates = basis[:, :3, 2:6]
    carriers = np.array([-nu_p, nu_p, nu_v, omega_d - nu_v, omega_d + nu_v])
    kinds = np.array([0, 0, 1, 1, 1])
    amplitudes = np.zeros(5, dtype=complex)
    response = np.zeros((5, 4), dtype=complex)
    lines = np.zeros(5, dtype=int)
    for position, carrier in enumerate(carriers):
        signal = plane if kinds[position] == 0 else vertical
        parity = 0 if kinds[position] == 0 else 1
        amplitudes[position], lines[position] = band_coefficient(
            t, signal, float(carrier), omega_d, parity
        )
        for column in range(4):
            local = templates[:, :, column]
            template_signal = (
                local[:, 0] + 1j * local[:, 1] if kinds[position] == 0 else local[:, 2]
            )
            response[position, column], _count = band_coefficient(
                t, template_signal, float(carrier), omega_d, parity
            )
    design = np.vstack([response.real, response.imag])
    target = np.concatenate([amplitudes.real, amplitudes.imag])
    coordinates, _residuals, _rank, _singular = np.linalg.lstsq(design, target, rcond=None)
    residual = float(np.linalg.norm(target - design @ coordinates) / np.linalg.norm(target))
    zero_index = int(np.argmin(np.abs(sample_et)))
    axes = np.asarray(reference["sample_axes"], dtype=float)[zero_index]
    correction_rotating = -long_term_b.b0[:, 2:6] @ coordinates
    correction_inertial = block_diag(axes, axes) @ correction_rotating
    start = np.asarray(x0, dtype=float).reshape(6)
    return MpnResult(
        omega_d=float(omega_d),
        nu_p=nu_p,
        nu_v=nu_v,
        carriers=carriers,
        amplitudes=amplitudes * LU,
        template_response=response,
        coordinates=coordinates,
        correction_rotating=correction_rotating,
        correction_inertial=correction_inertial,
        correction_km=float(np.linalg.norm(correction_inertial[:3]) * LU),
        correction_m_s=float(np.linalg.norm(correction_inertial[3:]) * LU / TU * 1e3),
        residual_relative=residual,
        lines_per_band=lines,
        x0=start,
        x0_corrected=start + correction_inertial,
        seconds=time.perf_counter() - started,
    )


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


def write_products(
    output: str | os.PathLike[str],
    result: MpnResult,
    *,
    command: list[str] | None = None,
    inputs: list[Path] | None = None,
) -> Path:
    """把自由模态坐标、修正初值与诊断写成 npz 与带校验和的 manifest。"""
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    product = out / PRODUCT_NAME
    np.savez_compressed(
        product,
        omega_d=np.asarray(result.omega_d),
        nu_p=np.asarray(result.nu_p),
        nu_v=np.asarray(result.nu_v),
        carriers=result.carriers,
        amplitudes_km=result.amplitudes,
        template_response=result.template_response,
        coordinates=result.coordinates,
        correction_rotating=result.correction_rotating,
        correction_inertial=result.correction_inertial,
        correction_km=np.asarray(result.correction_km),
        correction_m_s=np.asarray(result.correction_m_s),
        residual_relative=np.asarray(result.residual_relative),
        lines_per_band=result.lines_per_band,
        x0=result.x0,
        x0_corrected=result.x0_corrected,
    )
    payload = {
        "schema": "e2m2e.long_window_mpn/1",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "command": list(command) if command is not None else [],
        "settings": {
            "band_half_width": BAND_HALF_WIDTH,
            "lattice_max_order": LATTICE_MAX_ORDER,
            "lowpass_years": LOWPASS_YEARS,
            "decimation_days": DECIMATION_DAYS,
        },
        "result": {
            "omega_d": float(result.omega_d),
            "nu_p": float(result.nu_p),
            "nu_v": float(result.nu_v),
            "carriers": result.carriers.tolist(),
            "amplitudes_km": [float(abs(value)) for value in result.amplitudes],
            "coordinates": result.coordinates.tolist(),
            "correction_km": float(result.correction_km),
            "correction_m_s": float(result.correction_m_s),
            "residual_relative": float(result.residual_relative),
            "lines_per_band": result.lines_per_band.tolist(),
            "x0": result.x0.tolist(),
            "x0_corrected": result.x0_corrected.tolist(),
            "seconds": float(result.seconds),
        },
        "input": [
            {**_file_entry(path), "path": str(path)} for path in (inputs or []) if path.is_file()
        ],
        "files": [_file_entry(product)],
    }
    (out / "SHA256SUMS").write_text(f"{_sha256(product)}  {product.name}" + "\n", encoding="utf-8")
    manifest = out / "manifest.json"
    manifest.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return manifest


def load_products(
    manifest_path: str | os.PathLike[str],
) -> MpnResult:
    """按 manifest 读回自由模态结果，先核对产物校验和。"""
    manifest_file = Path(manifest_path)
    manifest = json.loads(manifest_file.read_text(encoding="utf-8"))
    directory = manifest_file.parent
    for entry in manifest["files"]:
        path = directory / str(entry["name"])
        if not path.is_file() or _sha256(path) != entry["sha256"]:
            raise ValueError(f"产物文件 {path} 缺失或校验和不符。")
    with np.load(directory / PRODUCT_NAME) as data:
        return MpnResult(
            omega_d=float(data["omega_d"]),
            nu_p=float(data["nu_p"]),
            nu_v=float(data["nu_v"]),
            carriers=np.asarray(data["carriers"], dtype=float),
            amplitudes=np.asarray(data["amplitudes_km"], dtype=complex),
            template_response=np.asarray(data["template_response"], dtype=complex),
            coordinates=np.asarray(data["coordinates"], dtype=float),
            correction_rotating=np.asarray(data["correction_rotating"], dtype=float),
            correction_inertial=np.asarray(data["correction_inertial"], dtype=float),
            correction_km=float(data["correction_km"]),
            correction_m_s=float(data["correction_m_s"]),
            residual_relative=float(data["residual_relative"]),
            lines_per_band=np.asarray(data["lines_per_band"], dtype=int),
            x0=np.asarray(data["x0"], dtype=float),
            x0_corrected=np.asarray(data["x0_corrected"], dtype=float),
            seconds=float(manifest["result"]["seconds"]),
        )


def _load_reference(directory: Path) -> dict[str, np.ndarray]:
    """读参考轨道产物里的 MPN 需要四个数组。"""
    with np.load(directory / "reference_orbit.npz") as data:
        return {
            "node_et": np.asarray(data["node_et"], dtype=float),
            "sample_et": np.asarray(data["sample_et"], dtype=float),
            "sample_axes": np.asarray(data["sample_axes"], dtype=float),
            "moon_relative_position": np.asarray(data["moon_relative_position"], dtype=float),
        }


def main(argv: list[str] | None = None) -> int:
    """命令行入口：读参考轨道与长期 B，求自由模态坐标并写产物。"""
    parser = argparse.ArgumentParser(description="全时段长窗口模态投影牛顿（#1002）。")
    parser.add_argument("--run", action="store_true", help="计算并写出产物")
    parser.add_argument("--reference", type=Path, required=True, help="参考轨道产物目录")
    parser.add_argument("--b", type=Path, required=True, help="长期 B 产物的 manifest")
    parser.add_argument("--output", type=Path, required=True, help="产物目录")
    parser.add_argument("--step", type=int, default=2, help="采样抽稀步长")
    parser.add_argument(
        "--x0",
        type=float,
        nargs=6,
        required=True,
        help="参考轨道 ET 0 的初值，LU 与 LU/TU",
    )
    args = parser.parse_args(argv)
    if not args.run:
        parser.error("当前只有 --run 一项功能。")
    from scripts.research.long_term_b import load_products as load_long_term_b

    reference = _load_reference(args.reference)
    long_term_b = load_long_term_b(args.b)
    spectrum = json.loads((args.reference / "spectrum.json").read_text(encoding="utf-8"))
    result = long_window_mpn(
        reference,
        long_term_b,
        float(spectrum["omega_d"]),
        np.asarray(args.x0, dtype=float),
        step=args.step,
    )
    manifest = write_products(
        args.output,
        result,
        command=[sys.executable, *sys.argv],
        inputs=[args.b, args.reference / "reference_orbit.npz"],
    )
    print(
        f"自由线幅度 {[f'{abs(value):.4g}' for value in result.amplitudes]} km，"
        f"坐标 {np.round(result.coordinates, 6)}，"
        f"修正 {result.correction_km:.3f} km，残差 {result.residual_relative:.3f}"
    )
    print(f"产物已写入 {manifest.parent}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
