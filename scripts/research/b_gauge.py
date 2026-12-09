"""S46b 的剪切规范修正（#1002）。

研究包 `dro_ephem_model_20261206` 的 `integrable/dm_B_gauge` 按 Python 重写。长期 B 的
尺寸列 `b2` 可能带一个沿切向列 `b1` 缓慢漂移的分量
`gamma(t) = b1 . b2 / |b1|^2`。相位匹配会把这个分量读成尺寸偏差，S46b 的 gamma 在
-40 年到 120 年间从 +0.82 漂到 -0.26，使 +285 km 的大尺寸偏差读成 185 km。

修正把尺寸列取为 `b2 - gs(t) b1`，其中 `gs` 是 gamma 的 10 年滑动平均。这是一个辛剪切规范
变换，`D` 不变，标准型的剪切系数变成 `kappa + dgs/dt`。修正后的 B 用于 S46b 的
参数表征，S46m 不需要修正。

运行（仓库根目录）::

    .venv/bin/python scripts/research/b_gauge.py --run --b <长期 B 产物目录> --output <产物目录>

默认 pytest 在解析构造的 B 上检查 gamma 的定义、滑动平均的边界与修正后的辛性。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts.research.ephem_dro_kernel import DAY_S, TU  # noqa: E402
from scripts.research.ephem_dro_reference import SYMPLECTIC_J  # noqa: E402
from scripts.research.floquet_start import J_S  # noqa: E402
from scripts.research.long_term_b import LongTermB  # noqa: E402
from scripts.research.long_term_b import load_products as load_long_term_b  # noqa: E402

__all__ = [
    "DEFAULT_WINDOW_YEARS",
    "ShearGauge",
    "main",
    "moving_mean",
    "shear_gauge",
    "write_products",
]

#: 滑动平均的窗口，年，口径同研究包 `dm_B_gauge` 的缺省。
DEFAULT_WINDOW_YEARS = 10.0
#: 修正窗口，年，研究包给出 -40 到 120 年的 gamma 诊断。
DIAGNOSTIC_WINDOW_YEARS = (-40.0, 120.0)
#: 产物文件名。
PRODUCT_NAME = "shear_gauge.npz"


def moving_mean(values: np.ndarray, window: int) -> np.ndarray:
    """两端窗口收缩的滑动平均，口径同 MATLAB `movmean` 的缺省。

    Args:
        values: 一维序列。
        window: 窗口长度，样本数，须为正。

    Returns:
        与输入等长的滑动平均，两端按实际可用样本数平均。
    """
    values = np.asarray(values, dtype=float).reshape(-1)
    if window < 1:
        raise ValueError(f"窗口 {window} 必须为正。")
    if window > values.size:
        window = values.size
    half = window // 2
    cumulative = np.concatenate([[0.0], np.cumsum(values)])
    index = np.arange(values.size)
    low = np.clip(index - half, 0, values.size)
    high = np.clip(index + window - half, 0, values.size)
    return (cumulative[high] - cumulative[low]) / np.maximum(high - low, 1)


@dataclass(frozen=True)
class ShearGauge:
    """剪切规范修正的结果。

    Attributes:
        window_years: 滑动平均窗口，年。
        gamma: 0.5 天采样上的原始 gamma。
        gamma_mean: 滑动平均后的 gamma，0.5 天采样。
        gamma_nodes: 节点上的滑动平均 gamma。
        shear_coefficient: 采样上的 `kappa + dgs/dt`，1/TU。
        kappa: 修正前常数标准型的剪切系数。
        gamma_start: 诊断窗口起点的 gamma 均值。
        gamma_middle: 诊断窗口中的 gamma 均值。
        gamma_end: 诊断窗口终点的 gamma 均值。
        residual_max: 去掉 10 年滑动平均后 gamma 的最大绝对值。
        residual_smoothed_max: 同一残差再做一次 10 年滑动平均后的最大绝对值，口径同研究包
            ``dm_B_gauge`` 的 10 年块平均诊断。
        kappa_relative_mean: 剪切系数相对变化的时间平均。
        kappa_relative_max: 剪切系数相对变化的最大值。
        symplectic_frobenius_max: 修正后采样上 B^T J B - J_s 的 Frobenius 范数最大值。
        normalized_defect_max: 修正后采样上按列范数外积归一的辛缺陷最大元素。
        corrected: 修正后的长期 B，节点与采样的尺寸列已减去剪切分量。
    """

    window_years: float
    gamma: np.ndarray
    gamma_mean: np.ndarray
    gamma_nodes: np.ndarray
    shear_coefficient: np.ndarray
    kappa: float
    gamma_start: float
    gamma_middle: float
    gamma_end: float
    residual_max: float
    residual_smoothed_max: float
    kappa_relative_mean: float
    kappa_relative_max: float
    symplectic_frobenius_max: float
    normalized_defect_max: float
    corrected: LongTermB


def _gamma(sample_b: np.ndarray) -> np.ndarray:
    """尺寸列与切向列的内积除以切向列的平方模，形状 `(N,)`。"""
    b1 = sample_b[:, :, 0]
    b2 = sample_b[:, :, 1]
    return np.sum(b1 * b2, axis=1) / np.sum(b1 * b1, axis=1)


def shear_gauge(
    long_term_b: LongTermB, *, window_years: float = DEFAULT_WINDOW_YEARS
) -> ShearGauge:
    """按滑动平均修正尺寸列的切向漂移。

    Args:
        long_term_b: 长期 B，须带 0.5 天采样与节点上的 B。
        window_years: 滑动平均窗口，年。

    Returns:
        修正后的长期 B 与诊断量。

    Raises:
        ValueError: 采样与节点的网格不匹配，或采样历元不等间距。
    """
    if not window_years > 0.0:
        raise ValueError(f"窗口 {window_years} 年必须为正。")
    sample_et = np.asarray(long_term_b.sample_et, dtype=float)
    if sample_et.size < 2:
        raise ValueError("长期 B 的采样少于两个。")
    step = sample_et[1] - sample_et[0]
    if not np.allclose(np.diff(sample_et), step, rtol=0.0, atol=1e-6):
        raise ValueError("采样历元必须等间距。")
    nodes = long_term_b.node_b.shape[0]
    if 4 * (nodes - 1) + 1 != sample_et.size:
        raise ValueError(f"节点与采样网格不匹配：{nodes} 个节点，{sample_et.size} 个采样。")
    window = int(round(window_years * 365.25 * DAY_S / step))
    gamma = _gamma(long_term_b.sample_b)
    gamma_mean = moving_mean(gamma, window)
    gamma_nodes = gamma_mean[::4][:nodes]
    sample_b = long_term_b.sample_b.copy()
    sample_b[:, :, 1] = sample_b[:, :, 1] - gamma_mean[:, None] * sample_b[:, :, 0]
    node_b = long_term_b.node_b.copy()
    node_b[:, :, 1] = node_b[:, :, 1] - gamma_nodes[:, None] * node_b[:, :, 0]
    shear = long_term_b.kappa + np.gradient(gamma_mean, step) * TU
    years = sample_et / DAY_S / 365.25
    start, end = DIAGNOSTIC_WINDOW_YEARS
    inside = (years >= start) & (years <= end)
    if not np.any(inside):
        raise ValueError("诊断窗口内没有采样。")
    raw_residual = gamma - gamma_mean
    smoothed = moving_mean(raw_residual, window)
    relative = np.abs((shear[inside] - long_term_b.kappa) / long_term_b.kappa)
    defect = sample_b.transpose(0, 2, 1) @ SYMPLECTIC_J @ sample_b - J_S
    columns = np.linalg.norm(sample_b, axis=1)
    scale = np.maximum(columns[:, :, None] * columns[:, None, :], 1e-300)
    normalized = np.max(np.abs(defect) / scale, axis=(1, 2))
    index = lambda value: int(np.argmin(np.abs(years - value)))  # noqa: E731
    return ShearGauge(
        window_years=float(window_years),
        gamma=gamma,
        gamma_mean=gamma_mean,
        gamma_nodes=gamma_nodes,
        shear_coefficient=shear,
        kappa=long_term_b.kappa,
        gamma_start=float(gamma_mean[index(start)]),
        gamma_middle=float(gamma_mean[index(40.0)]),
        gamma_end=float(gamma_mean[index(end)]),
        residual_max=float(np.max(np.abs(raw_residual[inside]))),
        residual_smoothed_max=float(np.max(np.abs(smoothed[inside]))),
        kappa_relative_mean=float(np.mean(relative)),
        kappa_relative_max=float(np.max(relative)),
        symplectic_frobenius_max=float(np.max(np.linalg.norm(defect, axis=(1, 2)))),
        normalized_defect_max=float(np.max(normalized)),
        corrected=replace(long_term_b, sample_b=sample_b, node_b=node_b),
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


def _finite(value: Any) -> float | None:
    """JSON 可写的有限浮点数，非有限值写 null。"""
    number = float(value)
    return number if math.isfinite(number) else None


def write_products(
    output: str | os.PathLike[str],
    gauge: ShearGauge,
    *,
    command: list[str] | None = None,
    inputs: list[Path] | None = None,
) -> Path:
    """把修正后的 B、gamma 与诊断量写成 npz 与带校验和的 manifest。"""
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    product = out / PRODUCT_NAME
    np.savez_compressed(
        product,
        gamma=gauge.gamma,
        gamma_mean=gauge.gamma_mean,
        gamma_nodes=gauge.gamma_nodes,
        shear_coefficient=gauge.shear_coefficient,
        sample_b=gauge.corrected.sample_b,
        node_b=gauge.corrected.node_b,
        sample_et=gauge.corrected.sample_et,
        node_et=gauge.corrected.node_et,
    )
    payload = {
        "schema": "e2m2e.shear_gauge/1",
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "command": list(command) if command is not None else [],
        "window_years": gauge.window_years,
        "metric": "Euclidean, canonical units (LU, LU/TU)",
        "definition": (
            "size column replaced by b2 - gs(t) b1, gs = moving mean of gamma = b1.b2/|b1|^2"
        ),
        "sigma_unchanged": True,
        "diagnostics": {
            "kappa": _finite(gauge.kappa),
            "gamma_start": _finite(gauge.gamma_start),
            "gamma_middle": _finite(gauge.gamma_middle),
            "gamma_end": _finite(gauge.gamma_end),
            "residual_max": _finite(gauge.residual_max),
            "residual_smoothed_max": _finite(gauge.residual_smoothed_max),
            "kappa_relative_mean": _finite(gauge.kappa_relative_mean),
            "kappa_relative_max": _finite(gauge.kappa_relative_max),
            "symplectic_frobenius_max": _finite(gauge.symplectic_frobenius_max),
            "normalized_defect_max": _finite(gauge.normalized_defect_max),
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


def main(argv: list[str] | None = None) -> int:
    """命令行入口：读长期 B、做剪切规范修正并写产物。"""
    parser = argparse.ArgumentParser(description="S46b 的剪切规范修正（#1002）。")
    parser.add_argument("--run", action="store_true", help="修正并写出产物")
    parser.add_argument("--b", type=Path, required=True, help="长期 B 产物的 manifest")
    parser.add_argument("--output", type=Path, required=True, help="产物目录")
    parser.add_argument(
        "--window-years", type=float, default=DEFAULT_WINDOW_YEARS, help="滑动平均窗口，年"
    )
    args = parser.parse_args(argv)
    if not args.run:
        parser.error("当前只有 --run 一项功能。")
    long_term_b = load_long_term_b(args.b)
    gauge = shear_gauge(long_term_b, window_years=args.window_years)
    manifest = write_products(
        args.output,
        gauge,
        command=[sys.executable, *sys.argv],
        inputs=[args.b],
    )
    print(
        f"gamma {gauge.gamma_start:+.3f} 到 {gauge.gamma_end:+.3f}，"
        f"修正后残差 {gauge.residual_max:.3f}，"
        f"剪切系数相对变化平均 {gauge.kappa_relative_mean:.1e} "
        f"最大 {gauge.kappa_relative_max:.1e}"
    )
    print(f"产物已写入 {manifest.parent}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
