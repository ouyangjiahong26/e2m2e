#!/usr/bin/env python
"""动力学替代轨道的全窗口中心流形频率压制手工诊断（只打印，不判定）。

完整 ``T_total = 0.1·2^16`` TU 窗口的 FFT 频率分辨率约为
``2 pi/T_total approx 9.6e-5`` rad/TU，这是分辨受迫频率与中心流形频率
nu_1/nu_2 所需的最小窗口。该负载属长弧，按重负载验证不进默认 pytest 的约定归
``scripts/`` 手工诊断。默认 pytest 套件只跑短窗口烟测。

脚本加载一个星历内核（闰秒内核由 ``load_kernel`` 自动就绪），按
``OrbitCharacterizationContext`` 的 qiao 归一化定义运行
``DynamicalSubstituteCorrector``，逐分量打印中心流形频率附近的 FFT
幅值、最大非直流幅值与两者比值。阈值只用于阅读，脚本不设通过或失败。

用法：

    .venv/bin/python scripts/diagnose_dynamical_substitution.py

星历内核从仓库 ``kernels/`` 或 ``$SPICE_KERNEL_DIR`` 读取，可用
``--kernel-dir`` 覆盖，``--ephemeris`` 指定 GM 取值。窗口可用
``--total-tu`` 等参数缩小，便于先验证脚本本身。

退出码只描述脚本自身是否跑完：0 表示诊断完成，2 表示参数不合法或星历内核不可用。
计算过程中的数值或星历异常按 Python 默认方式上报，频率压制是否达标不影响退出码。
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from e2m2e.algorithm.dynamics import CR3BPSystem
from e2m2e.algorithm.orbit_characterization import OrbitCharacterizationContext
from e2m2e.algorithm.orbit_characterization.constants import JD0_J2000
from e2m2e.algorithm.orbit_characterization.dynamical_substitution import (
    DEFAULT_DENSE_STEP,
    DEFAULT_NODE_STEP,
    DEFAULT_TOTAL_TU,
    DynamicalSubstituteCorrector,
    DynamicalSubstituteResult,
)
from e2m2e.algorithm.orbit_characterization.fft import FFTComponent
from e2m2e.data.constants import Datum
from e2m2e.data.templates.enums import LibrationPoint

#: 中心流形频率幅值相对最大非直流分量的参考阈值。
DEFAULT_THRESHOLD = 1e-3

#: 判定直流分量的频率下限（rad/TU）。
_DC_FREQ_FLOOR = 1e-6


def _default_kernel_dir() -> Path:
    """仓库 ``kernels/`` 目录。``$SPICE_KERNEL_DIR`` 优先。"""
    configured = os.environ.get("SPICE_KERNEL_DIR")
    if configured:
        return Path(configured)
    return Path(__file__).resolve().parent.parent / "kernels"


def _parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="动力学替代轨道全窗口中心流形频率压制诊断，只打印，不判定。",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        "--kernel-dir",
        type=Path,
        default=None,
        help="星历内核目录，默认取 $SPICE_KERNEL_DIR 或仓库 kernels/",
    )
    parser.add_argument("--ephemeris", default=None, help="星历基准（如 DE421），默认按固定优先级")
    parser.add_argument(
        "--libration-point",
        choices=[point.name for point in LibrationPoint],
        default="L1",
        help="平动点，默认 L1",
    )
    parser.add_argument("--epoch", type=float, default=JD0_J2000, help="参考历元（JD TDB）")
    parser.add_argument("--order", type=int, default=4, help="展开阶数，默认 4")
    parser.add_argument("--total-tu", type=float, default=DEFAULT_TOTAL_TU, help="打靶总窗口（TU）")
    parser.add_argument("--node-step", type=float, default=DEFAULT_NODE_STEP, help="节点间距（TU）")
    parser.add_argument(
        "--dense-step", type=float, default=DEFAULT_DENSE_STEP, help="稠密输出间距（TU）"
    )
    parser.add_argument("--max-iter", type=int, default=19, help="Newton 最大迭代轮数")
    parser.add_argument("--tolerance", type=float, default=1e-11, help="Newton 收敛容差")
    parser.add_argument(
        "--threshold",
        type=float,
        default=DEFAULT_THRESHOLD,
        help="打印用的中心流形频率幅值参考阈值",
    )
    return parser.parse_args(argv)


def _load_kernel(kernel_dir: Path, preferred: str | None) -> tuple[str, str]:
    """加载一个星历内核，返回文件路径与 GM 基准。"""
    from e2m2e.data.kernels.manager import SPICEManager

    manager = SPICEManager()
    path = manager.find_ephemeris_kernel(str(kernel_dir), preferred=preferred)
    manager.load_kernel(path)
    return path, manager.ephemeris_datum


def _print_component(
    label: str,
    components: list[FFTComponent],
    central_frequencies: tuple[float, float],
    threshold: float,
) -> None:
    """打印一个方向的中心流形频率幅值与比值。"""
    non_dc = [component for component in components if abs(component.freq) > _DC_FREQ_FLOOR]
    if not non_dc:
        print(f"  {label}: 无非直流分量")
        return
    max_amp = max(component.amp for component in non_dc)
    print(f"  {label}: 最大非直流幅值 {max_amp:.6e}")
    for nu in central_frequencies:
        nearest = min(non_dc, key=lambda component: abs(component.freq - nu))
        ratio = nearest.amp / max_amp if max_amp > 0.0 else float("nan")
        print(
            f"    nu={nu:.6f}  最近频点={nearest.freq:.6e}  "
            f"幅值={nearest.amp:.6e}  比值={ratio:.6e}  阈值={threshold:.1e}"
        )


def _print_result(
    result: DynamicalSubstituteResult,
    central_frequencies: tuple[float, float],
    threshold: float,
) -> None:
    """打印诊断摘要与逐分量频率表。"""
    print(
        f"spice_available={result.spice_available} backend={result.backend} "
        f"residual_norm={result.residual_norm:.6e} samples={result.tlist.size}"
    )
    for label in ("x", "y", "z"):
        _print_component(label, result.fft_components[label], central_frequencies, threshold)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    kernel_dir = args.kernel_dir if args.kernel_dir is not None else _default_kernel_dir()

    try:
        kernel_path, datum = _load_kernel(kernel_dir, args.ephemeris)
    except (FileNotFoundError, ValueError) as exc:
        print(f"星历内核不可用：{exc}")
        return 2

    try:
        system = CR3BPSystem(
            mu=Datum.DE421.mu, primary="Earth", secondary="Moon"
        )._with_default_scales()
        context = OrbitCharacterizationContext(
            system=system,
            libration_point=LibrationPoint[args.libration_point],
            epoch=args.epoch,
            order=args.order,
        )
    except (TypeError, ValueError) as exc:
        print(f"上下文参数不合法：{exc}")
        return 2

    print(f"星历内核：{kernel_path}（{datum}）")
    print(
        f"上下文：{context.libration_point.name} epoch={context.epoch:.1f} "
        f"order={context.order} mu={context.mu:.12e}"
    )
    print(
        f"窗口：total_tu={args.total_tu} node_step={args.node_step} "
        f"dense_step={args.dense_step} max_iter={args.max_iter} "
        f"tolerance={args.tolerance}"
    )

    corrector = DynamicalSubstituteCorrector(
        context=context,
        t_total=args.total_tu,
        node_step=args.node_step,
        dense_step=args.dense_step,
        max_iter=args.max_iter,
        tolerance=args.tolerance,
        prefer="fft",
        spice_optional=False,
    )
    result = corrector.reduce()
    _print_result(result, context.central_frequencies, args.threshold)
    return 0


if __name__ == "__main__":
    sys.exit(main())
