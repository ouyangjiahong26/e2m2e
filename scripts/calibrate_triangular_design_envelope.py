"""L4/L5 李萨如单轨设计的 amplitude_in 收敛域扫描（#913）。

用法：
    .venv/bin/python scripts/calibrate_triangular_design_envelope.py
    .venv/bin/python scripts/calibrate_triangular_design_envelope.py \
        --amplitudes 1000 2000 5000

扫描方式与 ADR 0071 的声明策略一致：orbit_type 取 l4 与 l5，
amplitude_out 固定为缺省 6000 km，phase 用缺省 0，epoch 用缺省，
duration 与 output_step 用请求缺省（l4/l5 的 duration 缺省为一年
31557600 s，与包络声明覆盖纯缺省请求的约定一致。--duration-days
可覆盖，首版标定曾用 30 天短弧）。每个 amplitude_in 首次设计并记录
收敛状态、修正迭代数与位置残差，结果连同 duration 追加写入
``scripts/.cache/triangular_design_envelope.json``，重复运行跳过
(orbit_type, amplitude_in, duration) 相同的已记录组合。``--no-cache``
忽略记录强制复算，换机器复现声明边界时用。

粗网格即可支撑保守包络：上界取收敛段内的保守圆整值，不取首个失败点。
发散与修正失败样本（DesignNotConvergedError）是标定数据，打印在表格
里。缺内核、缺 Rust 扩展一类环境异常按原类型抛出，不写记录。正常完成
的运行退出码为 0，记录与实测不一致以人工复核为准。不要在 scripts/ 里
用 uv run，它会触发 editable 重建。
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from types import SimpleNamespace
from typing import Any

from e2m2e.algorithm.design.design_orbit import DesignNotConvergedError, design_orbit

_RECORD_PATH = Path(__file__).resolve().parent / ".cache" / "triangular_design_envelope.json"
#: l4/l5（以及其余 CR3BP 族）的请求缺省传播时长。
_DEFAULT_DURATION_SEC = 31557600.0
_DEFAULT_AMPLITUDES = (
    1000.0,
    2000.0,
    5000.0,
    10000.0,
    20000.0,
    30000.0,
    40000.0,
    60000.0,
    80000.0,
    100000.0,
)


def _request(orbit_type: str, amplitude_in: float, duration_sec: float) -> SimpleNamespace:
    """构造扫描用请求。

    扫描要判定包络，不能先受包络约束：``DesignOrbitRequest`` 的
    ``model_validator`` 按 ``valid_ranges`` 校验已声明的 ``amplitude_in``
    边界，声明后再扫包络外的点会在构造期抛 ValidationError。这里按
    ``design_orbit`` 实际读取的属性直接构造，取值与请求缺省值一致。
    """
    return SimpleNamespace(
        orbit_type=orbit_type,
        amplitude=None,
        phase=None,
        direction=None,
        collinear_point=None,
        north_south=None,
        amplitude_in=amplitude_in,
        amplitude_out=6000.0,
        phase_in=0.0,
        phase_out=0.0,
        perilune_height=None,
        resonance_p=None,
        resonance_q=None,
        resonance_direction=None,
        inclination=None,
        arg_of_pericenter=None,
        semi_major_axis=None,
        eccentricity=None,
        right_ascension_of_ascending_node=None,
        argument_of_perigee=None,
        true_anomaly=None,
        epoch=(2024, 1, 1, 0, 0, 0.0),
        duration=duration_sec,
        output_step=3600.0,
        perturbation=None,
        dyb=None,
        earth_degree=10,
        moon_degree=10,
        correction_method="two_level",
        correction_revolutions=1,
    )


def _run_one(orbit_type: str, amplitude_in: float, duration_sec: float | None) -> dict[str, Any]:
    request = _request(
        orbit_type,
        amplitude_in,
        _DEFAULT_DURATION_SEC if duration_sec is None else duration_sec,
    )
    started = time.time()
    try:
        result = design_orbit(request)
    except DesignNotConvergedError as exc:
        # 修正不收敛是标定数据。环境异常（缺内核、缺扩展）按原类型抛出
        return {
            "orbit_type": orbit_type,
            "amplitude_in_km": amplitude_in,
            "duration_sec": request.duration,
            "status": "NOT_CONVERGED",
            "message": str(exc)[:200],
            "elapsed_sec": round(time.time() - started, 1),
        }
    return {
        "orbit_type": orbit_type,
        "amplitude_in_km": amplitude_in,
        "duration_sec": request.duration,
        "status": result.status.name,
        "cause": result.cause.name,
        "message": result.message,
        "correction_method": result.correction_method,
        "iterations": int(result.correction.iterations),
        "max_residual_km": float(result.correction.max_residual),
        "ephemeris_points": len(result.ephemeris),
        "cr3bp_jacobi": float(result.cr3bp_jacobi),
        "elapsed_sec": round(time.time() - started, 1),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--amplitudes",
        nargs="+",
        type=float,
        default=list(_DEFAULT_AMPLITUDES),
        help="待扫描的 amplitude_in 网格（km）",
    )
    parser.add_argument(
        "--orbit-types", nargs="+", default=["l4", "l5"], help="待扫描的 orbit_type"
    )
    parser.add_argument(
        "--no-cache",
        action="store_true",
        help="忽略既有记录强制复算（换机器复现声明边界时用）",
    )
    parser.add_argument(
        "--duration-days",
        type=float,
        default=None,
        help="传播时长覆盖（天）。缺省用请求默认时长（l4/l5 为一年）",
    )
    args = parser.parse_args()

    duration_sec = None if args.duration_days is None else args.duration_days * 86400.0

    # stored 是写入文件的全集。records 只是本次可复用的查表视图（键含解析后的
    # duration 秒数）。--no-cache 时复算结果覆盖同键旧记录后整体写回，
    # 不动其他设置的记录。
    def _key(row: dict[str, Any]) -> str:
        return f"{row['orbit_type']}:{row['amplitude_in_km']}:{int(row['duration_sec'])}"

    stored: list[dict[str, Any]] = []
    if _RECORD_PATH.exists():
        stored = list(json.loads(_RECORD_PATH.read_text(encoding="utf-8")))
    records: dict[str, dict[str, Any]] = {} if args.no_cache else {_key(r): r for r in stored}

    rows = []
    for orbit_type in args.orbit_types:
        effective_duration = duration_sec if duration_sec is not None else _DEFAULT_DURATION_SEC
        for amplitude_in in args.amplitudes:
            key = f"{orbit_type}:{amplitude_in}:{int(effective_duration)}"
            if key in records:
                rows.append(records[key])
                print(f"[cached] {key}")
                continue
            row = _run_one(orbit_type, amplitude_in, duration_sec)
            rows.append(row)
            print(
                f"{key} {row['status']} iters={row.get('iterations')} "
                f"residual={row.get('max_residual_km')} ({row['elapsed_sec']}s)"
            )
            stored = [r for r in stored if _key(r) != key]
            stored.append(row)
            _RECORD_PATH.parent.mkdir(parents=True, exist_ok=True)
            _RECORD_PATH.write_text(
                json.dumps(stored, ensure_ascii=False, indent=2),
                encoding="utf-8",
            )

    print("\norbit_type | amplitude_in km | status | iters | residual km | elapsed s")
    for row in rows:
        print(
            f"{row['orbit_type']:>10} | {row['amplitude_in_km']:15.0f} | "
            f"{row['status']:>22} | {str(row.get('iterations')):>5} | "
            f"{str(row.get('max_residual_km')):>12} | {row['elapsed_sec']:8.1f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
