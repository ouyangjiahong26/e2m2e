"""地心宿命 DA 多项式流与逐格积分的单位时间对照（issue #826，ADR 0059）。

对同一格（低倾圆轨 0.2 a_moon，EM 模型）分别测：

- DA 路径：``propagate_geocentric_fate_da_py`` 做一次格心传播，得到整格的
  状态与 MEGNO 多项式。
- 逐格路径：``propagate_geocentric_fate_map_py`` 做一次单点传播。

两者比值即盈亏格点数 N*：一格覆盖率超过 N* 个采样点时 DA 路径更省时。
测量覆盖组合 ``{6 小时, 1 天} × {2, 4 阶}``，固定 RK4 步长 600 s，逐点直接
积分取 rtol 1e-9、max_step 6 小时（制图侧缺省）。每个配置预热一次后重复
三次取中位数，同时记录格心终态对直接积分的最大位置误差（km），结果写入
``datasets/da_flow/fate_map_timing.csv`` 并打印表格。步长是调用方参数，
N* 随步长近似线性变化，本表的步长固定为 600 s。

数值依赖构建档位与机器。用 ``make dev-release`` 构建扩展后运行::

    .venv/bin/python scripts/da_fate_map_timing.py

CSV 里同时记录构建档位（``debug``/``release``），release 档位才代表发行
版本的性能。debug 档位的 DA 算术常数因子偏大，N* 仅供参考。
"""

from __future__ import annotations

import math
import statistics
import sys
import time
from pathlib import Path

from e2m2e.algorithm.spatiography.cartography import (
    ECLIPSE_EPOCH_SCENARIO,
    elements_to_state,
)
from e2m2e.algorithm.spatiography.constants import PRIMER_DEFAULTS as C
from e2m2e.algorithm.spatiography.scales import hill_radius_earth, hill_radius_moon
from e2m2e.integrators import (
    da_init_py,
    propagate_geocentric_fate_da_py,
    propagate_geocentric_fate_map_py,
)

SPANS_S = (6.0 * 3600.0, 86_400.0)
ORDERS = (2, 4)
STEP_S = 600.0
RTOL = 1e-9
MAX_STEP_S = 6.0 * 3600.0
REPEATS = 3
OUTPUT = Path(__file__).resolve().parents[1] / "datasets" / "da_flow" / "fate_map_timing.csv"

MOON_ELEMENTS = list(ECLIPSE_EPOCH_SCENARIO.moon_elements)
HILL_EARTH = hill_radius_earth(C)
HILL_MOON = hill_radius_moon(C)


def _state() -> list[float]:
    """低倾圆轨 0.2 a_moon（secular_cislunar 区，远离月球），命名场景角度截面。"""
    state = elements_to_state(
        0.2 * C.moon_a_km,
        0.0,
        math.radians(C.moon_inc_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.raan_deg),
        math.radians(ECLIPSE_EPOCH_SCENARIO.argp_deg),
        0.0,
        C.earth_gm,
    )
    return [float(v) for v in state]


def _run_da(state: list[float], span_s: float, order: int) -> dict:
    return propagate_geocentric_fate_da_py(
        C.earth_gm,
        C.moon_gm,
        MOON_ELEMENTS,
        0.0,
        None,
        C.earth_ref_radius_km,
        C.moon_radius_km,
        HILL_EARTH,
        HILL_MOON,
        span_s,
        [0.0, span_s],
        state,
        order,
        STEP_S,
    )


def _run_direct(state: list[float], span_s: float) -> dict:
    return propagate_geocentric_fate_map_py(
        C.earth_gm,
        C.moon_gm,
        MOON_ELEMENTS,
        0.0,
        None,
        C.earth_ref_radius_km,
        C.moon_radius_km,
        HILL_EARTH,
        HILL_MOON,
        span_s,
        True,
        2,
        state,
        RTOL,
        MAX_STEP_S,
        None,
    )


def _median_seconds(run) -> float:
    run()
    samples = []
    for _ in range(REPEATS):
        start = time.perf_counter()
        run()
        samples.append(time.perf_counter() - start)
    return statistics.median(samples)


def _profile() -> str:
    """扩展自报的构建档位（``cfg!(debug_assertions)``）。"""
    import e2m2e._integrators as extension

    profile = getattr(extension, "_build_profile_py", None)
    if profile is None:
        raise RuntimeError("扩展缺少 _build_profile_py（需要 ABI v34 及以上），请用 make dev 重建")
    return str(profile())


def main() -> None:
    da_init_py(max(ORDERS), 6)
    state = _state()
    profile = _profile()
    rows = [
        (
            "span_days",
            "order",
            "step_s",
            "profile",
            "da_cell_s",
            "direct_point_s",
            "break_even_points",
            "n_steps",
            "max_position_error_km",
        )
    ]
    print(f"profile={profile} step={STEP_S} s rtol={RTOL} max_step={MAX_STEP_S} s")
    for span_s in SPANS_S:
        direct = _run_direct(state, span_s)
        t_direct = _median_seconds(lambda span_s=span_s: _run_direct(state, span_s))
        for order in ORDERS:
            da = _run_da(state, span_s, order)
            t_da = _median_seconds(lambda span_s=span_s, order=order: _run_da(state, span_s, order))
            error = max(
                abs(a - b)
                for a, b in zip(da["states"][-1][:3], direct["states"][-1][:3], strict=True)
            )
            n_steps = int(round(span_s / STEP_S))
            break_even = t_da / t_direct
            rows.append(
                (
                    f"{span_s / 86_400.0:.6g}",
                    str(order),
                    f"{STEP_S:.6g}",
                    profile,
                    f"{t_da:.6e}",
                    f"{t_direct:.6e}",
                    f"{break_even:.3f}",
                    str(n_steps),
                    f"{error:.3e}",
                )
            )
            print(
                f"span={span_s / 3600.0:6.1f} h order={order} "
                f"da={t_da * 1e3:8.3f} ms direct={t_direct * 1e3:8.3f} ms "
                f"break_even={break_even:7.2f} points err={error:.2e} km"
            )

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        for row in rows:
            handle.write(",".join(row) + "\n")
    print(f"wrote {OUTPUT}")


if __name__ == "__main__":
    sys.exit(main())
