"""qiao 地月空间轨道表征计算流程的数值比对离线诊断（只打印，不判定）。

手工诊断入口。读入 qiao 导出的地月空间轨道表征计算流程的状态，用同一初值把
e2m2e 的计算流程运行一遍，逐点打印差异表，并对照频率与作用量。脚本不给
阈值、不下结论、不设通过或失败，输出差异大小由使用者自行判断。

边界（ADR 0066）：

- 不进 pytest 集合，不被 CI 或 Makefile 调用。
- 不作为任何测试的 oracle，也不进发布约定。
- 仓库不附带 qiao 数据，导出文件与内核由使用者自备。

用法：

    .venv/bin/python scripts/diagnose_qiao_orbit_characterization.py /path/to/qiao-chain.mat \
        --libration-point L1 --epoch 2451545.0 --order 4

星历路径需要 ``kernels/`` 或 ``$SPICE_KERNEL_DIR`` 内有 ``.tls`` 与
``.bsp`` 内核（``make setup`` 拉取）。脚本只加载一个星历内核，选择按
``SPICEManager.find_ephemeris_kernel`` 的固定优先级，也可用
``--ephemeris DE421`` 指定所用星历，并打印实际内核文件名与 GM 基准。只想核对
纯 CR3BP 情形时显式加 ``--force-cr3bp``，此时 quasi-Floquet 方法默认取
``constant``。

输入约定：``.npz`` 或 MATLAB v5 的 ``.mat``。键名按下方别名表匹配，大小写
不敏感。只有 ``x0`` 是必需的，其余按组可选，缺哪组就跳过哪组。

===============  =========  =====================================================
组               别名       含义
===============  =========  =====================================================
初值             ``x0``     初始 rho 状态 ``[rho, rho_dot]``，形状 ``(6,)``
采样时刻         ``t``      计算流程的采样时刻（TU），形状 ``(n,)``
动力学替代轨道   ``X_rho``  DS 输出 rho 状态，形状 ``(n, 6)``
表征参数         ``param``  末段参数 ``[q1, p1, I2, theta2, I3, theta3]``
作用量角变量     ``elements`` ``[I1, theta1, I2, theta2, I3, theta3]``
基础频率         ``omega``  形状 ``(4,)``
中心流形频率     ``nu``     形状 ``(2,)``
作用量           ``I2``     形状 ``(n,)``，与 ``I3`` 并列
===============  =========  =====================================================

完整别名表见 ``_KEY_ALIASES``。``--list-keys`` 可先列出文件里实际存在的键。

比较方式：

- 动力学替代轨道组把 e2m2e 的稠密输出线性插值到 qiao 时刻，逐分量打印最大绝对
  差、RMS 差与最大相对差。
- 表征参数组先在 e2m2e 自己的动力学替代轨道上取同一时刻的状态，再经
  ``rho_to_param`` 换算，因此是从 rho 状态到表征参数的完整比较。qiao 侧若
  导出作用量角变量，先用仓库内的逆变换换回表征参数再比。角度分量
  ``theta2`` 与 ``theta3`` 按最短角差比较，不做 ``2 pi`` 折回的原始差会
  误导。两种输入来源的角定义不同。``elements`` 经 ``action_angle_to_canonical``
  与 ``cm_to_param`` 换回后已经是本仓库的 ``atan2(p, q)`` 约定，角差可以直接
  比较。qiao 自己的 ``param`` 按 ``atan2(q, p)`` 约定，脚本先把它换算为
  ``pi/2 - theta`` 再比较，并打印换算提示。
- 频率组把 qiao 的 ``omega`` 与 ``nu`` 对到 ``OrbitCharacterizationContext`` 的
  ``base_frequencies`` 与 ``central_frequencies``。
- 作用量组比较 ``I2`` 与 ``I3`` 的样本均值、最大绝对差与 RMS 差。

退出码只描述脚本自身是否运行完：0 表示诊断完成，2 表示参数、文件或运行环境
有问题。差异大小不影响退出码。
"""

from __future__ import annotations

import argparse
import os
import sys
import time
import unicodedata
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt

#: 键名别名表。每组按顺序取第一个存在的键，大小写不敏感。
_KEY_ALIASES: dict[str, tuple[str, ...]] = {
    "seed": ("x0", "X_rho0", "rho0", "X0"),
    "times": ("t", "tlist", "times", "t_nodes", "t_dense"),
    "rho": ("X_rho", "rho", "Xlist", "x_rho", "state_rho", "X_rho_nodes"),
    "param": ("param", "params", "X_param", "param_nodes"),
    "elements": ("elements", "action_angle", "X_elements", "X_action_angle"),
    "omega": ("omega", "omega_base", "base_frequencies", "frequencies"),
    "nu": ("nu", "central_frequencies"),
    "I2": ("I2", "I_2", "action2"),
    "I3": ("I3", "I_3", "action3"),
}

#: 分量式频率的键名。
_FREQUENCY_PARTS: dict[str, tuple[str, ...]] = {
    "omega": ("omega1", "omega2", "omega3", "omega4"),
    "nu": ("nu1", "nu2"),
}

#: 每组状态向量的分量名。
_STATE_NAMES: dict[str, tuple[str, ...]] = {
    "rho": ("rho_x", "rho_y", "rho_z", "rho_vx", "rho_vy", "rho_vz"),
    "param": ("q1", "p1", "I2", "theta2", "I3", "theta3"),
}

#: 表征参数中按角变量比较的分量下标。
_ANGLE_INDICES = frozenset({3, 5})

#: 相对差分母的绝对下限，避免 qiao 侧接近零时放大噪声。
_REL_FLOOR = 1e-12


# ---------------------------------------------------------------------------
# 输入读取
# ---------------------------------------------------------------------------


def _load_archive(path: Path) -> tuple[dict[str, Any], str]:
    """读取 ``.npz`` 或 MATLAB v5 ``.mat`` 为扁平键值字典。"""
    if path.suffix.lower() == ".npz":
        with np.load(path) as archive:
            return {key: archive[key] for key in archive.files}, "npz"

    from scipy.io import loadmat

    raw = loadmat(path, squeeze_me=True, struct_as_record=False)
    data: dict[str, Any] = {}
    for key, value in raw.items():
        if key.startswith("__"):
            continue
        fields = getattr(value, "_fieldnames", None)
        if fields:
            for name in fields:
                data.setdefault(name, getattr(value, name))
        else:
            data[key] = value
    return data, "mat"


def _lookup(data: dict[str, Any], group: str) -> tuple[str | None, Any]:
    """按别名表查找键，返回实际键名与值。"""
    lowered = {key.lower(): key for key in data}
    for candidate in _KEY_ALIASES[group]:
        if candidate in data:
            return candidate, data[candidate]
        actual = lowered.get(candidate.lower())
        if actual is not None:
            return actual, data[actual]
    return None, None


def _lookup_any(data: dict[str, Any], names: tuple[str, ...]) -> Any:
    """按候选名查找单个值，大小写不敏感。"""
    lowered = {key.lower(): key for key in data}
    for name in names:
        actual = lowered.get(name.lower())
        if actual is not None:
            return data[actual]
    return None


def _as_float_array(value: Any) -> npt.NDArray[np.floating]:
    """把标量、列表或数组统一成 1 维浮点数组。"""
    array = np.asarray(value, dtype=float)
    return np.ravel(array)


def _as_frequency_array(value: Any) -> npt.NDArray[np.floating]:
    """频率数组，复值取实部。"""
    array = np.asarray(value)
    if np.iscomplexobj(array):
        print("  复数频率取实部比较。")
        array = array.real
    return np.ravel(np.asarray(array, dtype=float))


def _as_states(value: Any, n_components: int = 6) -> npt.NDArray[np.floating]:
    """把状态表统一成 ``(n, n_components)`` 形状，兼容行主与列主排列。"""
    array = np.asarray(value, dtype=float)
    if array.ndim == 1:
        if array.size % n_components != 0:
            raise ValueError(f"状态数组长度 {array.size} 不是 {n_components} 的整数倍")
        return array.reshape(-1, n_components)
    if array.ndim == 2:
        if array.shape[1] == n_components:
            return array
        if array.shape[0] == n_components:
            return array.T
        raise ValueError(f"状态数组形状 {array.shape} 无法按 {n_components} 分量理解")
    raise ValueError(f"状态数组维数 {array.ndim} 不支持")


def _times_from(data: dict[str, Any], n_samples: int) -> npt.NDArray[np.floating] | None:
    """读取采样时刻。缺失时仅单点状态可按 ``t=0`` 处理。"""
    key, value = _lookup(data, "times")
    if key is not None:
        times = _as_float_array(value)
        if times.size != n_samples:
            raise ValueError(f"时刻键 {key} 长度 {times.size} 与状态数 {n_samples} 不一致")
        return times
    if n_samples == 1:
        return np.zeros(1, dtype=float)
    return None


def _action_angle_to_param(
    elements: npt.NDArray[np.floating],
) -> tuple[npt.NDArray[np.floating], int, str]:
    """作用量角变量 ``(I1, theta1, I2, theta2, I3, theta3)`` 换成表征参数。

    零中心作用量的行没有唯一极角，无法逆变换，填 NaN 并计数。返回转换后
    的表征参数、失败行数与首条失败信息。
    """
    from e2m2e.algorithm.orbit_characterization.coord_trans import (
        action_angle_to_canonical,
        cm_to_param,
    )

    rows: list[npt.NDArray[np.floating]] = []
    failures = 0
    first_error = ""
    for row in elements:
        try:
            rows.append(cm_to_param(action_angle_to_canonical(row)))
        except Exception as exc:
            failures += 1
            if not first_error:
                first_error = f"{type(exc).__name__}: {exc}"
            rows.append(np.full(6, np.nan))
    return np.vstack(rows), failures, first_error


# ---------------------------------------------------------------------------
# 差异统计与输出
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class _Stats:
    """单个分量的逐点差异统计。"""

    n: int
    max_abs: float
    rms: float
    max_rel: float
    t_worst: float
    ref_worst: float
    ours_worst: float
    nonfinite: int


def _wrap_angle(delta: npt.NDArray[np.floating]) -> npt.NDArray[np.floating]:
    """把角差折到 ``(-pi, pi]``。"""
    return (delta + np.pi) % (2.0 * np.pi) - np.pi


def _diff_stats(
    ref: npt.NDArray[np.floating],
    ours: npt.NDArray[np.floating],
    times: npt.NDArray[np.floating],
    *,
    wrapped: bool = False,
) -> _Stats:
    """计算逐点差异统计，只统计两侧都有限的点。"""
    delta = ours - ref
    if wrapped:
        delta = _wrap_angle(delta)
    finite = np.isfinite(ref) & np.isfinite(ours)
    n_finite = int(np.count_nonzero(finite))
    nonfinite = int(ref.size - n_finite)
    if n_finite == 0:
        nan = float("nan")
        return _Stats(0, nan, nan, nan, nan, nan, nan, nonfinite)

    delta_f = delta[finite]
    ref_f = ref[finite]
    ours_f = ours[finite]
    abs_f = np.abs(delta_f)
    worst = int(np.argmax(abs_f))
    index = int(np.flatnonzero(finite)[worst])
    denominator = np.maximum(np.abs(ref_f), _REL_FLOOR)
    return _Stats(
        n=n_finite,
        max_abs=float(abs_f[worst]),
        rms=float(np.sqrt(np.mean(delta_f**2))),
        max_rel=float(np.max(abs_f / denominator)),
        t_worst=float(times[index]),
        ref_worst=float(ref_f[worst]),
        ours_worst=float(ours_f[worst]),
        nonfinite=nonfinite,
    )


def _fmt(value: float) -> str:
    """统一数值格式。"""
    return "nan" if not np.isfinite(value) else f"{value:.6e}"


def _display_width(text: str) -> int:
    """按终端显示宽度计中文与全角字符。"""
    return sum(2 if unicodedata.east_asian_width(char) in "WF" else 1 for char in text)


def _print_table(headers: tuple[str, ...], rows: list[tuple[str, ...]]) -> None:
    """打印定宽文本表。"""
    widths = []
    for index, header in enumerate(headers):
        width = _display_width(header)
        for row in rows:
            width = max(width, _display_width(row[index]))
        widths.append(width)

    def line(cells: tuple[str, ...]) -> str:
        return "  ".join(
            cell + " " * (width - _display_width(cell))
            for cell, width in zip(cells, widths, strict=True)
        )

    print(line(headers))
    print("  ".join("-" * width for width in widths))
    for row in rows:
        print(line(row))


def _print_state_table(
    title: str,
    component_names: tuple[str, ...],
    ref: npt.NDArray[np.floating] | None,
    ours: npt.NDArray[np.floating] | None,
    times: npt.NDArray[np.floating] | None,
    *,
    angle_indices: frozenset[int] = frozenset(),
) -> None:
    """打印一个状态组的差异表。"""
    if ref is None or ours is None or times is None:
        print(f"[{title}] 跳过：qiao 侧或 e2m2e 侧缺少对应状态或采样时刻。")
        return
    print(f"[{title}]")
    rows: list[tuple[str, ...]] = []
    nonfinite = 0
    for index, name in enumerate(component_names):
        stats = _diff_stats(ref[:, index], ours[:, index], times, wrapped=index in angle_indices)
        nonfinite += stats.nonfinite
        rows.append(
            (
                name,
                str(stats.n),
                _fmt(stats.max_abs),
                _fmt(stats.rms),
                _fmt(stats.max_rel),
                _fmt(stats.t_worst),
                _fmt(stats.ref_worst),
                _fmt(stats.ours_worst),
            )
        )
    _print_table(
        ("分量", "点数", "最大绝对差", "RMS 差", "最大相对差", "最差点 t", "qiao", "e2m2e"),
        rows,
    )
    if nonfinite:
        print(f"  非有限值 {nonfinite} 个，未计入统计。")
    print()


# ---------------------------------------------------------------------------
# 计算流程与比较
# ---------------------------------------------------------------------------


def _parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="qiao 地月空间轨道表征计算流程的数值比对离线诊断，只打印差异，不判定。",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("export", type=Path, help="qiao 导出的 .mat 或 .npz 文件")
    parser.add_argument("--list-keys", action="store_true", help="只列出导出文件的键与形状后退出")
    parser.add_argument(
        "--seed",
        nargs=6,
        type=float,
        metavar=("X", "Y", "Z", "VX", "VY", "VZ"),
        help="覆盖导出文件中的初始 rho 状态",
    )
    parser.add_argument("--libration-point", default="L1", help="平动点，L1 至 L5，默认 L1")
    parser.add_argument("--epoch", type=float, default=2451545.0, help="参考历元儒略日，默认 J2000")
    parser.add_argument("--order", type=int, default=4, help="展开阶数，默认 4")
    parser.add_argument(
        "--mu", type=float, default=None, help="覆盖质量比，默认取地月空间轨道表征常量"
    )
    parser.add_argument("--force-cr3bp", action="store_true", help="显式走纯 CR3BP，不探星历")
    parser.add_argument(
        "--qf-method",
        choices=("matrix", "lie_algebra", "constant"),
        default=None,
        help="quasi-Floquet 方法，默认星历路径 matrix，纯 CR3BP 路径 constant",
    )
    parser.add_argument("--center-max-order", type=int, default=10, help="中心流形截断阶，默认 10")
    parser.add_argument(
        "--center-steps",
        default="invariant,center",
        help="中心流形步骤序列，逗号分隔，默认 invariant,center",
    )
    parser.add_argument("--t-total", type=float, default=None, help="动力学替代总窗口 TU")
    parser.add_argument("--node-step", type=float, default=None, help="动力学替代节点间距 TU")
    parser.add_argument("--dense-step", type=float, default=None, help="动力学替代稠密采样间距 TU")
    parser.add_argument("--max-iter", type=int, default=None, help="动力学替代 Newton 最大轮数")
    parser.add_argument("--tolerance", type=float, default=None, help="动力学替代段间残差容差")
    parser.add_argument("--prefer", choices=("fft", "naff"), default=None, help="频率分析后端")
    parser.add_argument(
        "--qf-segment", type=float, default=None, help="quasi-Floquet 分段重投影段长 TU"
    )
    parser.add_argument("--stride", type=int, default=1, help="qiao 采样点抽稀步长，默认 1")
    parser.add_argument(
        "--kernel-dir",
        default=os.environ.get("SPICE_KERNEL_DIR", "kernels"),
        help="SPICE 内核目录，默认取 SPICE_KERNEL_DIR 或 kernels/",
    )
    parser.add_argument(
        "--ephemeris",
        default=None,
        help="所用星历，如 DE421 或 DE440，默认按内核优先级自动选择",
    )
    return parser.parse_args(argv)


def _print_keys(data: dict[str, Any]) -> None:
    print("导出文件中的键：")
    for key in sorted(data):
        value = np.asarray(data[key])
        print(f"  {key}: shape={value.shape} dtype={value.dtype}")


def _load_kernels(kernel_dir: Path, preferred: str | None) -> tuple[str, str]:
    """加载一个星历内核，返回文件路径与 GM 基准。

    只加载 ``find_ephemeris_kernel`` 选中的那一个内核，闰秒内核由
    ``load_kernel`` 按内核同目录自动加载。多个星历内核同时加载时，实际生效
    的星历取决于文件名排序。
    """
    from e2m2e.data.kernels.manager import SPICEManager

    spice = SPICEManager()
    path = spice.find_ephemeris_kernel(str(kernel_dir), preferred=preferred)
    spice.load_kernel(path)
    return path, spice.ephemeris_datum


def _interpolate(
    source_times: npt.NDArray[np.floating],
    source_values: npt.NDArray[np.floating],
    target_times: npt.NDArray[np.floating],
) -> npt.NDArray[np.floating]:
    """逐分量线性插值。"""
    rows = [
        np.interp(target_times, source_times, source_values[:, index])
        for index in range(source_values.shape[1])
    ]
    return np.column_stack(rows)


def _overlap_mask(
    times: npt.NDArray[np.floating], tlist: npt.NDArray[np.floating]
) -> npt.NDArray[np.bool_]:
    finite = np.isfinite(times)
    inside = (times >= float(tlist[0])) & (times <= float(tlist[-1]))
    return finite & inside


def _ours_params(
    transformer: Any,
    source_times: npt.NDArray[np.floating],
    source_rho: npt.NDArray[np.floating],
    times: npt.NDArray[np.floating],
) -> tuple[npt.NDArray[np.floating], int]:
    """在 e2m2e 动力学替代轨道上取状态，并完成从 rho 到 param 的完整换算。

    失败点填 NaN，保持与时刻数组逐点对齐。
    """
    rows: list[npt.NDArray[np.floating]] = []
    failures = 0
    values = _interpolate(source_times, source_rho, times)
    for row, moment in zip(values, times, strict=True):
        try:
            rows.append(np.asarray(transformer.rho_to_param(row, float(moment)), dtype=float))
        except Exception as exc:
            failures += 1
            if failures == 1:
                print(f"  rho_to_param 首例失败：{type(exc).__name__}: {exc}")
            rows.append(np.full(6, np.nan))
    if not rows:
        return np.empty((0, 6)), failures
    return np.vstack(rows), failures


def _print_frequencies(
    data: dict[str, Any],
    ours_base: npt.NDArray[np.floating],
    ours_central: npt.NDArray[np.floating],
) -> None:
    """打印频率对照表。"""
    print("[频率]")
    rows: list[tuple[str, ...]] = []

    def add_row(label: str, ref: float, ours: float) -> None:
        diff = ours - ref
        denominator = max(abs(ref), _REL_FLOOR)
        rows.append((label, _fmt(ref), _fmt(ours), _fmt(diff), _fmt(abs(diff) / denominator)))

    def add_group(
        group: str,
        ours: npt.NDArray[np.floating],
        label: str,
    ) -> None:
        key, value = _lookup(data, group)
        try:
            values = _as_frequency_array(value) if key is not None else None
        except (TypeError, ValueError) as exc:
            print(f"  键 {key} 无法解析为频率：{exc}")
            return
        if values is None:
            parts = _FREQUENCY_PARTS[group]
            collected = []
            for name in parts:
                part = _lookup_any(data, (name,))
                if part is None:
                    collected.append(None)
                    continue
                try:
                    collected.append(float(_as_frequency_array(part)[0]))
                except (TypeError, ValueError, IndexError):
                    collected.append(None)
            if all(item is None for item in collected):
                return
            for index, item in enumerate(collected):
                if index >= ours.size:
                    break
                if item is not None:
                    add_row(f"{label}_{index + 1}", item, float(ours[index]))
            return
        for index, item in enumerate(values[: ours.size]):
            add_row(f"{label}_{index + 1}", float(item), float(ours[index]))
        if values.size != ours.size:
            print(f"  键 {key} 长度 {values.size}，本侧 {label} 频率 {ours.size}，只比前若干项。")

    add_group("omega", ours_base, "omega")
    add_group("nu", ours_central, "nu")

    if rows:
        _print_table(("频率", "qiao", "e2m2e", "绝对差", "相对差"), rows)
    else:
        print("  跳过：导出文件没有可识别的频率键。")
    print()


def _print_actions(
    qiao_actions: dict[str, npt.NDArray[np.floating]],
    ref_param: npt.NDArray[np.floating] | None,
    ours_param: npt.NDArray[np.floating] | None,
    times: npt.NDArray[np.floating] | None,
    transformer: Any,
    source_times: npt.NDArray[np.floating],
    source_rho: npt.NDArray[np.floating],
) -> None:
    """打印作用量对照表。"""
    print("[作用量]")
    ref_map: dict[str, npt.NDArray[np.floating]] = {}
    if ref_param is not None:
        ref_map["I2"] = ref_param[:, 2]
        ref_map["I3"] = ref_param[:, 4]
    ref_map.update(qiao_actions)

    ours_map: dict[str, npt.NDArray[np.floating]] = {}
    if ours_param is not None:
        ours_map["I2"] = ours_param[:, 2]
        ours_map["I3"] = ours_param[:, 4]
    elif times is not None and transformer is not None:
        derived, failures = _ours_params(transformer, source_times, source_rho, times)
        if failures:
            print(f"  作用量重算有 {failures} 个点失败，未计入。")
        if derived.size:
            ours_map["I2"] = derived[:, 2]
            ours_map["I3"] = derived[:, 4]

    rows: list[tuple[str, ...]] = []
    for name in ("I2", "I3"):
        ref = ref_map.get(name)
        ours = ours_map.get(name)
        if ref is None or ours is None:
            continue
        size = min(ref.size, ours.size)
        ref_s = ref[:size]
        ours_s = ours[:size]
        finite = np.isfinite(ref_s) & np.isfinite(ours_s)
        if not np.any(finite):
            continue
        delta = ours_s[finite] - ref_s[finite]
        rows.append(
            (
                name,
                str(int(np.count_nonzero(finite))),
                _fmt(float(np.mean(ref_s[finite]))),
                _fmt(float(np.mean(ours_s[finite]))),
                _fmt(float(np.mean(delta))),
                _fmt(float(np.max(np.abs(delta)))),
                _fmt(float(np.sqrt(np.mean(delta**2)))),
            )
        )
    if rows:
        _print_table(
            ("作用量", "点数", "qiao 均值", "e2m2e 均值", "均值差", "最大绝对差", "RMS 差"),
            rows,
        )
    else:
        print("  跳过：导出文件没有可识别的作用量键。")
    print()


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.stride < 1:
        print("--stride 必须为正整数。")
        return 2
    if not args.export.is_file():
        print(f"导出文件不存在：{args.export}")
        return 2

    try:
        data, archive_format = _load_archive(args.export)
    except ImportError:
        print("读取 .mat 需要 scipy，请先在项目环境中安装依赖。")
        return 2
    except NotImplementedError:
        print("该 .mat 为 MATLAB v7.3 格式，scipy 无法读取，请在 qiao 侧另存为 v7 或导出 .npz。")
        return 2
    except Exception as exc:
        print(f"读取导出文件失败：{type(exc).__name__}: {exc}")
        return 2

    print("qiao 地月空间轨道表征数值比对（离线诊断，只打印，不作验收判定）")
    print(f"qiao 导出：{args.export}（格式 {archive_format}，键 {len(data)} 个）")
    if args.list_keys:
        _print_keys(data)
        return 0

    seed_key, seed_value = _lookup(data, "seed")
    try:
        qiao_seed = _as_float_array(seed_value) if seed_key is not None else None
    except (TypeError, ValueError) as exc:
        print(f"键 {seed_key} 的初值无法解析：{exc}")
        return 2
    if qiao_seed is not None and qiao_seed.size != 6:
        print(f"键 {seed_key} 的初值长度 {qiao_seed.size}，应为 6。")
        return 2
    if args.seed is not None:
        seed = np.asarray(args.seed, dtype=float)
        if qiao_seed is not None:
            print(f"初值：使用命令行 --seed，导出文件键 {seed_key} 仅作对照。")
        else:
            print("初值：使用命令行 --seed。")
    elif qiao_seed is not None:
        seed = qiao_seed
        print(f"初值：使用导出文件键 {seed_key}。")
    else:
        print("导出文件没有初值键，请用 --seed 提供 6 个分量。")
        return 2

    try:
        (
            qiao_rho,
            qiao_param,
            qiao_actions,
            sample_count,
        ) = _load_qiao_samples(data)
        qiao_times = _times_from(data, sample_count) if sample_count else None
        if sample_count and qiao_times is None:
            print("导出文件缺少采样时刻键，状态组跳过，只比较频率与初值。")
        if qiao_times is not None:
            order = np.argsort(qiao_times)
            qiao_times = qiao_times[order]
            qiao_rho = qiao_rho[order] if qiao_rho is not None else None
            qiao_param = qiao_param[order] if qiao_param is not None else None
            qiao_actions = {name: value[order] for name, value in qiao_actions.items()}
    except (TypeError, ValueError) as exc:
        print(f"导出文件字段不合法：{exc}")
        return 2

    if qiao_times is not None and args.stride > 1:
        qiao_times = qiao_times[:: args.stride]
        qiao_rho = qiao_rho[:: args.stride] if qiao_rho is not None else None
        qiao_param = qiao_param[:: args.stride] if qiao_param is not None else None
        qiao_actions = {name: value[:: args.stride] for name, value in qiao_actions.items()}

    from e2m2e.algorithm.dynamics import CR3BPSystem
    from e2m2e.algorithm.orbit_characterization import (
        OrbitCharacterizationContext,
        OrbitCharacterizationPipeline,
    )
    from e2m2e.algorithm.orbit_characterization.constants import MU

    kernel_path = ""
    kernel_datum = ""
    if not args.force_cr3bp:
        try:
            kernel_path, kernel_datum = _load_kernels(Path(args.kernel_dir), args.ephemeris)
        except Exception as exc:
            print(
                f"SPICE 内核加载失败：{exc}。"
                "先用 make setup 准备 kernels/，或显式加 --force-cr3bp 核对纯 CR3BP 情形。"
            )
            return 2

    qf_method = args.qf_method
    if qf_method is None:
        qf_method = "constant" if args.force_cr3bp else "matrix"
    center_steps = tuple(step.strip() for step in args.center_steps.split(",") if step.strip())
    dynamical_overrides: dict[str, object] = {}
    for name in ("t_total", "node_step", "dense_step", "max_iter", "tolerance", "prefer"):
        value = getattr(args, name)
        if value is not None:
            dynamical_overrides[name] = value

    mu = float(args.mu) if args.mu is not None else MU
    try:
        system = CR3BPSystem(mu=mu, primary="Earth", secondary="Moon")._with_default_scales()
        context = OrbitCharacterizationContext(
            system=system,
            libration_point=args.libration_point,
            epoch=args.epoch,
            order=args.order,
            force_cr3bp=args.force_cr3bp,
        )
    except (TypeError, ValueError) as exc:
        print(f"上下文参数不合法：{exc}")
        return 2

    print(
        f"上下文：{context.libration_point.name}, epoch={context.epoch:.1f}, "
        f"order={context.order}, mu={context.mu:.12e}"
    )
    print(
        f"计算流程：qf={qf_method}, center_order={args.center_max_order}, "
        f"steps={','.join(center_steps)}, "
        f"dynamical_overrides={dynamical_overrides or '默认'}"
    )
    if args.force_cr3bp:
        print("运行环境：纯 CR3BP")
    else:
        print(f"运行环境：SPICE 内核 {Path(kernel_path).name}（GM 基准 {kernel_datum}）")

    pipeline = OrbitCharacterizationPipeline(
        context=context,
        quasi_floquet_method=qf_method,
        center_max_order=args.center_max_order,
        center_steps=center_steps,
        dynamical_kwargs=dynamical_overrides,
        qf_segment=args.qf_segment,
    )
    started = time.perf_counter()
    try:
        result = pipeline.reduce(seed)
    except Exception as exc:
        print(f"e2m2e 计算流程抛出异常：{type(exc).__name__}: {exc}")
        return 2
    elapsed = time.perf_counter() - started
    print(
        f"e2m2e 状态：{result.status.value}（DS 段间残差 {_fmt(result.substitute_residual)}，"
        f"用时 {elapsed:.2f} s）"
    )
    if result.message:
        print(f"消息：{result.message}")
    print()

    if qiao_seed is not None:
        _print_state_table(
            "初值 rho",
            _STATE_NAMES["rho"],
            qiao_seed.reshape(1, 6),
            seed.reshape(1, 6),
            np.zeros(1),
        )

    ds_result = result.ds_result
    transformer = result.catalog_transformer
    if ds_result is None:
        print("e2m2e 动力学替代未完成，状态组跳过。")
        print()
        _print_frequencies(data, context.base_frequencies, np.asarray(context.central_frequencies))
        print("提示：本脚本是手工诊断入口，不承担回归或验收职责（ADR 0066）。")
        return 0

    tlist = np.asarray(ds_result.tlist, dtype=float)
    source_rho = np.asarray(ds_result.Xlist, dtype=float)

    if qiao_times is not None:
        mask = _overlap_mask(qiao_times, tlist)
        dropped = int(np.count_nonzero(~mask))
        if dropped:
            print(f"采样时刻有 {dropped} 个落在 e2m2e 输出区间之外或非有限，未参与比较。")
        times = qiao_times[mask]
        ref_rho = qiao_rho[mask] if qiao_rho is not None else None
        ref_param = qiao_param[mask] if qiao_param is not None else None
        ref_actions = {name: value[mask] for name, value in qiao_actions.items()}
    else:
        times = None
        ref_rho = None
        ref_param = None
        ref_actions = {}

    ours_rho = None
    if ref_rho is not None and times is not None:
        ours_rho = _interpolate(tlist, source_rho, times)
    _print_state_table("动力学替代轨道 rho", _STATE_NAMES["rho"], ref_rho, ours_rho, times)

    ours_param = None
    if ref_param is not None and times is not None and transformer is not None:
        ours_param, failures = _ours_params(transformer, tlist, source_rho, times)
        if failures:
            print(f"rho_to_param 有 {failures} 个点失败，对应行按非有限值跳过。")
    _print_state_table(
        "表征参数",
        _STATE_NAMES["param"],
        ref_param,
        ours_param,
        times,
        angle_indices=_ANGLE_INDICES,
    )

    _print_actions(
        ref_actions,
        ref_param,
        ours_param,
        times,
        transformer,
        tlist,
        source_rho,
    )
    _print_frequencies(data, context.base_frequencies, np.asarray(context.central_frequencies))

    print("提示：本脚本是手工诊断入口，不承担回归或验收职责（ADR 0066）。")
    return 0


def _load_qiao_samples(
    data: dict[str, Any],
) -> tuple[
    npt.NDArray[np.floating] | None,
    npt.NDArray[np.floating] | None,
    dict[str, npt.NDArray[np.floating]],
    int,
]:
    """读取计算流程的状态与作用量，统一样本数。

    同时存在 ``param`` 与作用量角变量时按 ``param`` 比较。作用量角变量先
    经仓库内逆变换换成表征参数。
    """
    rho_key, rho_value = _lookup(data, "rho")
    param_key, param_value = _lookup(data, "param")
    elements_key, elements_value = _lookup(data, "elements")
    qiao_rho = _as_states(rho_value) if rho_key is not None else None
    qiao_param = _as_states(param_value) if param_key is not None else None
    if qiao_param is not None and elements_key is not None:
        print("导出文件同时有 param 与 elements，按 param 比较。")
        elements_key = None
    if qiao_param is None and elements_key is not None:
        qiao_param, failures, first_error = _action_angle_to_param(_as_states(elements_value))
        if failures:
            print(
                f"作用量角变量有 {failures} 行无法逆变换，对应行按非有限值跳过。首例：{first_error}"
            )
    if qiao_param is not None and param_key is not None:
        # qiao 的 param 用 atan2(q, p)，本仓库用 atan2(p, q)，二者互为
        # pi/2 - theta。不换算会让角差列反映定义差而不是模型差。
        qiao_param[:, 3] = np.pi / 2.0 - qiao_param[:, 3]
        qiao_param[:, 5] = np.pi / 2.0 - qiao_param[:, 5]
        print(f"qiao param 的 theta2 与 theta3 已按 atan2(p, q) 约定换算（键 {param_key}）。")

    actions: dict[str, npt.NDArray[np.floating]] = {}
    for name in ("I2", "I3"):
        key, value = _lookup(data, name)
        if key is not None:
            actions[name] = _as_float_array(value)

    sample_count = next(
        (array.shape[0] for array in (qiao_rho, qiao_param) if array is not None),
        next((value.size for value in actions.values()), 0),
    )
    for name, array in (("rho", qiao_rho), ("param", qiao_param)):
        if array is not None and array.shape[0] != sample_count:
            raise ValueError(
                f"键组 {name} 的样本数 {array.shape[0]} 与计算流程的样本数 {sample_count} 不一致"
            )
    for name, value in actions.items():
        if value.size != sample_count:
            raise ValueError(
                f"键组 {name} 的样本数 {value.size} 与计算流程的样本数 {sample_count} 不一致"
            )
    return qiao_rho, qiao_param, actions, sample_count


if __name__ == "__main__":
    sys.exit(main())
