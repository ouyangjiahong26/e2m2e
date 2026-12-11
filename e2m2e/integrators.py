"""Rust 积分器扩展的公共 Python 适配层。"""
# ruff: noqa: F821, F822

from __future__ import annotations

import importlib
from collections.abc import Callable
from typing import TYPE_CHECKING, Any

import numpy as np
import numpy.typing as npt

from e2m2e.spice_ext import _check_rust_abi, _ensure_symbols
from e2m2e.status import ConvergenceState, FailureCause, ResultStatus

# 模块内直接调用的动态符号在这里声明。其余公共名字由模块级
# ``__getattr__`` 交给类型检查器当作 ``Any``。
if TYPE_CHECKING:
    MultistepMethod: Any
    RkMethod: Any
    _cowell_step: Any
    _multistep_step: Any
    _rk_step: Any
    solve_ivp_events_kernel_py: Any
    solve_ivp_events_py: Any

# 扩展符号的单一来源。新增一个 Rust 符号时只在这里加一行：装载循环、
# 公共面与模块属性都从本表派生。表内名字即模块全局名，以 ``_`` 开头的
# 条目是私有别名，装载时去掉前缀去查扩展属性（``_rk_step`` 遮蔽扩展的
# ``rk_step``，供同名 Python 包装器调用）。
_EXTENSION_SYMBOLS: tuple[str, ...] = (
    "AdsLeaf",
    "AdsResult",
    "CompiledDa",
    "Da",
    "CowellResult",
    "MultistepMethod",
    "MultistepResult",
    "RkMethod",
    "LowEnergyPatchCandidate",
    "TransferPointResult",
    "_cowell_step",
    "_multistep_step",
    "_rk_step",
    "augmented_eom_7d_py",
    "batch_body_states_py",
    "batch_et_to_utc_py",
    "batch_j2000_to_synodic_py",
    "batch_synodic_to_j2000_py",
    "build_cr3bp_hamiltonian_py",
    "center_manifold_reduce_py",
    "check_collision_py",
    "cm_to_qf_py",
    "collinear_center_modes_py",
    "compute_distance_series_py",
    "compute_min_distance_py",
    "da_ads_split",
    "da_init_py",
    "da_initialized_py",
    "da_set_truncation_order_py",
    "da_truncation_order_py",
    "da_vector_invert_py",
    "differential_correction_cr3bp_py",
    "generate_cr3bp_family_py",
    "generate_cr3bp_family_windows_py",
    "detect_intersection_py",
    "detect_local_minimum_py",
    "disable_ephem_cache",
    "ecom_acceleration",
    "enable_ephem_cache",
    "evaluate_geocentric_fate_da_at_py",
    "evaluate_geocentric_fate_da_py",
    "geocentric_fate_criteria_py",
    "hello_integrators",
    "indirect_term_acceleration",
    "keys_by_order_py",
    "lambert_batch_py",
    "lambert_izzo_py",
    "low_energy_patch_py",
    "lowthrust_collocation_defects_py",
    "lowthrust_discrete_collocation_defects_py",
    "lowthrust_shooting_evaluate_py",
    "lowthrust_variable_time_collocation_defects_py",
    "lissajous_bounded_trajectory_py",
    "manifold_propagate_py",
    "manifold_seeds_py",
    "multiple_shooting_correct_py",
    "nrlmsise00_density_py",
    "nsga2_environmental_selection_py",
    "nsga2_sort_py",
    "nsga2_tournament_selection_py",
    "nsga2_variation_py",
    "orbit_family_metric_py",
    "pal_f_df_tangent_py",
    "pal_newton_step_py",
    "planar_full_period_pal_py",
    "pole_tide",
    "poly_poisson_py",
    "poly_simplify_py",
    "polylist_simplify_py",
    "porkchop_grid_py",
    "porkchop_grid_states_py",
    "project_hamiltonian_qf_py",
    "qf_to_cm_py",
    "qlaw_propagate_py",
    "qlaw_segment_direction_py",
    "trim_degree_py",
    "propagate_bcr4bp_py",
    "propagate_bcr4bp_stm_py",
    "propagate_compiled",
    "propagate_compiled_ias15_py",
    "propagate_compiled_lowthrust",
    "propagate_compiled_lowthrust_sensitivity",
    "propagate_compiled_stm_py",
    "propagate_cr3bp_py",
    "propagate_cr3bp_da_py",
    "propagate_cr3bp_stm_py",
    "propagate_cr3bp_indirect_py",
    "propagate_indirect_py",
    "propagate_cr3bp_megno_py",
    "propagate_bcr4bp_megno_py",
    "propagate_geocentric_fate_da_py",
    "propagate_geocentric_fate_da_with_initial_py",
    "propagate_geocentric_fate_map_py",
    "propagate_kepler_py",
    "propagate_segments_py",
    "propagate_with_state_py",
    "propagate_with_stm_py",
    "segmented_shooting_correct_py",
    "solid_tide_step1",
    "solid_tide_step2",
    "solve_ivp_events_py",
    "solve_ivp_events_kernel_py",
    "solve_ivp_py",
    "solve_hjb_py",
    "solve_planar_lowthrust_hjb_py",
    "spatial_full_period_pal_py",
    "spice_furnsh",
    "spice_pxform",
    "spice_spkezr",
    "spice_unload",
    "spherical_harmonic_accel",
    "srp_acceleration",
    "third_body_acceleration",
    "transfer_grid_search_py",
    "transfer_grid_search_serial_py",
    "wsb_search_py",
)

# 只在算法层按属性读取的原始符号，不进公共面。算法层用这些扩展原函数做
# 薄封装，门面保留名字是为了扩展缺失时调用方得到 None 而不是 AttributeError。
_RAW_ONLY_SYMBOLS = frozenset(
    {
        "low_energy_patch_py",
        "propagate_cr3bp_indirect_py",
        "propagate_indirect_py",
        "wsb_search_py",
    }
)

try:
    _rust_extension: Any = importlib.import_module("e2m2e._integrators")
except ImportError:
    _rust_extension = None

# 扩展原函数另留一份可注入的引用：打靶工厂从它取值，测试可把某一项置 None
# 验证缺失分支。公开名字仍是模块属性。
_RAW_BINDINGS: dict[str, Any] = {}

for _name in _EXTENSION_SYMBOLS:
    _value = getattr(_rust_extension, _name.removeprefix("_"), None)
    globals()[_name] = _value
    _RAW_BINDINGS[_name] = _value
del _name, _value


class _ShootingResult:
    """将 Rust 打靶结果在边界处规范化为领域枚举。"""

    def __init__(self, raw: Any) -> None:
        self._raw = raw
        self.status = ConvergenceState(raw.status)
        self.cause = FailureCause(raw.cause)
        self.message = str(raw.message)
        ResultStatus(self.status, self.cause, self.message)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._raw, name)


# 打靶入口把扩展原函数包成规范化返回值。判空与报错文案统一走 spice_ext，
# 不再由每个包装器各自手写。
_NORMALIZED_BINDINGS: tuple[tuple[str, str, Callable[[Any], Any]], ...] = (
    (
        "differential_correction_cr3bp_py",
        "调用 Rust CR3BP 微分修正，并返回规范化字典。",
        dict,
    ),
    (
        "multiple_shooting_correct_py",
        "调用 Rust 多重打靶，并立即校验最终状态三元组。",
        _ShootingResult,
    ),
    (
        "planar_full_period_pal_py",
        "调用 Rust 平面全周期 PAL，并立即校验最终状态三元组。",
        _ShootingResult,
    ),
    (
        "spatial_full_period_pal_py",
        "调用 Rust 三维非对称全周期 PAL，并立即校验最终状态三元组。",
        _ShootingResult,
    ),
    (
        "segmented_shooting_correct_py",
        "调用 Rust 分段打靶，并立即校验最终状态三元组。",
        _ShootingResult,
    ),
)


def _require_extension_symbol(symbol: str, value: Any) -> None:
    """按扩展原函数判空。扩展缺失时复用 spice_ext 的 ABI 缓存与报错文案。"""
    _check_rust_abi()
    _ensure_symbols({symbol: value}, (symbol,))


def _normalized_binding(
    symbol: str, doc: str, transform: Callable[[Any], Any]
) -> Callable[..., Any]:
    """把扩展原函数包成返回规范化值的模块级可调用对象。"""

    def call(*args: Any, **kwargs: Any) -> Any:
        raw: Any = _RAW_BINDINGS.get(symbol)
        _require_extension_symbol(symbol, raw)
        return transform(raw(*args, **kwargs))

    call.__name__ = symbol
    call.__qualname__ = symbol
    call.__doc__ = doc
    return call


for _symbol, _doc, _transform in _NORMALIZED_BINDINGS:
    globals()[_symbol] = _normalized_binding(_symbol, _doc, _transform)
del _symbol, _doc, _transform


# ---- Python 与 Rust 之间的 ABI 版本校验：核心在共享内核叶 spice_ext（ADR 0039）----
# 门面与 data 层各有一个符号检查（检查各自模块的 globals），
# 共享 spice_ext._check_rust_abi 的进程级 ABI 缓存与 _ensure_symbols 的报错文案。


def require_rust_extension(*required_symbols: str) -> None:
    """确保 Rust 扩展可用且指定的模块级符号存在，否则抛 ``RustExtensionUnavailableError``。

    在使用 Rust 扩展符号的每个入口调用。扩展未构建、符号缺失或二进制 ABI
    与源码不一致时，抛带 ``make dev`` 指引的
    :class:`RustExtensionUnavailableError`，不允许静默降级到 Python/scipy。
    ``required_symbols`` 是 ``e2m2e.integrators`` 模块级
    符号名。扩展缺失时符号为 ``None``。

    Example:
        >>> require_rust_extension("propagate_compiled", "spice_furnsh")
    """
    _check_rust_abi()
    _ensure_symbols(globals(), required_symbols)


# 公共面是装载表里不带下划线的名字减去算法层原始符号，再加本模块定义的入口。
_PYTHON_EXPORTS: tuple[str, ...] = (
    "RustEomKernel",
    "cowell_step",
    "initialize_abm_history",
    "initialize_cowell_history",
    "multistep_step",
    "require_rust_extension",
    "rk_step",
    "solve_ivp_events",
)

__all__ = sorted(
    (
        *(
            name
            for name in _EXTENSION_SYMBOLS
            if not name.startswith("_") and name not in _RAW_ONLY_SYMBOLS
        ),
        *_PYTHON_EXPORTS,
    )
)


def __getattr__(name: str) -> Any:
    """模块级动态属性的统一处理（PEP 562）。

    扩展符号在导入时已写进模块命名空间，这里只让类型检查器把未声明的
    公共名字当作 ``Any``。真正不存在的名字仍然抛 ``AttributeError``。
    """
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


# 事件路径内核分派（issue #594）支持的动力学标识。与 Rust 侧
# ``build_event_kernel_rhs`` 的 match 分支保持一致（Rust 侧为权威校验）。
_EOM_KERNELS = (
    "cr3bp",
    "cr3bp-with-stm",
    "bcr4bp",
    "bcr4bp-with-stm",
)


class RustEomKernel:
    """Rust 内置 EOM 内核标识，替代 Python RHS 回调传入 :func:`solve_ivp_events`。

    携带动力学标识 ``kernel`` 与无量纲参数表 ``params``。积分器据此把每步
    RHS 求值留在 Rust 内（复用 ``e2m2e-forces`` 的 CR3BP/BCR4BP EOM/STM
    实现，issue #594），事件函数仍为 Python 回调。

    标识与所需参数：

    - ``"cr3bp"``：``{"mu": ...}``，6 维右端
    - ``"cr3bp-with-stm"``：``{"mu": ...}``，42 维增广右端（状态 + STM）
    - ``"bcr4bp"``：``{"mu", "mu_sun", "sun_distance", "sun_angular_rate",
      "sun_phase0"}``，6 维右端（显式含时）
    - ``"bcr4bp-with-stm"``：同 ``"bcr4bp"`` 参数，42 维增广右端

    Args:
        kernel: 动力学标识（上表之一，未知标识在构造时报错）。
        params: 参数表，值经 ``float()`` 强制转换。
    """

    __slots__ = ("kernel", "params")

    kernel: str
    params: dict[str, float]

    def __init__(self, kernel: str, params: dict[str, float]) -> None:
        if kernel not in _EOM_KERNELS:
            raise ValueError(
                f"unknown EOM kernel {kernel!r} (supported: {', '.join(_EOM_KERNELS)})"
            )
        object.__setattr__(self, "kernel", kernel)
        object.__setattr__(self, "params", {str(k): float(v) for k, v in params.items()})

    def __setattr__(self, name: str, value: Any) -> None:
        raise AttributeError("RustEomKernel is immutable")

    def __repr__(self) -> str:
        return f"RustEomKernel(kernel={self.kernel!r}, params={self.params!r})"


def rk_step(
    method: RkMethod,
    t: float,
    y: npt.ArrayLike,
    h: float,
    tol: float,
    f: Callable[[float, npt.NDArray[np.floating]], npt.NDArray[np.floating]],
    state_error_dim: int | None = None,
):
    """使用 Rust 积分器内核执行单个 Runge-Kutta 步。

    回调 ``f`` 接收 NumPy ndarray，并须返回同长度数组。返回的 ``StepResult``
    包含 ``y_new``、``error``、``h_next``。

    ``state_error_dim``：步长误差控制只统计前 N 维（``None`` 时统计全部）。
    STM 增广传播时传 6，让状态转移矩阵的 36 个分量不主导步长控制。
    """
    require_rust_extension("_rk_step", "RkMethod")
    y = np.asarray(y, dtype=float)

    def _adapt(t_i: float, y_i: list[float]) -> list[float]:
        y_arr = np.asarray(y_i, dtype=float)
        result = f(t_i, y_arr)
        return np.asarray(result, dtype=float).tolist()

    return _rk_step(method, t, y.tolist(), h, tol, _adapt, state_error_dim)


def multistep_step(
    method: MultistepMethod,
    t: float,
    y: npt.ArrayLike,
    h: float,
    tol: float,
    f: Callable[[float, npt.NDArray[np.floating]], npt.NDArray[np.floating]],
    history: list[npt.ArrayLike],
):
    """执行单个多步预测-校正步。

    ``history`` 须按从旧到新的顺序保存 ``method.steps()`` 个导数样本，每个样本
    与 ``y`` 等长，间隔均为 ``h``。回调 ``f`` 的签名与 :func:`rk_step` 相同。
    返回 ``MultistepResult``，其 ``history`` 是供下一步使用的滚动缓冲区。

    假定步长固定。改变 ``h`` 后须重新初始化 history（见
    :func:`initialize_abm_history`）。
    """
    require_rust_extension("_multistep_step", "MultistepMethod")
    y = np.asarray(y, dtype=float)

    def _adapt(t_i: float, y_i: list[float]) -> list[float]:
        y_arr = np.asarray(y_i, dtype=float)
        result = f(t_i, y_arr)
        return np.asarray(result, dtype=float).tolist()

    hist_lists = [np.asarray(hi, dtype=float).tolist() for hi in history]
    return _multistep_step(method, t, y.tolist(), h, tol, _adapt, hist_lists)


def initialize_abm_history(
    t0: float,
    y0: npt.ArrayLike,
    h: float,
    f: Callable[[float, npt.NDArray[np.floating]], npt.NDArray[np.floating]],
    n_stages: int = 3,
    tol: float = 1e-12,
) -> tuple[float, np.ndarray, list[list[float]]]:
    """以 ``n_stages`` 个 RK89 步启动 ABM history。

    ABM 方法使用 4 个导数样本。默认 ``n_stages=3`` 时返回
    ``(t0 + 3h, y(3h), [f_0, f_1, f_2, f_3])``，其中 history 可直接传给
    :func:`multistep_step`。
    """
    require_rust_extension("RkMethod")
    y = np.asarray(y0, dtype=float).copy()
    t = float(t0)
    history: list[list[float]] = [np.asarray(f(t, y), dtype=float).tolist()]
    for _ in range(n_stages):
        result = rk_step(RkMethod.RK89, t, y, h, tol, f)
        y = np.asarray(result.y_new, dtype=float)
        t += h
        history.append(np.asarray(f(t, y), dtype=float).tolist())
    return t, y, history


def cowell_step(
    t: float,
    h: float,
    tol: float,
    accel: Callable[[float, npt.NDArray[np.floating]], npt.NDArray[np.floating]],
    history: list[npt.ArrayLike],
):
    """对 ``x'' = a(t, x)`` 执行单个 Cowell（Störmer-Cowell）8 阶步。

    ``history`` = ``[x_{n-1}, x_n, a_{n-7}, ..., a_n]`` （10 个向量：2 个位置
    样本与 8 个加速度样本，按从旧到新排列）。``accel(t, x)`` 返回只依赖位置的
    加速度（引力、J2）。输出仅含位置，步长固定。

    返回的 ``CowellResult`` 包含 ``x_new``、``error``、``h_next``、``history``。
    """
    require_rust_extension("_cowell_step")
    hist_lists = [np.asarray(hi, dtype=float).tolist() for hi in history]

    def _adapt(t_i: float, x_i: list[float]) -> list[float]:
        x_arr = np.asarray(x_i, dtype=float)
        result = accel(t_i, x_arr)
        return np.asarray(result, dtype=float).tolist()

    return _cowell_step(t, h, tol, _adapt, hist_lists)


def initialize_cowell_history(
    t0: float,
    x0: npt.ArrayLike,
    v0: npt.ArrayLike,
    h: float,
    accel: Callable[[float, npt.NDArray[np.floating]], npt.NDArray[np.floating]],
    n_startup: int = 7,
    tol: float = 1e-12,
) -> tuple[float, np.ndarray, np.ndarray, list[list[float]]]:
    """以 ``n_startup`` 个 RK89 步启动 8 阶 Cowell history。

    返回 ``(t, x, v, history)``，其中
    ``history = [x_{n-1}, x_n, a_{n-7}, ..., a_n]`` （2 个位置与 8 个加速度，
    可直接传给 :func:`cowell_step`）。``n_startup`` 须不小于 7，以获得最近的
    8 个加速度样本。默认 ``n_startup=7`` 时状态推进至 ``t0 + 7h``。
    """
    require_rust_extension("RkMethod")
    if n_startup < 7:
        raise ValueError(
            f"8th-order Cowell needs n_startup >= 7 (8 acceleration samples), got {n_startup}"
        )
    x = np.asarray(x0, dtype=float).copy()
    v = np.asarray(v0, dtype=float).copy()
    t = float(t0)
    d = len(x)
    xs = [x.copy()]
    accels = [np.asarray(accel(t, x), dtype=float)]

    def _first_order(t_i: float, state: np.ndarray) -> np.ndarray:
        return np.concatenate([state[d:], np.asarray(accel(t_i, state[:d]), dtype=float)])

    for _ in range(n_startup):
        result = rk_step(RkMethod.RK89, t, np.concatenate([x, v]), h, tol, _first_order)
        y = np.asarray(result.y_new, dtype=float)
        x, v = y[:d], y[d:]
        t += h
        xs.append(x.copy())
        accels.append(np.asarray(accel(t, x), dtype=float))

    history = [xs[-2].tolist(), xs[-1].tolist()] + [a.tolist() for a in accels[-8:]]
    return t, x, v, history


def solve_ivp_events(
    t_span: tuple[float, float],
    y0: npt.ArrayLike,
    t_eval: npt.ArrayLike,
    rtol: float,
    atol: float,
    f: Callable[[float, npt.NDArray[np.floating]], npt.NDArray[np.floating]] | RustEomKernel,
    events: list[tuple[Callable[[float, npt.NDArray[np.floating]], float], bool, float]],
    method: RkMethod | None = None,
    max_step: float | None = None,
    max_steps: int | None = None,
    state_error_dim: int | None = None,
) -> dict[str, Any]:
    """带事件检测的 Rust solve_ivp 封装（scipy 事件语义）。

    事件检测在 Rust 积分内循环完成：每个接受步的端点评估事件函数，
    符号变化（经 direction 过滤）时在步内对线性插值态二分求精（无稠密输出）。

    Args:
        t_span: 积分区间 ``(t0, tf)``。
        y0: 初始状态向量。
        t_eval: 输出时间点数组。
        rtol: 相对容差。与 ``atol`` 一起进入每步误差判据：主解与嵌入解之差
            逐分量除以 ``atol + rtol * max(|y|, |y_new|)`` 后取均方根，不超过 1
            时接受该步，与 SciPy ``solve_ivp`` 的默认误差判据一致。
        atol: 绝对容差，见 ``rtol``。
        f: ODE 右端，两种形态二选一：Python 可调用对象
            ``f(t, y) -> dy/dt``（每步求值跨语言回调），或
            :class:`RustEomKernel` 内核标识（每步 RHS 求值留在 Rust 内，
            复用 ``e2m2e-forces`` 的 EOM/STM 内核，issue #594。事件函数
            仍为 Python 回调）。
        events: ``[(g, terminal, direction), ...]``，``g(t, y) -> float``，
            零点即事件面。``terminal=True`` 触发即停。``direction`` > 0 只记
            上行穿越（g 由负到正）、< 0 只记下行、0 双向。
        method: RK 方法，默认 PD78（DOP853）。RK89 的时间节点有 4/3，每一步在
            ``t + 4h/3`` 处求一次右端，落在区间终点的末步会在终点之外最多
            再求 h/3。右端只在积分区间内有效时（例如按轨道表插值的目标轨道）
            用 PD78。
        max_step: 最大步长。求精精度受步内线性插值误差（``~h^2/8·|y_ddot|``）限制，
            需要更紧的事件时刻时请设小 max_step。
        max_steps: 最大积分步数。
        state_error_dim: 步长误差控制只统计前 N 维（用于 STM 增广传播）。

    Returns:
        dict：``states``/``time`` （t_eval 前缀，terminal 截断时末点为求精后的
        事件点）、``t_events``/``y_events`` （逐事件的触发时刻与状态列表）、
        ``terminal_event`` （触发终止的事件索引或 None）、``n_steps``。
        步数耗尽与步长缩小仍返回前缀解。

    Raises:
        Exception: 右端回调抛出的异常原样抛出，不再返回截断到失败前的解。
            3.11 起异常附一条记录失败时刻的说明。
    """
    y0_arr = np.asarray(y0, dtype=float)

    def _adapt_event(
        g: Callable[[float, npt.NDArray[np.floating]], float],
    ) -> Callable[[float, list[float]], float]:
        def _g(t_i: float, y_i: list[float]) -> float:
            return float(g(t_i, np.asarray(y_i, dtype=float)))

        return _g

    event_specs = [
        (_adapt_event(g), terminal, float(direction)) for g, terminal, direction in events
    ]

    args = (
        (float(t_span[0]), float(t_span[1])),
        y0_arr.tolist(),
        [float(t) for t in np.asarray(t_eval, dtype=float).flat],
        float(rtol),
        float(atol),
    )
    if isinstance(f, RustEomKernel):
        # 内核分派：每步 RHS 求值留在 Rust 内（issue #594）。
        require_rust_extension("solve_ivp_events_kernel_py")
        return solve_ivp_events_kernel_py(
            *args,
            f.kernel,
            f.params,
            event_specs,
            method,
            max_step,
            max_steps,
            state_error_dim,
        )

    require_rust_extension("solve_ivp_events_py")

    def _adapt_rhs(t_i: float, y_i: list[float]) -> list[float]:
        return np.asarray(f(t_i, np.asarray(y_i, dtype=float)), dtype=float).tolist()

    return solve_ivp_events_py(
        *args,
        _adapt_rhs,
        event_specs,
        method,
        max_step,
        max_steps,
        state_error_dim,
    )
