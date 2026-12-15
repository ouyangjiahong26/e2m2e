"""函数式坐标变换链：``rho ↔ EM ↔ DS ↔ QF ↔ CM ↔ param``。

本子包把 qiao ``rho2param`` / ``param2rho`` 的完整变换链拆成 5 段函数式
接口（对应 qiao ``Subfunction/coord_trans/`` 各子模块），并在本
``__init__`` 里组合成全流程的 ``rho_to_param`` / ``param_to_rho``。

变换链（全部无量纲，qiao 归一化单位）依次经过 rho、EM、DS、QF、CM、param
六种坐标，相邻两种坐标之间各有一段变换：

- rho 与 EM 的相互换算 (:mod:`.rho_em`)：纯动量耦合 ``p = rho_dot - Cdot_dim^T·C·rho``。
- EM 与 DS 的相互换算 (:mod:`.em_ds`)：平移 ``W(t) = [A, B]`` （动力学替代）。
- DS 与 QF 的相互换算 (:mod:`.ds_qf`)：矩阵变换 ``X_QF = B(t)^-1·X_DS``。
- QF 与 CM 的相互换算 (:mod:`.qf_cm`)：高阶 Lie 级数（生成函数 ``W_series``）。
- CM 与 param 的相互换算 (:mod:`.cm_param`)：复坐标转极坐标（作用量-角变量）。

全流程链式函数 :func:`rho_to_param` / :func:`param_to_rho` 依赖三个预计算
结果句柄：

- :class:`~e2m2e.algorithm.orbit_characterization.dynamical_substitution.DynamicalSubstituteResult`
  提供 ``W_poly`` （DS 平移，``{pow: coef_array}``）。
- :class:`~e2m2e.algorithm.orbit_characterization.quasi_floquet.QuasiFloquetResult`
  提供 ``B_at(t)`` （QF 矩阵插值访问器）。
- :class:`~e2m2e.algorithm.orbit_characterization.center_manifold.CenterManifoldResult`
  提供 ``W_series`` （CM 高阶 Lie 级数，``{step: {order: {pow: coef_array}}}``）。

调用方负责把这三个结果聚合（:class:`~e2m2e.algorithm.orbit_characterization.catalog.LibrationCatalogData`
是现成的聚合器）。本模块只做纯函数，不在内部缓存。
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt

from .cm_param import (
    action_angle_to_canonical,
    canonical_to_action_angle,
    cm_to_param,
    param_to_cm,
    shortest_angle_error,
)
from .ds_qf import ds_to_qf, qf_to_ds
from .em_ds import _interp_W_at, ds_to_em, em_to_ds
from .qf_cm import cm_to_qf, qf_to_cm
from .rho_em import em_to_rho, rho_to_em

if TYPE_CHECKING:
    from ..center_manifold import CenterManifoldResult
    from ..context import OrbitCharacterizationContext
    from ..dynamical_substitution import DynamicalSubstituteResult
    from ..quasi_floquet import QuasiFloquetResult

__all__ = [
    # 全流程链
    "rho_to_param",
    "param_to_rho",
    # 叶子函数（供单段测试 / 高级用法）
    "rho_to_em",
    "em_to_rho",
    "em_to_ds",
    "ds_to_em",
    "ds_to_qf",
    "qf_to_ds",
    "qf_to_cm",
    "cm_to_qf",
    "cm_to_param",
    "param_to_cm",
    "canonical_to_action_angle",
    "action_angle_to_canonical",
    "shortest_angle_error",
]


# ---------------------------------------------------------------------------
# 内部：在时刻 t 聚合 W_series（跨 invariant/center 两步合并）
# ---------------------------------------------------------------------------


def _interp_W_series_at_t(
    cm_result: CenterManifoldResult,
    qf_result: QuasiFloquetResult,
    t: float,
) -> dict[int, dict[tuple[int, ...], complex]]:
    """把 ``CenterManifoldResult.W_series`` 在时刻 ``t`` 插值为标量系数。

    ``W_series`` 结构 ``{step: {order: {pow: coef_array}}}``。本函数把
    ``invariant`` / ``center`` 两步的 ``W`` 合并到统一的 ``{order: {pow:
    complex_scalar}}`` 表。两步的阶域一般不重叠（``invariant`` 处理双曲
    交叉项、``center`` 处理中心耦合），合并等价于 qiao 单 ``W_series``
    逐阶应用。系数按 qiao ``rho2param`` 的 ``preinterp_coeffs`` 格式
    （``vr + 1j·vi``）取复值。

    时间网格取 ``qf_result.tlist``：``CenterManifoldReducer.reduce`` 用
    ``qf_result.tlist`` 作时间轴生成 W_series 系数数组（数组长度 =
    ``qf_result.tlist.size``），但 :class:`CenterManifoldResult` 本身不
    存 tlist，故插值网格须由调用方从配套的 ``qf_result`` 传入。这正是
    全流程 :func:`rho_to_param` / :func:`param_to_rho` 同时持有
    ``qf_result`` 与 ``cm_result`` 的原因。
    """
    t_arr = np.asarray(qf_result.tlist, dtype=float).ravel()
    out: dict[int, dict[tuple[int, ...], complex]] = {}
    for step_data in cm_result.W_series.values():
        for order, poly in step_data.items():
            if not poly:
                continue
            out.setdefault(order, {})
            for pow_tuple, coef_arr in poly.items():
                arr = np.asarray(coef_arr, dtype=complex).ravel()
                if arr.size == 0:
                    continue
                if arr.size == 1:
                    val = complex(arr[0])
                else:
                    # 线性插值实/虚部，网格用 qf_result.tlist
                    re = float(np.interp(t, t_arr, arr.real))
                    im = float(np.interp(t, t_arr, arr.imag))
                    val = complex(re, im)
                # 两步同阶/同幂合并（理论上不重叠，若重叠则累加）
                out[order][pow_tuple] = out[order].get(pow_tuple, 0.0 + 0.0j) + val
    return out


# ---------------------------------------------------------------------------
# 全流程链式组合
# ---------------------------------------------------------------------------


def rho_to_param(
    X_rho: npt.ArrayLike,
    t: float,
    context: OrbitCharacterizationContext,
    ds_result: DynamicalSubstituteResult,
    qf_result: QuasiFloquetResult,
    cm_result: CenterManifoldResult,
) -> npt.NDArray[np.floating]:
    """完整逆链 ``rho → EM → DS → QF → CM → param``。

    对应 qiao ``rho2param``。输入 rho 坐标状态，输出表征参数
    ``[q1, p1, I2, theta2, I3, theta3]``。

    Args:
        X_rho: ``(6,)`` rho 状态 ``[rho, rho_dot]``，无量纲。
        t: 归一化时间 TU。
        context: 归一化上下文（提供 LU/TU/平动点/历元）。
        ds_result: 动力学替代结果（提供 ``W_poly`` 与 ``tlist``）。
        qf_result: quasi-Floquet 结果（提供 ``B_at(t)``）。
        cm_result: 中心流形化简结果（提供 ``W_series``）。

    Returns:
        ``(6,)`` 表征参数 ``[q1, p1, I2, theta2, I3, theta3]``，无量纲。
    """
    # 由 rho 换算为 EM
    X_em = rho_to_em(X_rho, t, context)
    # 由 EM 换算为 DS
    W_at_t = _interp_W_at(ds_result.W_poly, np.asarray(ds_result.tlist, dtype=float).ravel(), t)
    X_ds = em_to_ds(X_em, W_at_t)
    # 由 DS 换算为 QF
    B_at_t = qf_result.B(t)
    X_qf = ds_to_qf(X_ds, B_at_t)
    # 由 QF 换算为 CM
    W_series_at_t = _interp_W_series_at_t(cm_result, qf_result, t)
    X_cm = qf_to_cm(X_qf, W_series_at_t)
    # 由 CM 换算为 param
    return cm_to_param(X_cm)


def param_to_rho(
    X_param: npt.ArrayLike,
    t: float,
    context: OrbitCharacterizationContext,
    ds_result: DynamicalSubstituteResult,
    qf_result: QuasiFloquetResult,
    cm_result: CenterManifoldResult,
) -> npt.NDArray[np.floating]:
    """完整正链 ``param → CM → QF → DS → EM → rho``。

    对应 qiao ``param2rho``。输入表征参数，输出 rho 坐标状态。
    是 :func:`rho_to_param` 的精确逆。

    Args:
        X_param: ``(6,)`` 表征参数 ``[q1, p1, I2, theta2, I3, theta3]``，无量纲。
        t: 归一化时间 TU。
        context: 归一化上下文。
        ds_result: 动力学替代结果。
        qf_result: quasi-Floquet 结果。
        cm_result: 中心流形化简结果。

    Returns:
        ``(6,)`` rho 状态 ``[rho, rho_dot]``，无量纲。
    """
    # 由 param 换算为 CM
    X_cm = param_to_cm(X_param)
    # 由 CM 换算为 QF
    W_series_at_t = _interp_W_series_at_t(cm_result, qf_result, t)
    X_qf = cm_to_qf(X_cm, W_series_at_t)
    # 由 QF 换算为 DS
    B_at_t = qf_result.B(t)
    X_ds = qf_to_ds(X_qf, B_at_t)
    # 由 DS 换算为 EM
    W_at_t = _interp_W_at(ds_result.W_poly, np.asarray(ds_result.tlist, dtype=float).ravel(), t)
    X_em = ds_to_em(X_ds, W_at_t)
    # 由 EM 换算为 rho
    return em_to_rho(X_em, t, context)
