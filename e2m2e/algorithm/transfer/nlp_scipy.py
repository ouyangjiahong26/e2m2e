"""SciPy SLSQP 后端。"""

from __future__ import annotations

import numpy as np
from scipy.optimize import OptimizeResult, minimize

from .nlp_core import NLPSpec


def solve_slsqp(
    spec: NLPSpec,
    x0: np.ndarray,
    *,
    ftol: float = 1e-9,
    maxiter: int = 200,
    disp: bool = False,
) -> OptimizeResult:
    """按 :class:`NLPSpec` 组装并调用 SciPy SLSQP。

    Args:
        spec: NLP 问题描述（目标/约束/雅可比/盒/回调）。
        x0: 初猜决策向量。
        ftol: 目标容差。
        maxiter: 最大迭代次数。
        disp: 是否打印迭代信息。

    Returns:
        SciPy :class:`~scipy.optimize.OptimizeResult`。
    """
    constraints: list[dict[str, object]] = []
    if spec.eq is not None:
        eq_dict: dict[str, object] = {"type": "eq", "fun": spec.eq}
        if spec.eq_jac is not None:
            eq_dict["jac"] = spec.eq_jac
        constraints.append(eq_dict)
    if spec.ineq is not None:
        ineq_dict: dict[str, object] = {"type": "ineq", "fun": spec.ineq}
        if spec.ineq_jac is not None:
            ineq_dict["jac"] = spec.ineq_jac
        constraints.append(ineq_dict)
    return minimize(
        spec.objective,
        x0,
        method="SLSQP",
        jac=spec.objective_grad,
        bounds=spec.bounds,
        constraints=constraints,
        callback=spec.callback,
        options={"ftol": ftol, "maxiter": maxiter, "disp": disp},
    )
