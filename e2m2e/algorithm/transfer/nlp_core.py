"""求解器无关的 NLP 问题描述。"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from scipy.optimize import Bounds


@dataclass(frozen=True)
class NLPSpec:
    """通用 NLP 问题描述（:func:`.nlp_scipy.solve_slsqp` 的输入接口）。

    只描述问题（目标、约束及其解析雅可比、变量盒、回调），不绑定求解器。
    雅可比缺省 ``None`` 时由求解器数值差分。约束语义遵循 scipy：``eq`` 为
    ``fun(x) = 0``、``ineq`` 为 ``fun(x) >= 0``。

    Attributes:
        objective: 目标函数 ``x -> float``。
        objective_grad: 目标解析梯度，``None`` 退数值差分。
        eq: 等式约束残差向量。``None`` 表示无等式约束。
        eq_jac: 等式约束解析雅可比，``None`` 退数值差分。
        ineq: 不等式约束（``>= 0`` 可行）。``None`` 表示无不等式约束。
        ineq_jac: 不等式约束解析雅可比，``None`` 退数值差分。
        bounds: 决策变量盒（:class:`scipy.optimize.Bounds`）。``None`` 无界。
        callback: 逐迭代回调 ``xk -> None``。``None`` 不回调。
    """

    objective: Callable[[np.ndarray], float]
    objective_grad: Callable[[np.ndarray], np.ndarray] | None = None
    eq: Callable[[np.ndarray], np.ndarray] | None = None
    eq_jac: Callable[[np.ndarray], np.ndarray] | None = None
    ineq: Callable[[np.ndarray], np.ndarray] | None = None
    ineq_jac: Callable[[np.ndarray], np.ndarray] | None = None
    bounds: Bounds | None = None
    callback: Callable[[np.ndarray], None] | None = None
