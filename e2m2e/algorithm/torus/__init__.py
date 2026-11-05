"""二维不变环面构造与族延拓（拟周期参考轨道内核，#842）。

频闪映射口径的不变闭曲线构造、定义级诊断与环面族伪弧长延拓：构造
入口收周期轨道与目标振幅，输出相位网格状态、旋转数与第二周期。延
拓入口沿族行走生成相邻收敛成员，可穿越低阶共振。术语见 GLOSSARY.md
的拟周期不变环面一节，决策记录见 ADR 0063。
"""

from __future__ import annotations

from e2m2e.algorithm.torus.construction import (
    CenterMultiplier,
    InvariantTorus,
    TorusError,
    central_multiplier_pair,
    construct_invariant_torus,
    evaluate_torus_curve,
)
from e2m2e.algorithm.torus.continuation import (
    TorusContinuationResult,
    continue_invariant_torus,
)
from e2m2e.algorithm.torus.diagnostics import (
    conjugacy_residual,
    invariance_residual,
    torus_long_time_distance,
)

__all__ = [
    "CenterMultiplier",
    "InvariantTorus",
    "TorusContinuationResult",
    "TorusError",
    "central_multiplier_pair",
    "conjugacy_residual",
    "construct_invariant_torus",
    "continue_invariant_torus",
    "evaluate_torus_curve",
    "invariance_residual",
    "torus_long_time_distance",
]
