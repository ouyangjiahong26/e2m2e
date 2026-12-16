"""不变环面构造与族延拓（拟周期参考轨道内核，#842、#884）。

一维能力：按频闪映射定义的不变闭曲线构造、定义级诊断与环面族伪弧长
延拓。构造入口收周期轨道与目标振幅，输出相位网格状态、旋转数与第二
周期。延拓入口沿族行走生成相邻收敛成员，可穿越低阶共振。

三维能力：频闪截面上的二维不变曲面、两个旋转数与双振幅族延拓。术语见 GLOSSARY.md
的拟周期不变环面一节。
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
from e2m2e.algorithm.torus.quasi_dro import (
    QuasiDroContinuationResult,
    QuasiDroTrajectory,
    construct_normal_quasi_dro,
    continue_normal_quasi_dro,
    evaluate_quasi_dro,
    sample_normal_quasi_dro,
)
from e2m2e.algorithm.torus.quasi_dro_design import (
    QuasiDroBranch,
    QuasiDroBranchContinuationResult,
    QuasiDroStopReason,
    QuasiDroTorus,
    continue_quasi_dro,
    design_quasi_dro,
)
from e2m2e.algorithm.torus.three_dimensional import (
    InvariantTorus3D,
    TorusContinuation3DResult,
    conjugacy_residual_3d,
    construct_invariant_torus_3d,
    continue_invariant_torus_3d,
    invariance_residual_3d,
    torus3d_long_time_distance,
)

__all__ = [
    "CenterMultiplier",
    "InvariantTorus",
    "InvariantTorus3D",
    "QuasiDroBranch",
    "QuasiDroBranchContinuationResult",
    "QuasiDroContinuationResult",
    "QuasiDroStopReason",
    "QuasiDroTorus",
    "QuasiDroTrajectory",
    "TorusContinuation3DResult",
    "TorusContinuationResult",
    "TorusError",
    "central_multiplier_pair",
    "conjugacy_residual",
    "conjugacy_residual_3d",
    "construct_invariant_torus",
    "construct_invariant_torus_3d",
    "construct_normal_quasi_dro",
    "continue_invariant_torus",
    "continue_invariant_torus_3d",
    "continue_normal_quasi_dro",
    "continue_quasi_dro",
    "design_quasi_dro",
    "evaluate_quasi_dro",
    "evaluate_torus_curve",
    "invariance_residual",
    "invariance_residual_3d",
    "sample_normal_quasi_dro",
    "torus3d_long_time_distance",
    "torus_long_time_distance",
]
