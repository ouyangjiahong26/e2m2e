"""地月空间轨道表征的计算流程。

把四个阶段的化简器连接成一条完整路径：

.. code-block:: text

    星历轨道初值
        │  DynamicalSubstituteCorrector
        ▼
    动力学替代轨道 + 生成函数 W
        │  QuasiFloquetReducer
        ▼
    quasi-Floquet 变换 B(t) + 实标准形 D
        │  CenterManifoldReducer
        ▼
    中心流形化简 W_series
        │  LibrationCatalogTransformer
        ▼
    表征参数目录变换器（rho 与 param 相互换算）

外部用户一行代码即可由星历轨道得到表征参数：

.. code-block:: python

   result = OrbitCharacterizationPipeline(context).reduce(x0)
   param = result.catalog_transformer.rho_to_param(x0, t=0.0)

返回的 :class:`OrbitCharacterizationResult` 既是通用化简诊断容器（Hamiltonian 系数、
残差、收敛标志），也把四个子结果句柄直接作为字段提供，使下游无需自行
组装 :class:`LibrationCatalogData` 即可做坐标变换。
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

import numpy as np
import numpy.typing as npt

from ...status import ConvergenceState, FailureCause
from .center_manifold import CenterManifoldReducer
from .dynamical_substitution import (
    DEFAULT_DENSE_STEP,
    DEFAULT_NODE_STEP,
    DEFAULT_TOLERANCE,
    DEFAULT_TOTAL_TU,
    DynamicalSubstituteCorrector,
)
from .hamiltonian import build_cr3bp_hamiltonian
from .qf_projection import project_hamiltonian_to_qf
from .quasi_floquet import QuasiFloquetReducer
from .types import OrbitCharacterizationResult

if TYPE_CHECKING:
    from .catalog import LibrationCatalogTransformer
    from .center_manifold import CenterManifoldResult
    from .context import OrbitCharacterizationContext
    from .dynamical_substitution import DynamicalSubstituteResult
    from .quasi_floquet import QuasiFloquetResult

__all__ = ["OrbitCharacterizationPipeline"]


@dataclass(frozen=True)
class OrbitCharacterizationPipeline:
    """地月空间轨道表征的计算流程（上下文绑定）。

    通过 :meth:`reduce` 把一条 ``(6,)`` rho 坐标初值依次送进动力学替代
    校正器、quasi-Floquet 化简器、中心流形化简器，最后绑定成表征
    参数目录变换器，返回聚合的 :class:`OrbitCharacterizationResult`。

    只暴露用户真正需要的参数（quasi-Floquet 求解法、中心流形截断阶与步
    序列）。动力学替代的打靶窗口/容差沿用 :class:`DynamicalSubstituteCorrector`
    的默认值（与 qiao ``Code05`` 一致），需要覆盖时传 ``dynamical_kwargs``。

    Args:
        context: 归一化上下文（提供平动点、频率、历元等）。
        quasi_floquet_method: quasi-Floquet 求解法，``"matrix"`` （默认，
            36 维直接积分 + 辛投影）或 ``"lie_algebra"`` （21 维 sp(6)
            参数化，自动保辛）。
        center_max_order: 中心流形 Lie 变换截断阶数，默认 ``10`` （与 qiao
            ``Code10``/``Code11`` 一致）。
        center_steps: 中心流形化简步骤元组，默认 ``("invariant", "center")``。
        dynamical_kwargs: 原样传递给 :class:`DynamicalSubstituteCorrector` 的
            覆盖项（如 ``{"t_total": 8.0, "node_step": 0.8}``）。``None``
            时用该校正器的全部默认值。
        qf_segment: quasi-Floquet 矩阵法分段辛重投影的段长（TU）。``None``
            单次积分（小窗口）。``0.4`` 等短段值用于长窗口抑制双曲 overflow。
    """

    context: OrbitCharacterizationContext
    quasi_floquet_method: str = "matrix"
    center_max_order: int = 10
    center_steps: tuple[str, ...] = ("invariant", "center")
    dynamical_kwargs: dict[str, object] = field(default_factory=dict)
    qf_segment: float | None = None

    def reduce(self, orbit: npt.ArrayLike) -> OrbitCharacterizationResult:
        """对 rho 坐标初值执行完整的地月空间轨道表征的计算流程。

        Args:
            orbit: ``(6,)`` rho 坐标初始状态 ``[rho, rho_dot]`` （无量纲），作为
                动力学替代校正器的种子。默认 ``spice_optional=False``
                时内核不可用直接抛错。仅显式 ``spice_optional=True`` 且发生
                星历类失败时降级到纯 CR3BP，并使用 ``force_cr3bp=True`` 的
                上下文副本（ADR 0020 决策 4）。

        Returns:
            :class:`OrbitCharacterizationResult`：聚合了四个子结果句柄与通用化简诊断
            字段。``catalog_transformer`` 字段在四步全部成功后非 ``None``。
            显式 ``spice_optional=True`` 降级时，结果的 ``context`` 是
            ``force_cr3bp=True`` 的副本，调用方传入的上下文不被改写。

        Notes:
            任一步抛异常时，计算流程不向上传播，而是把已完成的子结果填进
            :class:`OrbitCharacterizationResult`，置 ``success=False``、``message``
            记录失败步骤与原因，这样部分失败也保留诊断价值。输入校验
            （如 orbit 形状非法）仍直接抛 :class:`ValueError`，因为这是
            调用方错误而非计算流程内部失败。
        """
        x0 = self._normalize_orbit(orbit)

        ds_result: DynamicalSubstituteResult | None = None
        qf_result: QuasiFloquetResult | None = None
        cm_result: CenterManifoldResult | None = None
        catalog_transformer: LibrationCatalogTransformer | None = None
        context = self.context

        # 步骤 1：动力学替代
        # ``spice_optional`` 用 DynamicalSubstituteCorrector 默认值 False：
        # SPICE 不可用即抛（ADR 0020 决策 4，不隐式降级纯 CR3BP）。
        ds_kwargs: dict[str, Any] = {
            "t_total": DEFAULT_TOTAL_TU,
            "node_step": DEFAULT_NODE_STEP,
            "dense_step": DEFAULT_DENSE_STEP,
            "tolerance": DEFAULT_TOLERANCE,
        }
        ds_kwargs.update(self.dynamical_kwargs)
        try:
            ds_corrector = DynamicalSubstituteCorrector(context=context, **ds_kwargs)
            ds_result = ds_corrector.reduce(seed=x0)
            # 显式 spice_optional 降级时动力学替代结果携带 CR3BP 上下文副本，
            # 后续步骤与结果跟随该副本，调用方传入的 context 不被改写。
            context = ds_result.context
        except Exception as exc:
            return self._failure(
                context, "dynamical_substitution", exc, ds_result, qf_result, cm_result
            )

        # 步骤 2：quasi-Floquet
        try:
            qf_method = self.quasi_floquet_method
            # CR3BP 降级路径（SPICE 不可用、动力学替代显式选了纯 CR3BP）下
            # M(t) 是常数矩阵，QF 必须用 constant 方法（矩阵法在长窗口下
            # 系数随窗口变化、短窗口 FFT 有系统偏差）。不静默改 method。
            # 不匹配即报错，由调用方显式选择（ADR 0020 决策 4）。
            if not ds_result.spice_available and qf_method != "constant":
                raise RuntimeError(
                    "SPICE 不可用（动力学替代已降级纯 CR3BP）时 quasi-Floquet 必须用 "
                    "method='constant'（M(t) 常数矩阵）。请显式指定或加载 SPICE 内核。"
                )
            qf_reducer = QuasiFloquetReducer(
                context=context, method=qf_method, segment=self.qf_segment
            )
            qf_result = qf_reducer.reduce(ds_result)
        except Exception as exc:
            return self._failure(context, "quasi_floquet", exc, ds_result, qf_result, cm_result)

        # 步骤 3：中心流形化简
        # 注入 CR3BP Hamiltonian 高阶项。星历路径下，动力学替代步骤的 W(t)
        # 已吸收星历摄动，残余动力学接近 CR3BP，故 CR3BP Hamiltonian 多项式
        # 结构对中心流形 Lie 变换同样适用。
        hamiltonian_terms: Mapping[tuple[int, ...], npt.NDArray[np.floating]] | None = None
        try:
            H_terms = build_cr3bp_hamiltonian(context, max_degree=self.center_max_order)
            hamiltonian_terms = project_hamiltonian_to_qf(H_terms, qf_result)
        except Exception as exc:
            return self._failure(
                context, "hamiltonian_projection", exc, ds_result, qf_result, cm_result
            )

        try:
            cm_reducer = CenterManifoldReducer(context=context, max_order=self.center_max_order)
            cm_result = cm_reducer.reduce(
                qf_result, hamiltonian_terms=hamiltonian_terms, steps=self.center_steps
            )
        except Exception as exc:
            return self._failure(context, "center_manifold", exc, ds_result, qf_result, cm_result)

        # 步骤 4：表征参数目录变换器
        try:
            from .catalog import LibrationCatalogData, LibrationCatalogTransformer

            data = LibrationCatalogData(
                context=context,
                ds_result=ds_result,
                qf_result=qf_result,
                cm_result=cm_result,
            )
            catalog_transformer = LibrationCatalogTransformer(data=data)
        except Exception as exc:
            return self._failure(context, "catalog", exc, ds_result, qf_result, cm_result)

        return OrbitCharacterizationResult(
            context=context,
            order=int(context.order),
            substitute_residual=float(ds_result.residual_norm),
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="流水线四步全部完成",
            metadata={
                "quasi_floquet_method": self.quasi_floquet_method,
                "center_max_order": int(self.center_max_order),
                "center_steps": tuple(self.center_steps),
                "spice_available": bool(ds_result.spice_available),
                "ds_backend": ds_result.backend,
                "qf_symplectic_error": float(qf_result.max_symplectic_error),
                "cm_hyperbolic_coupling": float(cm_result.max_hyperbolic_coupling),
            },
            ds_result=ds_result,
            qf_result=qf_result,
            cm_result=cm_result,
            catalog_transformer=catalog_transformer,
        )

    # ------------------------------------------------------------------
    # 内部辅助
    # ------------------------------------------------------------------

    def _normalize_orbit(self, orbit: npt.ArrayLike) -> npt.NDArray[np.floating]:
        """把入参归一化为 ``(6,)`` rho 状态数组。

        接受 ``(6,)`` 数组。Orbit-like 对象（带 ``.states``）取第一个状态。
        形状非法时抛 :class:`ValueError` （调用方错误，直接上抛）。
        """
        if hasattr(orbit, "states"):
            arr = np.asarray(orbit.states, dtype=float)
            if arr.ndim == 2:
                arr = arr[0]
        else:
            arr = np.asarray(orbit, dtype=float).ravel()
        if arr.shape != (6,):
            raise ValueError(f"orbit 必须是形状 (6,) 的 rho 状态，得到 {arr.shape}")
        return arr

    def _failure(
        self,
        context: OrbitCharacterizationContext,
        step: str,
        exc: BaseException,
        ds_result: DynamicalSubstituteResult | None,
        qf_result: QuasiFloquetResult | None,
        cm_result: CenterManifoldResult | None,
    ) -> OrbitCharacterizationResult:
        """构造失败结果：保留已完成的子结果，记录失败原因。"""
        return OrbitCharacterizationResult(
            context=context,
            order=int(context.order),
            status=ConvergenceState.FAILED,
            cause=FailureCause.BACKEND_FAILURE,
            message=f"步骤 {step!r} 失败：{type(exc).__name__}: {exc}",
            metadata={"failed_step": step, "exception_type": type(exc).__name__},
            ds_result=ds_result,
            qf_result=qf_result,
            cm_result=cm_result,
            catalog_transformer=None,
        )
