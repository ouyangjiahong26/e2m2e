"""时空系统（TimeFrameSystem）：时间系统与参考坐标系统的耦合转换。"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any, TypeVar

import numpy as np

from e2m2e.data.constants import SECONDS_PER_DAY, Datum
from e2m2e.data.templates import EARTH_MOON_MU
from e2m2e.status import ConvergenceState, FailureCause

from .config import Config
from .models import (
    EBCRSToGCRSRequest,
    EBCRSToGCRSResponse,
    EPPRToJ2000Request,
    EPPRToJ2000Response,
    GCRSToEBCRSRequest,
    GCRSToEBCRSResponse,
    J2000ToEPPRRequest,
    J2000ToEPPRResponse,
    J2000ToSynodicRequest,
    J2000ToSynodicResponse,
    OrbitError,
    SynodicToJ2000Request,
    SynodicToJ2000Response,
)
from .serialization import tool_failure_orbit_error
from .tooling import mcp_exposed

__all__ = ["TimeFrameSystem"]

_JD_TDB_AT_ET0 = 2451545.0
_T = TypeVar("_T")


class TimeFrameSystem:
    """独立构造的时空系统接口类。

    时间系统与参考坐标系统作为一个对象对外呈现。首批方法覆盖现有六种
    时间与参考系耦合转换：会合系、EPPR 与 J2000 的双向六维状态转换，
    以及 GCRS 与 EBCRS 的双向三维位置转换。

    构造阶段不加载 SPICE 内核。会合系与 EPPR 转换在首次使用时按
    ``Config.kernel_dir`` 加载设计内核，并在同一实例内复用转换器。GCRS
    与 EBCRS 转换按请求的 ``ephemeris_path`` 构造一次历表句柄，批内复用。
    """

    def __init__(self, config: Config | None = None) -> None:
        """构造时空系统。

        Args:
            config: 运行配置。缺省从环境变量读，与 ``Catalog`` 的配置行为一致。
        """
        self._config = config or Config()
        self._spice: Any | None = None
        self._cr3bp_system: Any | None = None
        self._synodic: Any | None = None
        self._eppr: Any | None = None

    @property
    def config(self) -> Config:
        """运行配置（只读视图）。"""
        return self._config

    def _ensure_spice_system(self) -> tuple[Any, Any]:
        """按需创建 SPICE 管理器与地月 CR3BP 系统。"""
        if self._spice is None:
            from e2m2e.algorithm.design.design_orbit import load_design_kernels
            from e2m2e.algorithm.dynamics import CR3BPSystem
            from e2m2e.data.kernels.manager import SPICEManager

            spice = SPICEManager()
            load_design_kernels(spice, self._config.kernel_dir)
            self._spice = spice
            self._cr3bp_system = CR3BPSystem(
                mu=EARTH_MOON_MU,
                primary="Earth",
                secondary="Moon",
            )._with_default_scales()
        assert self._cr3bp_system is not None
        return self._spice, self._cr3bp_system

    def _synodic_converter(self) -> Any:
        """返回惰性创建的会合系与 J2000 转换器。"""
        if self._synodic is None:
            from e2m2e.algorithm.coordinate import SynodicJ2000System

            spice, cr3bp_system = self._ensure_spice_system()
            self._synodic = SynodicJ2000System(cr3bp_system=cr3bp_system, spice=spice)
        return self._synodic

    def _eppr_converter(self) -> Any:
        """返回惰性创建的 EPPR 与 J2000 转换器。"""
        if self._eppr is None:
            from e2m2e.algorithm.coordinate import EPPRJ2000System

            spice, cr3bp_system = self._ensure_spice_system()
            self._eppr = EPPRJ2000System(cr3bp_system=cr3bp_system, spice=spice)
        return self._eppr

    def _characteristic_time(self) -> float:
        """返回转换所用特征时间（秒）。"""
        _, cr3bp_system = self._ensure_spice_system()
        value = getattr(cr3bp_system, "characteristic_time", None)
        if value is None:
            return float(Datum.DE421.char_time_s)
        return float(value)

    @staticmethod
    def _absolute_times(et0_jd: float, times: list[float], time_unit_sec: float) -> list[float]:
        """把相对 et0_jd 的无量纲时间换算为绝对 JD_TDB。"""
        return [et0_jd + float(value) * time_unit_sec / SECONDS_PER_DAY for value in times]

    @staticmethod
    def _run_checked(operation: Callable[[], _T]) -> _T:
        """执行转换并按接口边界约定改写异常。"""
        try:
            return operation()
        except OrbitError:
            raise
        except NotImplementedError as exc:
            raise OrbitError(
                "NOT_IMPLEMENTED",
                str(exc),
                status=ConvergenceState.FAILED,
                cause=FailureCause.BACKEND_FAILURE,
                details={"exception": type(exc).__name__},
            ) from exc
        except Exception as exc:
            raise tool_failure_orbit_error(exc, "TRANSFORM_FAILED") from exc

    @mcp_exposed(request_model=SynodicToJ2000Request)
    def synodic_to_j2000(self, request: SynodicToJ2000Request) -> SynodicToJ2000Response:
        """质心原点会合系无量纲状态转换为地心 J2000 状态。"""

        def operation() -> SynodicToJ2000Response:
            converter = self._synodic_converter()
            et0 = (request.et0_jd - _JD_TDB_AT_ET0) * SECONDS_PER_DAY
            states = converter.batch_synodic_to_j2000(request.states, request.times, et0)
            times = self._absolute_times(
                request.et0_jd,
                request.times,
                self._characteristic_time(),
            )
            return SynodicToJ2000Response(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="任务完成",
                states=np.asarray(states, dtype=float).reshape(-1, 6).tolist(),
                times_jd_tdb=times,
            )

        return self._run_checked(operation)

    @mcp_exposed(request_model=J2000ToSynodicRequest)
    def j2000_to_synodic(self, request: J2000ToSynodicRequest) -> J2000ToSynodicResponse:
        """地心 J2000 状态转换为质心原点会合系无量纲状态。"""

        def operation() -> J2000ToSynodicResponse:
            converter = self._synodic_converter()
            et0 = (request.et0_jd - _JD_TDB_AT_ET0) * SECONDS_PER_DAY
            states = converter.batch_j2000_to_synodic(request.states, request.times, et0)
            times = self._absolute_times(
                request.et0_jd,
                request.times,
                self._characteristic_time(),
            )
            return J2000ToSynodicResponse(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="任务完成",
                states=np.asarray(states, dtype=float).reshape(-1, 6).tolist(),
                times_jd_tdb=times,
            )

        return self._run_checked(operation)

    @mcp_exposed(request_model=J2000ToEPPRRequest)
    def j2000_to_eppr(self, request: J2000ToEPPRRequest) -> J2000ToEPPRResponse:
        """地心 J2000 状态转换为质心原点 EPPR 无量纲状态。"""

        def operation() -> J2000ToEPPRResponse:
            converter = self._eppr_converter()
            et0 = (request.et0_jd - _JD_TDB_AT_ET0) * SECONDS_PER_DAY
            states = converter.batch_j2000_to_eppr(request.states, request.times, et0)
            times = self._absolute_times(
                request.et0_jd,
                request.times,
                self._characteristic_time(),
            )
            return J2000ToEPPRResponse(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="任务完成",
                states=np.asarray(states, dtype=float).reshape(-1, 6).tolist(),
                times_jd_tdb=times,
            )

        return self._run_checked(operation)

    @mcp_exposed(request_model=EPPRToJ2000Request)
    def eppr_to_j2000(self, request: EPPRToJ2000Request) -> EPPRToJ2000Response:
        """质心原点 EPPR 无量纲状态转换为地心 J2000 状态。"""

        def operation() -> EPPRToJ2000Response:
            converter = self._eppr_converter()
            et0 = (request.et0_jd - _JD_TDB_AT_ET0) * SECONDS_PER_DAY
            states = converter.batch_eppr_to_j2000(request.states, request.times, et0)
            times = self._absolute_times(
                request.et0_jd,
                request.times,
                self._characteristic_time(),
            )
            return EPPRToJ2000Response(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="任务完成",
                states=np.asarray(states, dtype=float).reshape(-1, 6).tolist(),
                times_jd_tdb=times,
            )

        return self._run_checked(operation)

    @mcp_exposed(request_model=GCRSToEBCRSRequest)
    def gcrs_to_ebcrs(self, request: GCRSToEBCRSRequest) -> GCRSToEBCRSResponse:
        """地心 GCRS 位置与 JD_TT 转换为 EBCRS 位置与 JD_TDB。"""

        def operation() -> GCRSToEBCRSResponse:
            from e2m2e.algorithm.coordinate import GCRSEBCRSSystem

            converter = GCRSEBCRSSystem(request.ephemeris_path)
            positions: list[list[float]] = []
            times: list[float] = []
            for position, jd_tt in zip(request.positions, request.times_jd_tt, strict=True):
                out_time, out_position = converter.gcrs_to_ebcrs(
                    float(jd_tt),
                    np.asarray(position, dtype=float),
                )
                positions.append(np.asarray(out_position, dtype=float).reshape(3).tolist())
                times.append(float(out_time))
            return GCRSToEBCRSResponse(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="任务完成",
                positions=positions,
                times_jd_tdb=times,
            )

        return self._run_checked(operation)

    @mcp_exposed(request_model=EBCRSToGCRSRequest)
    def ebcrs_to_gcrs(self, request: EBCRSToGCRSRequest) -> EBCRSToGCRSResponse:
        """EBCRS 位置与 JD_TDB 转换为地心 GCRS 位置与 JD_TT。"""

        def operation() -> EBCRSToGCRSResponse:
            from e2m2e.algorithm.coordinate import GCRSEBCRSSystem

            converter = GCRSEBCRSSystem(request.ephemeris_path)
            positions: list[list[float]] = []
            times: list[float] = []
            for position, jd_tdb in zip(request.positions, request.times_jd_tdb, strict=True):
                out_time, out_position = converter.ebcrs_to_gcrs(
                    float(jd_tdb),
                    np.asarray(position, dtype=float),
                )
                positions.append(np.asarray(out_position, dtype=float).reshape(3).tolist())
                times.append(float(out_time))
            return EBCRSToGCRSResponse(
                status=ConvergenceState.CONVERGED,
                cause=FailureCause.NONE,
                message="任务完成",
                positions=positions,
                times_jd_tt=times,
            )

        return self._run_checked(operation)
