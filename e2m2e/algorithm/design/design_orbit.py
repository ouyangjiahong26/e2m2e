"""任务轨道设计入口。

计算流程（FR1，任务要求见 issue #254 与 #255）：

1. CR3BP 初猜：按形状参数生成周期轨道（``family/orbits/``）。
2. 星历修正：先在周期轨道上采样 打靶节点，再把 synodic 坐标换算到 J2000，
   最后在星历 N 体模型下多重打靶收敛。稳定轨道（dro 等）走 two_level
   （Rust 打靶 + vel_weight），不稳定轨道（Halo/nrho）走 segmented
   （分段打靶拼接，全程分段约束、不依赖自由外推）。
3. 标称星历：以修正后状态为初值，在 ``perturbation_to_force_config``
   映射出的高精度力模型下生成：two_level 自由外推整段 duration，
   segmented 逐段积分填满 et_grid。输出文本格式星历（``EphemerisTable``）。

参数语义与 MATLAB ``design_orbit.m`` 及 inputs-dac.txt 的设计块相同：
dro 振幅+初始相位。Halo 共线点编号+带符号面外振幅+初始相位。
nrho 共线点编号+北/南+近月点高度+初始相位。初始相位为周期份额
（0~1），历元时刻的状态 = 周期轨道参考状态沿轨道推进 ``phase × T``。
相位零点约定：Halo/nrho 在 y=0 穿越点，dro 在远侧
x 轴穿越点（e2m2e 的 dro 参考状态为近侧穿越点，内部偏移半周期）。
dro 振幅取一个周期内距月距离最小/最大值的均值。

已知系统差：

- e2m2e 在 ICRF 下传播，与参考输出比较前先统一到同一参考系，不把两个参考系
  之间的指向差计入对比容差。
- 维持时间按 1 年 = 365.25 天折算。
- nrho 近月点高度起算面取月球平均半径 1737.4 km。

星历修正的实验调参常量在 ``tuning.py``。打靶节点采样与分段打靶封装在
``segmented.py``。
"""

from __future__ import annotations

import math
import os
import warnings
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any, Protocol

import numpy as np

from e2m2e.data.types.trajectory import EphemerisTable

from ...data.constants import SECONDS_PER_DAY, Datum
from ...data.kernels.manager import SPICEManager
from ...data.templates.design import (
    EARTH_ORBIT_CLASS_BY_TYPE,
    SEGMENTED_CORRECTION_ORBIT_TYPES,
)
from ...data.templates.perturbations import DEFAULT_PERTURBATION
from ...data.types.orbit import Orbit
from ...exceptions import RustExtensionUnavailableError
from ...status import ConvergenceState, FailureCause, ResultStatus
from ..coordinate.coordinate_system import CoordinateSystem
from ..coordinate.standard_axes import ICRSAxes
from ..coordinate.standard_origins import CelestialBodyOrigin
from ..coordinate.synodic_j2000 import SynodicJ2000System
from ..dynamics import CR3BPDynamics, EphemerisSystem
from ..family.orbits import (
    design_axial,
    design_direct_prograde_orbit,
    design_dro,
    design_halo,
    design_horseshoe,
    design_lissajous,
    design_long_period_orbit,
    design_lyapunov,
    design_nrho,
    design_resonant_orbit,
    design_short_period_orbit,
    design_triangular,
    design_vertical,
    earth_moon_system,
)
from ..results import EphemerisCorrectionResult, StageRecord
from .segmented import (
    _design_apolune_segmented,
    _patch_sampling_for,
    _points_per_rev_for,
    _revs_per_group_for,
    _sample_patch_points,
    _sample_patch_points_from_trajectory,
)
from .tuning import (
    _DPO_DEFAULT_REVS,
    _DPO_MAX_REVS,
    _FIXED_TIME_ORBIT_TYPES,
    CORRECTION_TOL_KM,
    CORRECTION_VEL_WEIGHT,
    DRO_EPHEMERIS_ESCAPE_FACTOR,
    TWO_LEVEL_MAX_ITER,
    TWO_LEVEL_MAX_ITER_BY_ORBIT_TYPE,
)

if TYPE_CHECKING:

    class _DesignRequest(Protocol):
        """design_orbit 请求的最小结构接口，字段与 orbit.OrbitDesignTaskRequest 对应。

        算法层不 import 接口命名空间（硬边界①）。这里按实际使用的字段
        声明协议，orbit.OrbitDesignTaskRequest 按结构满足它。新增用到的字段须
        同步本协议。
        """

        orbit_type: str
        amplitude: float | None
        phase: float | None
        collinear_point: int | None
        north_south: int | None
        amplitude_in: float | None
        amplitude_out: float | None
        phase_in: float | None
        phase_out: float | None
        perilune_height: float | None
        resonance_p: int | None
        resonance_q: int | None
        resonance_direction: str | None
        direction: str | None
        inclination: float | None
        arg_of_pericenter: float | None
        semi_major_axis: float | None
        eccentricity: float | None
        right_ascension_of_ascending_node: float | None
        argument_of_perigee: float | None
        true_anomaly: float | None
        epoch: Any
        duration: float | None
        output_step: float
        perturbation: dict[str, int] | None
        dyb: list[float] | None
        earth_degree: int
        moon_degree: int
        correction_method: str
        correction_revolutions: int


__all__ = [
    "DesignKernelCache",
    "DesignNotConvergedError",
    "OrbitDesignResult",
    "default_kernel_dir",
    "design_cr3bp_orbit_from_reference",
    "design_orbit",
    "load_design_kernels",
]

#: 设计流程的默认摄动开关：光压用炮弹模型（``solar_radiation=1``）、关闭耦合项。
#: ECOM 与耦合项均已接入力模型（``solar_radiation=2`` 与 ``coupling=1``），
#: 约定同 ``control_orbit._DEFAULT_CTRL_PERTURBATION``。
DEFAULT_DESIGN_PERTURBATION: dict[str, int] = {
    **DEFAULT_PERTURBATION,
    "solar_radiation": 1,
    "coupling": 0,
}


def _resolve_design_perturbation(perturbation: dict[str, int] | None) -> dict[str, int]:
    """按设计流程的默认值补齐部分摄动开关字典。

    ``None`` 与部分字典都从 ``DEFAULT_DESIGN_PERTURBATION`` 补齐缺省键，
    缺 ``solar_radiation`` 时保持炮弹光压，缺 ``coupling`` 时保持关闭，
    不改用 ``DEFAULT_PERTURBATION`` 的 ECOM 与耦合项默认。站保模块对部分
    字典采用同样的合并方式。
    """
    return {**DEFAULT_DESIGN_PERTURBATION, **(perturbation or {})}


#: 近地三类名称与期望类别。请求校验已按同一映射拒绝不符组合，算法层
#: 只在实测结果不同时告警。
_EARTH_ORBIT_TYPES = frozenset(EARTH_ORBIT_CLASS_BY_TYPE)
_EXPECTED_ORBIT_CLASS: dict[str, str] = {
    **EARTH_ORBIT_CLASS_BY_TYPE,
    "elliptical_lunar_frozen_orbit": "elliptical_lunar_frozen_orbit",
}

#: body-fixed 帧（ITRF93 / MOON_PA）所需内核文件名，与 tests/kernel_helpers.py 一致。
#: 预测 PCK 必须先于历史 PCK 加载：SPICE 对重叠覆盖段取后加载者，历史
#: 重构数据（高精度）因此在过去时段优先，未来时段由预测数据补齐
#: （历史文件覆盖有终点，超出即 FRAMEDATANOTFOUND）。
_BODY_FIXED_KERNELS = [
    "SPICEEarthPredictedKernel.bpc",
    "earth_latest_high_prec.bpc",
    "pck00010.tpc",
    "SPICELunaCurrentKernel.bpc",
    "SPICELunaFrameKernel.tf",
]

#: 缺省行星历内核候选（按优先级）。datum 为 None 时行为与原来一致。
_DEFAULT_EPHEMERIS_KERNELS = ["de440s.bsp", "de430.bsp"]


class DesignNotConvergedError(RuntimeError):
    """任务轨道设计未生成可用标称轨道。"""

    def __init__(
        self,
        message: str,
        *,
        status: ConvergenceState = ConvergenceState.FAILED,
        cause: FailureCause = FailureCause.UNKNOWN,
    ) -> None:
        super().__init__(message)
        ResultStatus(status, cause, message)
        self.status = status
        self.cause = cause
        self.message = message


@dataclass
class OrbitDesignResult:
    """任务轨道设计结果。

    Attributes:
        orbit_type: 设计类型（``"dro"`` / ``"halo"`` / ``"nrho"`` /
            ``"elliptical_lunar_frozen_orbit"``）。
        epoch_utc: 起始历元 UTC（ISO 字符串）。
        duration_day: 维持时间（天）。
        output_step_sec: 星历输出间隔（秒）。
        initial_state: 历元时刻惯性系状态（km, km/s），星历修正后首节点。
        ephemeris: 标称星历（文本格式容器：UTC + GCRS 位置 km /
            速度 m/s + 地月会合系无量纲位置）。
        cr3bp_orbit: CR3BP 周期轨道（参考相位，无量纲）。elliptical_lunar_frozen_orbit 场景为 None。
        cr3bp_jacobi: CR3BP 周期轨道的 Jacobi 常数。elliptical_lunar_frozen_orbit 场景为 nan。
        correction: 星历修正结果（收敛标志、迭代次数、残差历史、修正后
            打靶节点）。elliptical_lunar_frozen_orbit 场景为 None。
        correction_method: 实际执行的星历修正方法（``"segmented"`` /
            ``"two_level"`` 等）。elliptical_lunar_frozen_orbit 场景（无星历修正）为 None。
        force_config: 标称预报使用的力模型配置字典。
        drift_e: 传播弧段 Delta e 首末差（仅 elliptical_lunar_frozen_orbit）。
        drift_aop_deg: 传播弧段 Delta omega 首末差（度，仅 elliptical_lunar_frozen_orbit）。
        drift_rp_km: 传播弧段 Delta rp 首末差（km，仅 elliptical_lunar_frozen_orbit）。
        secular_aop_rate_deg_per_year: omega 线性拟合年漂移率（仅 elliptical_lunar_frozen_orbit）。
        moon_centric_elements: 月心惯性系根数序列（仅 elliptical_lunar_frozen_orbit）。
        orbit_class: 传播星历的实测轨道类别（近地与 elliptical_lunar_frozen_orbit）。
            CR3BP 参考轨道为 None。
    """

    orbit_type: str
    epoch_utc: str
    duration_day: float
    output_step_sec: float
    initial_state: np.ndarray
    ephemeris: EphemerisTable
    cr3bp_orbit: Orbit | None
    cr3bp_jacobi: float
    correction: EphemerisCorrectionResult | None
    force_config: dict[str, Any]
    status: ConvergenceState = ConvergenceState.CONVERGED
    cause: FailureCause = FailureCause.NONE
    message: str = "任务完成"
    stages: tuple[StageRecord, ...] = ()
    correction_method: str | None = None
    drift_e: float | None = None

    def __post_init__(self) -> None:
        ResultStatus(self.status, self.cause, self.message)

    drift_aop_deg: float | None = None
    drift_rp_km: float | None = None
    secular_aop_rate_deg_per_year: float | None = None
    moon_centric_elements: dict[str, np.ndarray] | None = None
    orbit_class: str | None = None

    def write_ephemeris(self, path: str | Path) -> None:
        """按文本格式写出标称星历。"""
        from ...data.types.trajectory import write_ephemeris

        write_ephemeris(self.ephemeris, path)


def _design_stages(
    *, propagation_status: ConvergenceState = ConvergenceState.CONVERGED
) -> tuple[StageRecord, ...]:
    """返回设计流程的阶段记录。传播阶段可因长期星历发散而报 DIVERGED。"""
    return (
        StageRecord(
            "initial_guess",
            applicable=True,
            executed=True,
            result_status=ConvergenceState.CONVERGED,
        ),
        StageRecord(
            "ephemeris_correction",
            applicable=True,
            executed=True,
            result_status=ConvergenceState.CONVERGED,
        ),
        StageRecord(
            "propagation", applicable=True, executed=True, result_status=propagation_status
        ),
    )


def default_kernel_dir() -> str:
    """仓库自带 SPICE 内核目录（``kernels/``）。"""
    return str(Path(__file__).resolve().parent.parent.parent.parent / "kernels")


def load_design_kernels(
    spice: SPICEManager, kernel_dir: str | None = None, *, datum: str | None = None
) -> list[str]:
    """加载设计流程所需内核：行星历 + body-fixed 帧内核。

    行星名对应质心或本体 NAIF ID 的别名，由 :meth:`SPICEManager.load_kernel` 首次
    调用时统一注册（双侧同步，见 ``data/kernels/registry.py`` 的
    ``_BODY_ID_ALIASES``）。

    Args:
        spice: 目标 SPICE 管理器。
        kernel_dir: 内核目录。缺省用仓库自带 ``kernels/``。
        datum: 所用星历（``"DE421"``/``"DE440"``）。指定 ``"DE421"`` 时优先
            加载 de421.bsp，使第三体位置与 GM 同为 DE421。
            该内核缺失即报错，不静默降级。None（默认）保持原有
            de440s > de430 选择顺序，行为不变。

    Returns:
        实际加载的内核路径列表（调用方管理卸载）。

    Raises:
        FileNotFoundError: 目录内无可用行星历内核，或与显式指定星历对应的内核缺失。
    """
    kernel_dir = kernel_dir or default_kernel_dir()
    if datum is None:
        ephemeris_candidates = _DEFAULT_EPHEMERIS_KERNELS
    else:
        names = SPICEManager.datum_kernel_names(datum)
        if not names:
            raise ValueError(f"未知的星历基准（无偏好内核）: {datum}")
        # 显式指定星历时只用该星历的内核（同一 datum 的多个内核等价，如 de440/de440s）。
        # 不再追加其它 DE 系列，避免请求 DE421 却因文件缺失静默用 de440s，结果与请求不符。
        ephemeris_candidates = list(names)
    loaded: list[str] = []
    for name in ephemeris_candidates:
        path = os.path.join(kernel_dir, name)
        if os.path.exists(path):
            spice.load_kernel(path)
            loaded.append(path)
            break
    else:
        wanted = " 或 ".join(ephemeris_candidates)
        raise FileNotFoundError(
            f"行星历内核不存在（{wanted}）: {kernel_dir}"
            "（内核随仓库 git-lfs 入库，缺失时跑 make kernels 从 kernels/v2 包获取）"
        )
    for name in _BODY_FIXED_KERNELS:
        path = os.path.join(kernel_dir, name)
        if os.path.exists(path):
            spice.load_kernel(path)
            loaded.append(path)
    return loaded


class DesignKernelCache:
    """按批惰性加载一次设计内核，供族成员星历修正共享一个 SPICEManager。

    首次调用 :meth:`get` 时创建 ``SPICEManager`` 并加载设计内核，后续成员复用
    同一实例。这样 ``design_cr3bp_orbit_from_reference`` 无需在每个成员循环里
    重复 ``furnsh``，同时仍保持调用侧按需加载。
    """

    def __init__(self, kernel_dir: str | None = None) -> None:
        self._kernel_dir = kernel_dir
        self._spice: SPICEManager | None = None

    def get(self) -> SPICEManager:
        """返回已加载设计内核的共享管理器。"""
        if self._spice is None:
            spice = SPICEManager()
            load_design_kernels(spice, self._kernel_dir)
            self._spice = spice
        return self._spice


def _epoch_to_iso(epoch: Sequence[float] | str) -> str:
    """起始历元统一为 ISO UTC 字符串。接受 ``[年, 月, 日, 时, 分, 秒]`` 或字符串。"""
    if isinstance(epoch, str):
        return epoch
    parts = list(epoch)
    if len(parts) != 6:
        raise ValueError(f"epoch 必须为 6 分量 [年, 月, 日, 时, 分, 秒]，当前 {len(parts)} 个")
    y, mo, d, h, mi, s = parts
    return f"{int(y):04d}-{int(mo):02d}-{int(d):02d}T{int(h):02d}:{int(mi):02d}:{float(s):06.3f}"


def _cr3bp_orbit_for(
    sel: str,
    params: dict[str, float | int],
    dynamics: CR3BPDynamics,
    *,
    resonance_direction: str = "prograde",
    direction: str = "prograde",
) -> Orbit:
    """按规范化形状参数生成 CR3BP 周期轨道。"""
    if sel == "dro":
        return design_dro(params["amplitude"], dynamics=dynamics)
    if sel == "direct_prograde_orbit":
        return design_direct_prograde_orbit(params["amplitude"], dynamics=dynamics)
    if sel == "low_lunar_orbit":
        if direction == "retrograde":
            return design_dro(params["amplitude"], dynamics=dynamics)
        return design_direct_prograde_orbit(params["amplitude"], dynamics=dynamics)
    if sel == "resonant_orbit":
        return design_resonant_orbit(
            int(params["resonance_p"]),
            int(params["resonance_q"]),
            params.get("amplitude"),
            direction=resonance_direction,
            dynamics=dynamics,
        )
    if sel == "halo":
        return design_halo(int(params["collinear_point"]), params["amplitude"], dynamics=dynamics)
    if sel == "lyapunov":
        return design_lyapunov(
            int(params["collinear_point"]), params["amplitude"], dynamics=dynamics
        )
    if sel == "nrho":
        return design_nrho(
            int(params["collinear_point"]),
            int(params["north_south"]),
            params["perilune_height"],
            dynamics=dynamics,
        )
    if sel == "lissajous":
        return design_lissajous(
            int(params["collinear_point"]),
            params["amplitude_in"],
            params["amplitude_out"],
            params["phase_in"],
            params["phase_out"],
            dynamics=dynamics,
        )
    if sel == "axial":
        return design_axial(
            int(params["collinear_point"]),
            params["amplitude"],
            dynamics=dynamics,
        )
    if sel == "vertical":
        return design_vertical(
            int(params["collinear_point"]),
            params["amplitude"],
            dynamics=dynamics,
        )
    if sel in ("l4_short_period_orbit", "l5_short_period_orbit"):
        return design_short_period_orbit(
            4 if sel == "l4_short_period_orbit" else 5,
            params["amplitude"],
            dynamics=dynamics,
        )
    if sel in ("l4_long_period_orbit", "l5_long_period_orbit"):
        return design_long_period_orbit(
            4 if sel == "l4_long_period_orbit" else 5,
            params["amplitude"],
            dynamics=dynamics,
        )
    if sel in ("l4_horseshoe", "l5_horseshoe"):
        return design_horseshoe(
            4 if sel == "l4_horseshoe" else 5,
            params["amplitude"],
            dynamics=dynamics,
        )
    return design_triangular(
        4 if sel == "l4" else 5,
        params["amplitude_in"],
        params["amplitude_out"],
        params["phase_in"],
        params["phase_out"],
        dynamics=dynamics,
    )


def _build_design_force_model(
    spice: SPICEManager,
    perturbation: dict[str, int],
    *,
    earth_degree: int,
    moon_degree: int,
    dyb: list[float] | None,
) -> tuple[Any, EphemerisSystem, dict[str, Any], list[str]]:
    """构建设计流程的星历力模型，修正与长期预报共用同一份配置。

    ``perturbation`` 须是经 ``_resolve_design_perturbation`` 补齐的完整开关
    字典。返回 ``(ForceModel, EphemerisSystem, force_config, bodies)``。
    ``bodies`` 是星历预采样缓存需要注册的天体名单，含摄动体。
    """
    from ..forces import ForceModel
    from ..forces.force_mapping import perturbation_to_force_config

    sw = dict(perturbation)
    bodies = ["EARTH", "MOON"]
    if sw["sun_body"]:
        bodies.append("SUN")
    if sw["planets"]:
        bodies += ["MERCURY", "VENUS", "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE"]

    full_system = EphemerisSystem(bodies=bodies, spice=spice, origin="EARTH")
    full_system.coordinate_system = CoordinateSystem(
        axes=ICRSAxes(),
        origin=CelestialBodyOrigin(body="EARTH", spice=spice),
    )
    force_config = perturbation_to_force_config(
        perturbation, earth_degree=earth_degree, moon_degree=moon_degree, dyb=dyb
    )
    fm = ForceModel.from_config(force_config, full_system)
    fm.rtol = 1e-12
    fm.atol = 1e-12
    fm.max_step = 600.0
    return fm, full_system, force_config, bodies


def _dro_ephemeris_divergence_km(
    orbit_type: str,
    amplitude_km: float | None,
    ephemeris: EphemerisTable,
    characteristic_length_km: float,
) -> float | None:
    """返回 dro 长期星历超过有界性阈值的最大月距，未超过或非 dro 返回 None。

    会合系位置按逐点瞬时地月距离归一，这里乘固定的平均特征长度换算成 km，
    数值相对真实月心距的偏差在偏低约 5% 到偏高约 8% 之间，只用于与留有余量
    的阈值比较和结果叙述。"""
    if orbit_type != "dro" or amplitude_km is None or amplitude_km <= 0.0:
        return None
    synodic = np.asarray(ephemeris.synodic_position, dtype=float)
    if synodic.size == 0:
        return None
    moon_dist_km = np.linalg.norm(synodic - np.array([1.0, 0.0, 0.0]), axis=1) * float(
        characteristic_length_km
    )
    max_dist_km = float(moon_dist_km.max())
    if max_dist_km > DRO_EPHEMERIS_ESCAPE_FACTOR * float(amplitude_km):
        return max_dist_km
    return None


def _ephemeris_result_status(
    orbit_type: str,
    amplitude_km: float | None,
    ephemeris: EphemerisTable,
    characteristic_length_km: float,
    duration_day: float,
) -> tuple[ConvergenceState, FailureCause, str, ConvergenceState]:
    """判定 dro 长期星历有界性，返回结果三元组与传播阶段状态。

    星历修正的收敛判据只约束修正弧段内的拼接残差，不约束修正后首状态
    自由外推的长期行为。实测 150000 km 默认设计一年外推后逃逸到
    1.6e7 km，修正残差仍在容差内。200000 km 在 109 次迭代后一年月距
    保持在 313100 km 以内。月距最大值超过设计振幅的阈值时把结果置
    ``DIVERGED``/``DIVERGENCE_DETECTED``，让工具面响应携带失败状态，
    同时保留 ``UserWarning`` 供进程内调用方即时发现。
    """
    divergence_km = _dro_ephemeris_divergence_km(
        orbit_type, amplitude_km, ephemeris, characteristic_length_km
    )
    if divergence_km is None:
        return (
            ConvergenceState.CONVERGED,
            FailureCause.NONE,
            "任务完成",
            ConvergenceState.CONVERGED,
        )
    assert amplitude_km is not None
    message = (
        f"标称星历长期发散：外推 {duration_day:.1f} 天后与月心距离最大 {divergence_km:.0f} km，"
        f"超过设计振幅 {amplitude_km:.0f} km 的 {DRO_EPHEMERIS_ESCAPE_FACTOR:.0f} 倍"
        "（月距按平均特征长度近似换算）"
    )
    warnings.warn(
        message + "。修正残差达标只说明修正弧段连续，不代表长期星历有界。",
        UserWarning,
        stacklevel=3,
    )
    return (
        ConvergenceState.DIVERGED,
        FailureCause.DIVERGENCE_DETECTED,
        message,
        ConvergenceState.DIVERGED,
    )


def _propagate_design_ephemeris(
    fm: Any,
    initial_state: np.ndarray,
    t_span: tuple[float, float],
    t_eval: np.ndarray,
    sel: str,
) -> dict[str, Any]:
    """修正后首状态的长期传播，积分失败转成确定性领域错误。

    扩展缺失与符号缺失按 RustExtensionUnavailableError 原类型放行，保留
    make dev 指引，不降级成积分失败。步长崩溃等原生 RuntimeError（实测
    160000 km 的大振幅 dro）转成带 INTEGRATION_FAILED 的
    DesignNotConvergedError，进程内调用方拿到确定性领域错误。
    """
    try:
        return fm.propagate(
            initial_state,
            t_span,
            t_eval=t_eval,
            max_steps=2_000_000,
        )
    except RustExtensionUnavailableError:
        raise
    except RuntimeError as exc:
        raise DesignNotConvergedError(
            f"{sel} 星历长期传播失败：{exc}",
            cause=FailureCause.INTEGRATION_FAILED,
        ) from exc


def _states_on_grid(out: dict[str, Any], et_grid: np.ndarray, selection: str) -> np.ndarray:
    """把传播输出截断到时间网格长度，短于网格说明积分提前终止。

    ``ForceModel._prepare_t_eval`` 会在 t_eval 末尾自动追加 t_span 终点，
    因此输出可能比网格多 1 点。截断保证状态与时间网格逐点对齐，否则
    ``_build_ephemeris_table`` 的长度一致性断言会拒绝。
    """
    states = np.asarray(out["states"], dtype=float)
    if len(states) < len(et_grid):
        raise DesignNotConvergedError(
            f"{selection} 传播输出点数少于时间网格（积分提前终止）",
            cause=FailureCause.INTEGRATION_FAILED,
        )
    return states[: len(et_grid)]


def _build_ephemeris_table(
    spice: SPICEManager,
    syn_j2000: SynodicJ2000System,
    et0: float,
    et_grid: np.ndarray,
    states: np.ndarray,
) -> EphemerisTable:
    """把传播结果组装成文本格式星历表（UTC + GCRS + 地月会合系）。

    地月会合系为地心归一（月球在 +x 单位距离处，dro 轨道在该约定下
    关于 x=1 近似对称）。内部转换器输出质心归一（月球在
    1-mu），x 分量加 mu 平移对齐。
    """
    t_c = syn_j2000.cr3bp_system.characteristic_time
    assert t_c is not None
    # 位置/速度与时间网格必须逐点对齐：若把 propagate 自动追加的段终点
    # tf 拼进 states（位置数组比时间网格多出段数个点），
    # batch_j2000_to_synodic 按索引配对位置与旋转时刻，错位逐段累积导致
    # 会合系曲线一圈一圈偏离周期轨道。此断言防未来回归。
    if len(states) != len(et_grid):
        raise ValueError(
            f"星历状态点数 {len(states)} 与时间网格点数 {len(et_grid)} 不一致，位置与时间将错位"
        )
    t_syn = (et_grid - et0) / t_c
    synodic = syn_j2000.batch_j2000_to_synodic(states, t_syn, et0)[:, :3]
    synodic[:, 0] += syn_j2000.cr3bp_system.mu

    # ET 换算为 UTC 日历分量的批量计算由 Rust 实现（frame_convert.batch_et_to_utc_py），
    # 免去逐点 spiceypy.et2utc FFI 和 datetime.fromisoformat 字符串解析
    # （一年 8766 点的逐点 Python 循环）。
    from e2m2e.integrators import batch_et_to_utc_py, require_rust_extension

    require_rust_extension("batch_et_to_utc_py")
    y, mo, d, h, mi, s = batch_et_to_utc_py([float(x) for x in et_grid])
    year = np.asarray(y, dtype=int)
    month = np.asarray(mo, dtype=int)
    day = np.asarray(d, dtype=int)
    hour = np.asarray(h, dtype=int)
    minute = np.asarray(mi, dtype=int)
    second = np.asarray(s, dtype=float)

    return EphemerisTable(
        year=year,
        month=month,
        day=day,
        hour=hour,
        minute=minute,
        second=second,
        position_km=states[:, :3].copy(),
        velocity_mps=states[:, 3:] * 1000.0,
        synodic_position=synodic,
    )


def _moon_gcrs_states(times: np.ndarray) -> np.ndarray:
    """按同一时间网格批量取月球 GCRS 状态，供类别判定使用。"""
    from e2m2e.integrators import batch_body_states_py, require_rust_extension

    require_rust_extension("batch_body_states_py")
    moon = batch_body_states_py("MOON", "EARTH", [float(t) for t in times])
    return np.asarray(moon, dtype=float).reshape(-1, 6)


def _warn_if_orbit_class_differs(selection: str, measured: str | None) -> None:
    """实测类别与请求类型不同时告警，不改写实测结果。"""
    expected = _EXPECTED_ORBIT_CLASS.get(selection)
    if expected is None or measured == expected:
        return
    warnings.warn(
        f"{selection} 请求类别为 {expected}，传播后实测为 {measured!r}，响应保留实测类别",
        UserWarning,
        stacklevel=3,
    )


def _design_orbit_class(
    selection: str,
    states: np.ndarray,
    times: np.ndarray,
    moon_states: np.ndarray | None = None,
) -> str | None:
    """用同一时间网格的月球状态对传播星历做类别判定。"""
    from ..orbit_taxonomy import classify_orbit

    if moon_states is None:
        moon_states = _moon_gcrs_states(times)
    result = classify_orbit(
        states,
        times,
        frame="gcrs_km",
        moon_states=moon_states,
    )
    if result.status is not ConvergenceState.CONVERGED:
        warnings.warn(
            f"{selection} 轨道类别判定失败：{result.message}",
            UserWarning,
            stacklevel=2,
        )
        return None
    _warn_if_orbit_class_differs(selection, result.orbit_class)
    return result.orbit_class


def _design_elfo(
    request: _DesignRequest,
    spice: SPICEManager,
    kernel_dir: str,
    verbose: bool,  # noqa: ARG001
) -> OrbitDesignResult:
    """椭圆冻结轨道流程：由经典根数得到地心初值，做全摄动传播，再分析月心根数漂移。"""

    from ..forces import ForceModel
    from ..forces.force_mapping import perturbation_to_force_config  # noqa: I001
    from .frozen_orbit import (
        MU_MOON,
        R_MOON,
        _compute_drift,
        _extract_moon_centric_elements,
        _oe2cart,
    )

    # model_validator 已确保 elliptical_lunar_frozen_orbit 必填字段非 None
    assert request.semi_major_axis is not None
    assert request.inclination is not None
    assert request.arg_of_pericenter is not None
    assert request.perilune_height is not None
    assert request.duration is not None

    a = float(request.semi_major_axis)
    rp = R_MOON + float(request.perilune_height)
    e = 1.0 - rp / a
    i_deg = float(request.inclination)
    aop_deg = float(request.arg_of_pericenter)
    duration_sec = float(request.duration)
    output_step = float(request.output_step)
    perturbation = _resolve_design_perturbation(request.perturbation)

    epoch_iso = _epoch_to_iso(request.epoch)
    et0 = spice.utc_to_et(epoch_iso)

    # 力模型（与 CR3BP 流程相同）
    sw = dict(perturbation)
    bodies = ["EARTH", "MOON"]
    if sw["sun_body"]:
        bodies.append("SUN")
    if sw["planets"]:
        bodies += ["MERCURY", "VENUS", "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE"]
    full_system = EphemerisSystem(bodies=bodies, spice=spice, origin="EARTH")
    full_system.coordinate_system = CoordinateSystem(
        axes=ICRSAxes(),
        origin=CelestialBodyOrigin(body="EARTH", spice=spice),
    )
    force_config = perturbation_to_force_config(
        perturbation,
        earth_degree=request.earth_degree,
        moon_degree=request.moon_degree,
        dyb=request.dyb,
    )
    fm = ForceModel.from_config(force_config, full_system)
    fm.rtol = 1e-12
    fm.atol = 1e-12
    fm.max_step = 600.0

    # 初值：由月心根数换算为月心笛卡尔状态，再叠加月球地心状态
    moon_state = spice.get_body_state("MOON", et0, "J2000", "EARTH")
    seleno = _oe2cart(a, e, i_deg, 0.0, aop_deg, 0.0, MU_MOON)
    state0 = np.concatenate(
        [
            seleno[:3] + moon_state[:3],
            seleno[3:6] + moon_state[3:6],
        ]
    )

    # 传播
    et_end = et0 + duration_sec
    et_grid = et0 + np.arange(0.0, duration_sec + 0.5 * output_step, output_step)
    out = fm.propagate(state0, (et0, et_end), t_eval=et_grid, max_steps=5_000_000)
    states = _states_on_grid(out, et_grid, "elliptical_lunar_frozen_orbit")
    times = et_grid[: len(states)]

    # 月心根数提取与漂移统计
    moon_states = _moon_gcrs_states(times)
    moon_oe = _extract_moon_centric_elements(times, states, spice, moon_states=moon_states)
    drift = _compute_drift(moon_oe, times=times, output_step_sec=output_step)

    # 星历表（elliptical_lunar_frozen_orbit 仍输出地心惯性系 + 会合系，格式与 CR3BP 一致）
    system = earth_moon_system()
    syn_j2000 = SynodicJ2000System(cr3bp_system=system, spice=spice)
    ephemeris = _build_ephemeris_table(spice, syn_j2000, et0, et_grid, states)
    orbit_class = _design_orbit_class(
        "elliptical_lunar_frozen_orbit", states, times, moon_states=moon_states
    )

    return OrbitDesignResult(
        orbit_type="elliptical_lunar_frozen_orbit",
        epoch_utc=epoch_iso,
        duration_day=duration_sec / SECONDS_PER_DAY,
        output_step_sec=output_step,
        initial_state=state0,
        ephemeris=ephemeris,
        cr3bp_orbit=None,
        cr3bp_jacobi=float("nan"),
        correction=None,
        correction_method=None,
        force_config=force_config,
        stages=(
            StageRecord("initial_guess", applicable=False, executed=False, result_status=None),
            StageRecord(
                "ephemeris_correction", applicable=False, executed=False, result_status=None
            ),
            StageRecord(
                "propagation",
                applicable=True,
                executed=True,
                result_status=ConvergenceState.CONVERGED,
            ),
        ),
        drift_e=drift["drift_e"],
        drift_aop_deg=drift["drift_aop_deg"],
        drift_rp_km=drift["drift_rp_km"],
        secular_aop_rate_deg_per_year=drift["secular_aop_rate_deg_per_year"],
        moon_centric_elements=moon_oe,
        orbit_class=orbit_class,
    )


def _design_earth_orbit(
    request: _DesignRequest,
    spice: SPICEManager,
    kernel_dir: str,  # noqa: ARG001
    verbose: bool,  # noqa: ARG001
) -> OrbitDesignResult:
    """近地类别流程：由经典根数得到地心初值，做全摄动传播，再判定实测轨道类别。"""
    from .frozen_orbit import _oe2cart

    assert request.semi_major_axis is not None
    assert request.eccentricity is not None
    assert request.inclination is not None
    assert request.right_ascension_of_ascending_node is not None
    assert request.argument_of_perigee is not None
    assert request.true_anomaly is not None
    assert request.duration is not None

    selection = request.orbit_type
    semi_major_axis = float(request.semi_major_axis)
    eccentricity = float(request.eccentricity)
    inclination = float(request.inclination)
    raan = float(request.right_ascension_of_ascending_node)
    argument_of_perigee = float(request.argument_of_perigee)
    true_anomaly = float(request.true_anomaly)
    duration_sec = float(request.duration)
    output_step = float(request.output_step)
    perturbation = _resolve_design_perturbation(request.perturbation)

    epoch_iso = _epoch_to_iso(request.epoch)
    et0 = spice.utc_to_et(epoch_iso)
    state0 = _oe2cart(
        semi_major_axis,
        eccentricity,
        inclination,
        raan,
        argument_of_perigee,
        true_anomaly,
        float(Datum.DE421.earth_gm),
    )

    fm, _system, force_config, _bodies = _build_design_force_model(
        spice,
        perturbation,
        earth_degree=request.earth_degree,
        moon_degree=request.moon_degree,
        dyb=request.dyb,
    )
    et_end = et0 + duration_sec
    et_grid = et0 + np.arange(0.0, duration_sec + 0.5 * output_step, output_step)
    out = _propagate_design_ephemeris(fm, state0, (et0, et_end), et_grid, selection)
    states = _states_on_grid(out, et_grid, selection)

    system = earth_moon_system()
    syn_j2000 = SynodicJ2000System(cr3bp_system=system, spice=spice)
    ephemeris = _build_ephemeris_table(spice, syn_j2000, et0, et_grid, states)
    orbit_class = _design_orbit_class(selection, states, et_grid)

    return OrbitDesignResult(
        orbit_type=selection,
        epoch_utc=epoch_iso,
        duration_day=duration_sec / SECONDS_PER_DAY,
        output_step_sec=output_step,
        initial_state=state0,
        ephemeris=ephemeris,
        cr3bp_orbit=None,
        cr3bp_jacobi=float("nan"),
        correction=None,
        correction_method=None,
        force_config=force_config,
        stages=(
            StageRecord(
                "initial_guess",
                applicable=True,
                executed=True,
                result_status=ConvergenceState.CONVERGED,
            ),
            StageRecord(
                "ephemeris_correction", applicable=False, executed=False, result_status=None
            ),
            StageRecord(
                "propagation",
                applicable=True,
                executed=True,
                result_status=ConvergenceState.CONVERGED,
            ),
        ),
        orbit_class=orbit_class,
    )


def _resolve_dpo_duration(
    period: float, t_c: float, requested: float | None, label: str = "direct_prograde_orbit"
) -> float:
    """把 direct_prograde_orbit 或顺行低月轨的传播时长换算到圈数预算内（#841）。

    direct_prograde_orbit 的 segmented 修正把整条 tile 的节点全部作为自由变量组装正规方程，
    规模随圈数立方增长。主族单圈成员的周期随振幅从约 1.8 小时变到约 8 天
    量级，固定一年的时长在短周期成员上会展开成上百圈，实测无法完成。
    默认时长取 ``_DPO_DEFAULT_REVS`` 圈，显式请求超过 ``_DPO_MAX_REVS`` 圈
    时在参数层确定性拒绝，不进入打靶。边界与实测代价见 ``tuning`` 的常量
    注释。

    Args:
        period: 修正后的单圈周期（无量纲时间单位 TU）。
        t_c: 特征时间（秒）。
        requested: 调用方给出的时长（秒）。``None`` 表示用默认圈数。
        label: 报错消息里的族名，默认 direct_prograde_orbit，顺行低月轨传入本族名。

    Returns:
        解析后的传播时长（秒）。

    Raises:
        ValueError: 请求时长超过当前圈数上限。
    """
    period_sec = period * t_c
    max_sec = _DPO_MAX_REVS * period_sec
    if requested is None:
        return _DPO_DEFAULT_REVS * period_sec
    if requested > max_sec:
        raise ValueError(
            f"{label} 星历修正最多覆盖 {_DPO_MAX_REVS} 圈：单圈周期 "
            f"{period_sec / SECONDS_PER_DAY:.3f} 天，duration 上限 "
            f"{max_sec / SECONDS_PER_DAY:.2f} 天，当前请求 "
            f"{requested / SECONDS_PER_DAY:.2f} 天"
        )
    return float(requested)


def design_orbit(
    request: _DesignRequest,
    *,
    spice: SPICEManager | None = None,
    kernel_dir: str | None = None,
    verbose: bool = False,
) -> OrbitDesignResult:
    """设计标称轨道的完整流程（dro/direct_prograde_orbit/nrho/Halo/Lyapunov/Lissajous/L4/L5/Axial/resonant_orbit/.../elliptical_lunar_frozen_orbit/近地三类）。

    按 ``request.orbit_type`` 选择以下计算流程：

    - CR3BP 类型（dro/nrho/Halo/Lissajous/…）：先由 CR3BP 给出初猜，再做星历修正
      （多重打靶），最后做高精度长期预报。
    - L4/L5 三频李萨如（l4/l5）：三角点线性化三模态（短周期、长周期、
      垂直）一阶叠加初猜，面内振幅按约定均分给两个面内模态。三频不可约
      没有闭合周期目标，不做 CR3BP 微分修正，初猜直接交星历固定时刻
      多重打靶精化。
    - elliptical_lunar_frozen_orbit：由经典开普勒根数构造初值，做全摄动传播，再分析月心根数漂移。
    - 近地三类：由经典地球根数构造初值，做全摄动传播，再判定地心轨道类别。

    Args:
        request: 请求对象，即 ``orbit.OrbitDesignTaskRequest``（经 model_validator
            校验并填充默认值），或其他按结构满足 ``_DesignRequest`` 协议的对象。
        spice: 已加载内核的 ``SPICEManager``。缺省自动创建并加载。
        kernel_dir: SPICE 内核目录。
        verbose: 修正过程显示进度条。

    Returns:
        ``OrbitDesignResult`` （标称星历 + 收敛/漂移信息）。

    Raises:
        ValueError: 形状参数/任务参数超界。
        DesignNotConvergedError: 星历修正未收敛，或修正收敛后长期传播积分失败
            （cause 为 INTEGRATION_FAILED）。
    """
    sel = request.orbit_type
    direction = "prograde"
    if sel == "low_lunar_orbit":
        direction = str(getattr(request, "direction", None) or "prograde")
        if direction not in ("prograde", "retrograde"):
            raise ValueError(
                f"low_lunar_orbit direction 必须为 prograde 或 retrograde，当前 {direction!r}"
            )
    # 低月轨按方向复用 direct_prograde_orbit 或 dro 的星历修正与采样方式，其余族即自身。
    solver_type = sel
    if sel == "low_lunar_orbit":
        solver_type = "direct_prograde_orbit" if direction == "prograde" else "dro"
    if solver_type in SEGMENTED_CORRECTION_ORBIT_TYPES and request.correction_method != "segmented":
        raise ValueError(
            f"{sel} 属不稳定轨道族，correction_method 必须为 'segmented'，"
            f"当前 {request.correction_method!r}（请求未经校验层规范化）"
        )

    if spice is None:
        spice = SPICEManager()
        load_design_kernels(spice, kernel_dir)
    kernel_dir = kernel_dir or default_kernel_dir()

    # --- elliptical_lunar_frozen_orbit 流程 ---
    if sel == "elliptical_lunar_frozen_orbit":
        return _design_elfo(request, spice, kernel_dir, verbose)

    # --- 近地类别流程 ---
    if sel in _EARTH_ORBIT_TYPES:
        return _design_earth_orbit(request, spice, kernel_dir, verbose)

    # --- CR3BP 流程 ---
    params = _design_orbit_params(request)

    system = earth_moon_system()
    dynamics = CR3BPDynamics(system)
    characteristic_length_km = system.characteristic_length
    assert characteristic_length_km is not None
    resonance_direction = "prograde"
    if sel == "resonant_orbit":
        requested_direction = getattr(request, "resonance_direction", None)
        if requested_direction is not None:
            resonance_direction = requested_direction
    cr3bp_orbit = _cr3bp_orbit_for(
        sel,
        params,
        dynamics,
        resonance_direction=resonance_direction,
        direction=direction,
    )
    point = _design_libration_point(sel, params)
    if point is not None:
        cr3bp_orbit.parameters.setdefault("libration_point", point)
        if sel in ("l4", "l5") or sel.startswith(("l4_", "l5_")):
            cr3bp_orbit.parameters.setdefault("point", point)
        else:
            cr3bp_orbit.parameters.setdefault("collinear_point", point)
    return _design_cr3bp_orbit(
        request,
        cr3bp_orbit,
        sel=sel,
        solver_type=solver_type,
        direction=direction,
        resonance_direction=resonance_direction,
        params=params,
        amplitude_km=(float(params["amplitude"]) if params.get("amplitude") is not None else None),
        spice=spice,
        verbose=verbose,
    )


def _design_orbit_params(request: _DesignRequest) -> dict[str, float | int]:
    """读取请求对象上可用的 CR3BP 形状参数。"""
    attrs = (
        "amplitude",
        "phase",
        "collinear_point",
        "north_south",
        "perilune_height",
        "amplitude_in",
        "amplitude_out",
        "phase_in",
        "phase_out",
        "resonance_p",
        "resonance_q",
    )
    params: dict[str, float | int] = {}
    for attr in attrs:
        value = getattr(request, attr, None)
        if value is not None:
            params[attr] = value
    return params


def _design_libration_point(sel: str, params: dict[str, float | int]) -> int | None:
    """返回单轨设计类型对应的平动点编号。"""
    if sel in ("l4", "l5"):
        return int(sel[1])
    if sel.startswith("l4_"):
        return 4
    if sel.startswith("l5_"):
        return 5
    point = params.get("collinear_point")
    return None if point is None else int(point)


def design_cr3bp_orbit_from_reference(
    request: _DesignRequest,
    cr3bp_orbit: Orbit,
    *,
    orbit_type: str | None = None,
    spice: SPICEManager | DesignKernelCache | None = None,
    kernel_dir: str | None = None,
    verbose: bool = False,
    amplitude_km: float | None = None,
    phase: float = 0.0,
) -> OrbitDesignResult:
    """从已有 CR3BP 参考轨道执行星历修正与长期预报。

    供轨道族成员逐条修正复用。``request`` 提供公共时间窗口与高级设置，
    ``cr3bp_orbit`` 是保持原样的 CR3BP 参考轨道，``phase`` 相对成员首状态，
    缺省为 0 直接从成员首状态起算，不再套用单轨设计的族相位偏移。
    """
    sel = orbit_type or request.orbit_type
    direction = "prograde"
    if sel == "low_lunar_orbit":
        direction = str(getattr(request, "direction", None) or "prograde")
        if direction not in ("prograde", "retrograde"):
            raise ValueError(
                f"low_lunar_orbit direction 必须为 prograde 或 retrograde，当前 {direction!r}"
            )
    solver_type = sel
    if sel == "low_lunar_orbit":
        solver_type = "direct_prograde_orbit" if direction == "prograde" else "dro"
    if spice is None:
        spice = DesignKernelCache(kernel_dir).get()
    elif isinstance(spice, DesignKernelCache):
        spice = spice.get()
    params = _design_orbit_params(request)
    params["phase"] = phase
    if sel in ("lissajous", "l4", "l5"):
        orbit_parameters = getattr(cr3bp_orbit, "parameters", {}) or {}
        for key, orbit_key in (
            ("amplitude_in", "amplitude_in_km"),
            ("amplitude_out", "amplitude_out_km"),
            ("phase_in", "phase_in"),
            ("phase_out", "phase_out"),
        ):
            value = orbit_parameters.get(orbit_key)
            if value is not None:
                params[key] = value
        if orbit_parameters.get("collinear_point") is not None:
            params["collinear_point"] = int(orbit_parameters["collinear_point"])
    resonance_direction = "prograde"
    if sel == "resonant_orbit":
        resonance_direction = str(getattr(request, "resonance_direction", None) or "prograde")
    if amplitude_km is None:
        raw_amplitude = getattr(request, "amplitude", None)
        amplitude_km = float(raw_amplitude) if raw_amplitude is not None else None
    return _design_cr3bp_orbit(
        request,
        cr3bp_orbit,
        sel=sel,
        solver_type=solver_type,
        direction=direction,
        resonance_direction=resonance_direction,
        params=params,
        amplitude_km=amplitude_km,
        spice=spice,
        apply_phase_offset=False,
        verbose=verbose,
    )


def _initial_phase_time(
    sel: str,
    solver_type: str,
    phase: float,
    period: float,
    *,
    apply_phase_offset: bool,
) -> float:
    """返回星历修正起点相对 CR3BP 参考状态的相位时间。

    单轨设计保留 DRO/DPO 的远侧相位约定，从已有参考轨道修正时关闭该偏移，
    使 ``phase`` 直接相对成员首状态。
    """
    if sel in ("lissajous", "l4", "l5"):
        return 0.0
    phase_offset = (
        0.5 if apply_phase_offset and solver_type in ("dro", "direct_prograde_orbit") else 0.0
    )
    return ((phase + phase_offset) % 1.0) * period


def _resolve_reference_start_state(
    dynamics: Any,
    cr3bp_orbit: Orbit,
    *,
    sel: str,
    solver_type: str,
    phase: float,
    period: float,
    apply_phase_offset: bool,
) -> tuple[float, np.ndarray]:
    """从参考轨道取星历修正首状态，返回相位时间与状态。"""
    t0_syn = _initial_phase_time(
        sel,
        solver_type,
        phase,
        period,
        apply_phase_offset=apply_phase_offset,
    )
    if t0_syn > 0.0:
        state = np.asarray(dynamics.propagate_orbit_state_at_time(cr3bp_orbit, t0_syn), dtype=float)
    else:
        state = np.asarray(cr3bp_orbit.states[0], dtype=float)
    return t0_syn, state


def _design_cr3bp_orbit(
    request: _DesignRequest,
    cr3bp_orbit: Orbit,
    *,
    sel: str,
    solver_type: str,
    direction: str,
    resonance_direction: str,
    params: dict[str, float | int],
    amplitude_km: float | None,
    spice: SPICEManager,
    apply_phase_offset: bool = True,
    verbose: bool = False,
) -> OrbitDesignResult:
    """对给定 CR3BP 参考轨道执行星历修正与长期预报。"""
    output_step = float(request.output_step)
    perturbation = _resolve_design_perturbation(request.perturbation)
    earth_degree = request.earth_degree
    moon_degree = request.moon_degree
    dyb = request.dyb
    correction_method = request.correction_method
    correction_revolutions = request.correction_revolutions
    if solver_type in SEGMENTED_CORRECTION_ORBIT_TYPES and correction_method != "segmented":
        raise ValueError(
            f"{sel} 属不稳定轨道族，correction_method 必须为 'segmented'，"
            f"当前 {correction_method!r}（请求未经校验层规范化）"
        )
    system = earth_moon_system()
    dynamics = CR3BPDynamics(system)
    characteristic_length_km = system.characteristic_length
    assert characteristic_length_km is not None
    phase = float(params.get("phase", 0.0))
    jacobi = float(system.get_jacobi_constant(cr3bp_orbit.states[0]))

    # --- 由相位得到历元状态，采样 打靶节点，再转 J2000 ---
    assert cr3bp_orbit.period is not None
    period = float(cr3bp_orbit.period)
    t_c = system.characteristic_time
    assert t_c is not None
    # 传播时长在族行走返回后立即解析：direct_prograde_orbit 的圈数预算依赖修正后的单圈周期，
    # 超限请求先于 SynodicJ2000 转换、力模型构建与打靶被拒绝。
    if solver_type == "direct_prograde_orbit":
        duration_label = "direct_prograde_orbit" if sel == "direct_prograde_orbit" else "低月轨顺行"
        duration_sec = _resolve_dpo_duration(
            period, float(t_c), request.duration, label=duration_label
        )
    else:
        assert request.duration is not None  # model_validator 已填默认值
        duration_sec = float(request.duration)
    t0_syn, state0_syn = _resolve_reference_start_state(
        dynamics,
        cr3bp_orbit,
        sel=sel,
        solver_type=solver_type,
        phase=phase,
        period=period,
        apply_phase_offset=apply_phase_offset,
    )

    if sel == "lissajous" and cr3bp_orbit.states.shape[0] > 1:
        if float(cr3bp_orbit.times[-1]) < (correction_revolutions - 1e-9) * period:
            cr3bp_orbit = design_lissajous(
                int(params["collinear_point"]),
                params["amplitude_in"],
                params["amplitude_out"],
                params["phase_in"],
                params["phase_out"],
                dynamics=dynamics,
                n_periods=correction_revolutions,
            )
        t_patch_syn, state_patch_syn = _sample_patch_points_from_trajectory(
            cr3bp_orbit, period, correction_revolutions
        )
    else:
        t_patch_syn, state_patch_syn = _sample_patch_points(
            dynamics,
            state0_syn,
            period,
            correction_revolutions,
            sampling=_patch_sampling_for(solver_type),
            points_per_rev=_points_per_rev_for(solver_type),
        )

    epoch_iso = _epoch_to_iso(request.epoch)
    et0 = spice.utc_to_et(epoch_iso)
    syn_j2000 = SynodicJ2000System(cr3bp_system=system, spice=spice)
    state_patch_j2000 = syn_j2000.batch_synodic_to_j2000(
        states_syn=state_patch_syn, t_syn_arr=t_patch_syn, et0=et0
    )
    t_patch_j2000 = et0 + t_patch_syn * t_c

    # --- 力模型构建（修正 + 长期预报共用） ---
    fm, full_system, force_config, bodies = _build_design_force_model(
        spice,
        perturbation,
        earth_degree=earth_degree,
        moon_degree=moon_degree,
        dyb=dyb,
    )

    duration_day = duration_sec / SECONDS_PER_DAY
    et_grid = et0 + np.arange(0.0, duration_sec + 0.5 * output_step, output_step)

    if correction_method == "segmented":
        # --- segmented：论文式分段打靶拼接（默认方法）---
        # 整条 CR3BP 多圈 tile 先逐段独立转星历，再在远月点分层合并，最后逐段
        # 积分填满 et_grid。单点自由外推整个 duration 会发散，不可采用。
        from ..results import EphemerisCorrectionResult

        # 收集 Rust force 序列。跳过 RelativisticCorrection，与
        # ForceModel._STM_UNSUPPORTED_TYPES 一致：相对论修正的 STM
        # 雅可比尚未实现（compiled.rs `_ => Err`），放进打靶并行区无法
        # 积分 STM。注：sxform/spkezr 已使用星历缓存，若未来补
        # 雅可比，需同步注册 body/sxform 缓存键方可并入打靶。
        forces_py = []
        for entry in fm.list_forces():
            if not entry.enabled:
                continue
            if type(entry.force).__name__ == "RelativisticCorrection":
                continue
            spec = entry.force.to_rust_spec(full_system)
            if spec is not None:
                forces_py.append(spec)
        # 覆盖整条 duration 所需圈数（ceil 保证 et_grid 尾部有数据）
        n_rev = max(1, math.ceil(duration_sec / (period * t_c)))
        if sel == "lissajous" and cr3bp_orbit.states.shape[0] > 1:
            # 拟周期 Lissajous：重建覆盖 n_rev 圈的有界轨迹再插值采样
            if float(cr3bp_orbit.times[-1]) < (n_rev - 1e-9) * period:
                cr3bp_orbit = design_lissajous(
                    int(params["collinear_point"]),
                    params["amplitude_in"],
                    params["amplitude_out"],
                    params["phase_in"],
                    params["phase_out"],
                    dynamics=dynamics,
                    n_periods=n_rev,
                )
            t_patch_syn_n, state_patch_syn_n = _sample_patch_points_from_trajectory(
                cr3bp_orbit, period, n_rev
            )
        else:
            # 按 n_rev 圈重采样整条 tile（初猜）。采样策略按族覆盖
            # （见 _patch_sampling_for）：Halo 近月点加密，nrho 与其余族等时间。
            # direct_prograde_orbit 不稳定，使用 64 点/圈缩短单弧。
            t_patch_syn_n, state_patch_syn_n = _sample_patch_points(
                dynamics,
                state0_syn,
                period,
                n_rev,
                sampling=_patch_sampling_for(solver_type),
                points_per_rev=_points_per_rev_for(solver_type),
            )
        t_patch_j2000_n = et0 + t_patch_syn_n * t_c
        state_patch_j2000_n = syn_j2000.batch_synodic_to_j2000(
            states_syn=state_patch_syn_n, t_syn_arr=t_patch_syn_n, et0=et0
        )
        per_rev = len(t_patch_syn_n) // n_rev  # 每圈节点数（族策略下可能非 8）
        # 预采样星历缓存：打靶 + 逐段积分全程查三次样条表，不逐次调 cspice。
        # 这是 2 年 50 圈 × 每圈 8 节点 × 50 迭代打靶能算完的关键（否则
        # 每步每力跨界查 SPICE，量级不可接受，且并发下触发 DAFFRNOTFOUND）。
        # 帧对覆盖 GravityField 由 body-fixed 到 J2000 的变换（地月非球形需要）。
        # 潮汐扰动体对：effective_coefficients 查 (perturber, central_body)
        # 在 J2000 的位置 + (input_frame, "J2000") 帧旋转，合成 body-fixed
        # 位置。注册扰动体对确保 tide=1 下全程使用缓存、零 cspice FFI。
        # try/finally：缓存是进程级单例，用完必须清除避免污染后续调用。
        # 扰动体与中心天体的对应关系（与 Rust perturbers_for_body 一致）：
        #   EARTH 对应 [SUN, MOON]，MOON 对应 [EARTH]。
        _perturber_map = {"EARTH": ["SUN", "MOON"], "MOON": ["EARTH"]}
        _perturber_names = {p for b in bodies for p in _perturber_map.get(b.upper(), [])}
        # 合并：原 bodies + 扰动体中未包含的天体（如 SUN），
        # enable_ephem_cache 自动注册 (name, observer) + (name, SSB) + NAIF-ID 变体。
        _cache_bodies = list(dict.fromkeys([*bodies, *_perturber_names]))
        spice.enable_ephem_cache(
            _cache_bodies,
            float(et0) - float(period) * float(t_c),
            float(max(et_grid[-1], t_patch_j2000_n[-1])) + float(period) * float(t_c),
            dt=3600.0,
            observer="EARTH",
            frame_pairs=[("ITRF93", "J2000"), ("MOON_PA", "J2000")],
        )
        try:
            # 第 1 步段长（每组圈数）按族选择：见 segmented._revs_per_group_for。
            revs_per_group = _revs_per_group_for(solver_type, n_rev)
            try:
                t_patch_long, s_patch_long, max_residual = _design_apolune_segmented(
                    forces_py,
                    "EARTH",
                    t_patch_j2000_n,
                    state_patch_j2000_n,
                    revs_per_group,
                    per_rev,
                    max_iter=50,
                    tolerance=CORRECTION_TOL_KM,
                    var_time=solver_type not in _FIXED_TIME_ORBIT_TYPES,
                    verbose=verbose,
                )
            except DesignNotConvergedError:
                # nrho n_rev=2 的备用方案：9:2 贴月共振成员（近月高
                # ~1500 km）在 phase=0.5 下两段独立打靶后段间接口失配
                # ~10^2 km，合并层不收敛。改为单段 2 圈（无合并层）可收敛。
                # 反之 phase=0 端点单段不收敛、原路径可收敛，两种策略
                # 互补，按失败自动切换。仅限 n_rev=2（多圈单段长弧打靶
                # 另有收敛风险）。
                if sel != "nrho" or n_rev != 2 or revs_per_group >= n_rev:
                    raise
                t_patch_long, s_patch_long, max_residual = _design_apolune_segmented(
                    forces_py,
                    "EARTH",
                    t_patch_j2000_n,
                    state_patch_j2000_n,
                    n_rev,
                    per_rev,
                    max_iter=50,
                    tolerance=CORRECTION_TOL_KM,
                    var_time=solver_type not in _FIXED_TIME_ORBIT_TYPES,
                    verbose=verbose,
                )

            # 逐段积分填满 et_grid（由 Rust 的 propagate_segments_py 并发积分）：
            # 每段从修正后节点初值积分到下一节点。中间段
            # mask 用右开区间（段间接口处的整点只归后段），相邻段 t_eval 无重叠。
            # 最后一段闭区间、t_span 终点延伸到 et_grid 尾部。原因是打靶节点采样
            # 不含圈终点（endpoint=False），et_grid 尾部可能超出最后节点，
            # 右开会把尾部点排除在段外，星历缺尾段数据（长度断言报错）。
            # Rust 侧输出逐点对应 t_eval（不追加段终点），无需截断即可保证
            # states_dense 与 et_grid 严格对齐。
            seg_t0_list: list[float] = []
            seg_t1_list: list[float] = []
            seg_states_list: list[np.ndarray] = []
            t_eval_list: list[np.ndarray] = []
            for i in range(len(t_patch_long) - 1):
                seg_t0, seg_t1 = t_patch_long[i], t_patch_long[i + 1]
                is_last = i == len(t_patch_long) - 2
                if is_last:
                    mask = et_grid >= seg_t0 - 1e-6
                    seg_end = et_grid[-1]
                else:
                    mask = (et_grid >= seg_t0 - 1e-6) & (et_grid < seg_t1 - 1e-6)
                    seg_end = seg_t1
                t_eval_seg = et_grid[mask]
                if len(t_eval_seg) == 0:
                    continue
                seg_t0_list.append(float(seg_t0))
                seg_t1_list.append(float(seg_end))
                seg_states_list.append(s_patch_long[i])
                t_eval_list.append(t_eval_seg)
            if not seg_t0_list:
                raise DesignNotConvergedError(
                    "segmented 拼接未生成任何星历点",
                    cause=FailureCause.INTEGRATION_FAILED,
                )
            from e2m2e.integrators import propagate_segments_py

            states_dense = np.concatenate(
                [
                    np.asarray(seg_states, dtype=float)
                    for seg_states in propagate_segments_py(
                        "EARTH",
                        forces_py,
                        seg_t0_list,
                        seg_t1_list,
                        [list(map(float, s)) for s in seg_states_list],
                        [list(map(float, t)) for t in t_eval_list],
                        rtol=fm.rtol,
                    )
                ],
                axis=0,
            )
            # 右开区间下段间无重叠，无需去重。去重反而会掩蔽 mask 回归（若改回
            # 闭区间，段间接口处的重复点被删、长度恢复一致，长度断言失效）。
        finally:
            spice.disable_ephem_cache()

        correction = EphemerisCorrectionResult(
            status=ConvergenceState.CONVERGED,
            cause=FailureCause.NONE,
            message="收敛",
            iterations=0,
            max_residual=max_residual,
            residual_history=[],
            t_patch=t_patch_long,
            state_patch=s_patch_long,
        )
        ephemeris = _build_ephemeris_table(spice, syn_j2000, et0, et_grid, states_dense)
        status, cause, message, propagation_status = _ephemeris_result_status(
            solver_type, amplitude_km, ephemeris, float(characteristic_length_km), duration_day
        )

        return OrbitDesignResult(
            orbit_type=sel,
            epoch_utc=epoch_iso,
            duration_day=duration_day,
            output_step_sec=float(output_step),
            initial_state=np.asarray(s_patch_long[0], dtype=float),
            ephemeris=ephemeris,
            cr3bp_orbit=cr3bp_orbit,
            cr3bp_jacobi=jacobi,
            correction=correction,
            correction_method=correction_method,
            force_config=force_config,
            status=status,
            cause=cause,
            message=message,
            stages=_design_stages(propagation_status=propagation_status),
        )

    # --- 稳定轨道路径（dro 等）：Rust 多重打靶（速度加权）+ 长期预报 ---
    # 不稳定族（halo/nrho/direct_prograde_orbit）已由请求校验层规范化为 segmented，不会到达此路径。
    # Rust 打靶 + vel_weight（=pos_tol/vel_tol）：速度项加权后在容差尺度
    # 与位置可比，LM 才真正把速度跳变压到 <= 0.01 m/s，修正解落在拟周期轨道上，
    # 稳定轨道自由外推有界（不加权则位置项单边主导，产出速度跳变数十 m/s
    # 的断弧）。同时全程预制星历表（cspice 缓存）代替逐次 FFI。
    if correction_method not in ("two_level", "standard", "rust"):
        raise ValueError(
            "correction_method 需为 segmented / two_level / standard / rust，"
            f"当前 {correction_method!r}"
        )
    from e2m2e.integrators import multiple_shooting_correct_py as _msc

    from ..results import EphemerisCorrectionResult

    forces_py = []
    for entry in fm.list_forces():
        if not entry.enabled:
            continue
        if type(entry.force).__name__ == "RelativisticCorrection":
            continue
        spec = entry.force.to_rust_spec(full_system)
        if spec is not None:
            forces_py.append(spec)
    _perturber_map = {"EARTH": ["SUN", "MOON"], "MOON": ["EARTH"]}
    _perturber_names = {p for b in bodies for p in _perturber_map.get(b.upper(), [])}
    _cache_bodies = list(dict.fromkeys([*bodies, *_perturber_names]))
    # var_time 打靶会把节点时间当自由变量，迭代中可把节点移到 patch 区间之外
    # （实测可前移 ~20h）。cache 上下界各留 1 周期余量，避免越界报错。
    _cache_margin = float(period) * float(t_c)
    spice.enable_ephem_cache(
        _cache_bodies,
        float(min(et0, t_patch_j2000[0])) - _cache_margin,
        float(max(et_grid[-1], t_patch_j2000[-1])) + _cache_margin,
        dt=3600.0,
        observer="EARTH",
        frame_pairs=[("ITRF93", "J2000"), ("MOON_PA", "J2000")],
    )
    try:
        # 上限按族取：dro 需容纳 200000 km 的 109 次慢收敛尾部，未覆盖的
        # 族用通用上限。见 tuning.TWO_LEVEL_MAX_ITER_BY_ORBIT_TYPE。
        _ms_max_iter = TWO_LEVEL_MAX_ITER_BY_ORBIT_TYPE.get(solver_type, TWO_LEVEL_MAX_ITER)
        result = _msc(
            forces_py,
            "EARTH",
            list(t_patch_j2000),
            [list(map(float, x)) for x in state_patch_j2000],
            var_time=solver_type not in _FIXED_TIME_ORBIT_TYPES,
            fix_first_node=False,
            fixed_node_mask=None,
            max_iter=_ms_max_iter,
            tolerance=CORRECTION_TOL_KM,
            rtol=1e-10,
            vel_weight=CORRECTION_VEL_WEIGHT,
        )
        if result.status is not ConvergenceState.CONVERGED:
            raise DesignNotConvergedError(
                f"{sel} 星历修正（Rust 多重打靶）未收敛：迭代 {result.iterations} 次，"
                f"位置残差 {result.position_residual:.3e} km，"
                f"速度残差 {result.velocity_residual:.3e} km/s",
                status=result.status,
                cause=result.cause,
            )
        t0_corr = float(result.t_patch[0])
        out = _propagate_design_ephemeris(
            fm,
            np.asarray(result.state_patch[0], dtype=float),
            (min(t0_corr, et0), float(et_grid[-1])),
            et_grid,
            sel,
        )
    finally:
        spice.disable_ephem_cache()

    correction = EphemerisCorrectionResult(
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="收敛",
        iterations=int(result.iterations),
        max_residual=float(result.max_residual),
        residual_history=[float(x) for x in result.residual_history],
        t_patch=np.asarray(result.t_patch, dtype=float),
        state_patch=np.asarray(result.state_patch, dtype=float),
        velocity_residual=float(result.velocity_residual),
        velocity_residual_history=[float(result.velocity_residual)],
    )
    ephemeris = _build_ephemeris_table(
        spice, syn_j2000, et0, et_grid, np.asarray(out["states"], dtype=float)
    )
    status, cause, message, propagation_status = _ephemeris_result_status(
        solver_type, amplitude_km, ephemeris, float(characteristic_length_km), duration_day
    )

    return OrbitDesignResult(
        orbit_type=sel,
        epoch_utc=epoch_iso,
        duration_day=duration_day,
        output_step_sec=float(output_step),
        initial_state=np.asarray(result.state_patch[0], dtype=float),
        ephemeris=ephemeris,
        cr3bp_orbit=cr3bp_orbit,
        cr3bp_jacobi=jacobi,
        correction=correction,
        correction_method=correction_method,
        force_config=force_config,
        status=status,
        cause=cause,
        message=message,
        stages=_design_stages(propagation_status=propagation_status),
    )
