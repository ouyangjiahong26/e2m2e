"""研究结果文件的数据类与 npz 读写（#1003）。

四类结果文件的数据类在这里定义一次：参考轨道 :class:`ReferenceOrbit`、长期准 Floquet
变换 B(t) :class:`LongTermB`、环面 :class:`Torus` 与六参数表征 :class:`SixParameter`。
字段显式声明，npz 字段映射由各数据类的 ``arrays()`` 与 ``from_arrays()`` 给出，manifest
的校验和由 :mod:`scripts.research.dro_model.manifest` 负责。

数据类只描述结果文件，不含传播、拟合与求解。参考轨道的牛顿迭代与分块延拓记录作为
构造诊断随 :class:`ReferenceOrbit` 携带，从 npz 读回时为空或取预设值。
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, fields
from typing import Any

import numpy as np

from scripts.research.dro_model.errors import ProductFileError

__all__ = [
    "LONG_TERM_B_PRODUCT",
    "MAX_FUNCTION_EVALUATIONS",
    "REFERENCE_ORBIT_PRODUCT",
    "SIX_PARAMETER_PRODUCT",
    "SYNC_APPLICABLE_KM",
    "TORUS_PRODUCT",
    "BlockExtension",
    "CharacterizationParameters",
    "ExampleResult",
    "ExtensionHistory",
    "GuessSettings",
    "LongTermB",
    "NewtonIteration",
    "PhysicalScales",
    "QpfitResult",
    "ReferenceOrbit",
    "ReferenceOrbitPreset",
    "SixParameter",
    "Torus",
    "TorusWindow",
]

#: 参考轨道结果文件名。
REFERENCE_ORBIT_PRODUCT = "reference_orbit.npz"
#: 长期准 Floquet 变换的结果文件名。
LONG_TERM_B_PRODUCT = "long_term_b.npz"
#: 环面结果文件名。
TORUS_PRODUCT = "torus.npz"
#: 六参数结果文件名。
SIX_PARAMETER_PRODUCT = "six_parameter.npz"

#: 每次 Levenberg-Marquardt 求解的函数求值上限，取研究包 MaxFunctionEvaluations。
#: 研究包另设 MaxIterations 400，scipy 的 ``lm`` 方法只有 ``max_nfev`` 一个预算，
#: 它是否计入雅可比的差分求值随 scipy 版本而变，所以按函数求值数给足预算，
#: 收敛由容差与长期准 Floquet 变换 B(t) 的验收判定负责。
MAX_FUNCTION_EVALUATIONS = 100_000
#: 同步映射的适用上限，沿轨偏移超过此值改用匹配模式，km。
SYNC_APPLICABLE_KM = 50.0


@dataclass(frozen=True)
class GuessSettings:
    """变步长初值猜测的设置。

    Attributes:
        rtol: 相对容差。
        atol: 绝对容差。
        max_step: 最大步长，TU。
    """

    rtol: float
    atol: float
    max_step: float


@dataclass(frozen=True, eq=False)
class ReferenceOrbitPreset:
    """参考轨道预设：ET 0 的地心 J2000 初值与研究包给出的研究记录。

    Attributes:
        name: 预设名。
        x0: ET 0 的地心 J2000 状态，LU 与 LU/TU。
        nu_p: 面内自由模态频率猜测，rad/TU。
        nu_v: 面外自由模态频率猜测，rad/TU。
        mean_moon_distance_km: 研究给出的平均月心距，km。
        expect: 研究包 ``dm_presets`` 记录的研究记录，属 ADR 0055 的结果性数值，只作
            人工对照，不进断言。
    """

    name: str
    x0: np.ndarray
    nu_p: float
    nu_v: float
    mean_moon_distance_km: float
    expect: Mapping[str, float | tuple[float, ...]]


@dataclass(frozen=True)
class NewtonIteration:
    """一次牛顿迭代的诊断量。

    Attributes:
        iteration: 迭代序号，从 1 起。
        max_position_defect_km: 节点位置缺陷的最大值，km。
        max_velocity_defect_m_s: 节点速度缺陷的最大值，m/s。
        max_defect: 节点缺陷范数的最大值，位置与速度合在一起取范数，单位 LU 与 LU/TU 混用。
        max_correction_km: 本次迭代施加的位置修正的最大值，km。收敛后不再修正，取 0。
        seconds: 本次迭代耗时，s。
    """

    iteration: int
    max_position_defect_km: float
    max_velocity_defect_m_s: float
    max_defect: float
    max_correction_km: float
    seconds: float


@dataclass(frozen=True)
class BlockExtension:
    """分块延拓中一块的诊断量。

    Attributes:
        direction: 延拓方向，1 向未来，-1 向过去。
        block: 该方向上的块序号，从 1 起，分多次调用延拓时接着已有块编号。
        start_index: 块内锚定节点（已有解的一端）在目标网格上的下标。
        end_index: 本块延拓到的节点下标。
        end_et_s: 本块末节点的历元，s。
        iterations: 牛顿迭代的遍数。每遍先复核缺陷，未达标且未到上限时施加一次修正。
        max_defect: 末一遍的块内节点连续性缺陷的最大值。
        tolerance: 块内节点连续性缺陷的收敛判据。
        converged: 末一遍的最大缺陷是否低于块内判据。
        guess: 块内初值猜测的变步长积分设置。
        workers: 本块使用的进程数，1 表示不建进程池。
        seconds: 本块耗时，s。
    """

    direction: int
    block: int
    start_index: int
    end_index: int
    end_et_s: float
    iterations: int
    max_defect: float
    tolerance: float
    converged: bool
    guess: GuessSettings
    workers: int
    seconds: float


@dataclass(frozen=True)
class ExtensionHistory:
    """分块延拓的设置与逐块诊断。

    Attributes:
        years_back: 目标窗口向过去延伸的年数。
        years_fwd: 目标窗口向未来延伸的年数。
        block_years: 末一次调用的每块年数。
        blocks: 逐块诊断，先向未来延拓，后向过去延拓。分多次调用延拓时保留此前的块。
    """

    years_back: float
    years_fwd: float
    block_years: float
    blocks: tuple[BlockExtension, ...]


@dataclass(frozen=True, eq=False)
class ReferenceOrbit:
    """由分块锚定多重打靶求得的参考轨道。

    Attributes:
        preset: 构造所用的预设。
        x0: ET 0 的地心 J2000 初值。
        node_et: 节点历元，s，形状 ``(M,)``。
        node_states: 节点状态，形状 ``(M, 6)``。
        anchor_index: 锚定节点（ET -0.5 天）的下标。
        defects: 末一遍的节点连续性缺陷 ``F_j(x_j) - x_{j+1}``，形状 ``(M-1, 6)``。
        history: 牛顿迭代历史。
        tolerance: 收敛判据，节点连续性缺陷的最大范数。
        converged: 末一遍的最大缺陷是否低于收敛判据。
        sample_et: 0.5 天采样的历元，s，形状 ``(4(M-1)+1,)``。
        sample_states: 采样状态，形状 ``(4(M-1)+1, 6)``。
        sample_axes: 采样时刻的旋转系 ``C = [e_x e_y e_z]``，形状 ``(4(M-1)+1, 3, 3)``。
        moon_relative_position: 月心旋转系位置 ``C^T (r - r_M)``，LU，形状 ``(4(M-1)+1, 3)``。
        moon_relative_velocity: 月心旋转系速度 ``C^T (v - v_M)``，LU/TU，形状
            ``(4(M-1)+1, 3)``。
        stm_rotating: 段内 0.5、1、1.5、2 天处换到旋转系的 STM，形状 ``(M-1, 4, 6, 6)``。
        segment_symplectic_defect: 各段末 STM 的辛缺陷 ``||Phi^T J Phi - J||_F``，形状
            ``(M-1,)``。
        extension: 分块延拓的设置与逐块诊断。一次性构造的轨道为 None。
    """

    preset: ReferenceOrbitPreset
    x0: np.ndarray
    node_et: np.ndarray
    node_states: np.ndarray
    anchor_index: int
    defects: np.ndarray
    history: tuple[NewtonIteration, ...]
    tolerance: float
    converged: bool
    sample_et: np.ndarray
    sample_states: np.ndarray
    sample_axes: np.ndarray
    moon_relative_position: np.ndarray
    moon_relative_velocity: np.ndarray
    stm_rotating: np.ndarray
    segment_symplectic_defect: np.ndarray
    extension: ExtensionHistory | None = None

    @property
    def node_count(self) -> int:
        """节点数。"""
        return int(self.node_et.size)

    def arrays(self) -> dict[str, np.ndarray]:
        """npz 结果文件的字段。"""
        return {
            "node_et": self.node_et,
            "node_states": self.node_states,
            "defects": self.defects,
            "sample_et": self.sample_et,
            "sample_states": self.sample_states,
            "sample_axes": self.sample_axes,
            "moon_relative_position": self.moon_relative_position,
            "moon_relative_velocity": self.moon_relative_velocity,
            "stm_rotating": self.stm_rotating,
            "segment_symplectic_defect": self.segment_symplectic_defect,
            "x0": np.asarray(self.x0, dtype=float),
            "anchor_index": np.asarray(self.anchor_index),
            "tolerance": np.asarray(self.tolerance),
            "converged": np.asarray(self.converged),
        }

    @classmethod
    def from_arrays(
        cls,
        data: Any,
        *,
        preset: ReferenceOrbitPreset,
        anchor_index: int | None = None,
        tolerance: float | None = None,
        converged: bool | None = None,
    ) -> ReferenceOrbit:
        """由 npz 数组读回参考轨道。

        #1003 之前的结果文件没有 ``x0``、``anchor_index``、``tolerance`` 与 ``converged``
        四个标量。缺 ``x0`` 时取预设的初值，缺 ``anchor_index`` 时按节点网格上跨过
        ET 0 的一对节点定出。收敛判据与收敛标记必须由调用方按 manifest 的
        ``convergence`` 节给出，读旧结果文件时不能假定它已收敛。迭代历史与分块延拓记录
        不写入 npz，读回时为空。

        Args:
            data: ``numpy.load`` 读出的 npz 数据。
            preset: 构造该轨道的预设，提供名称与研究记录。
            anchor_index: 锚定节点下标，给出时优先于 npz 与推导值。
            tolerance: 收敛判据，npz 没有该字段时使用。
            converged: 是否收敛，npz 没有该字段时使用。

        Returns:
            参考轨道。

        Raises:
            ProductFileError: npz 缺少必需的网格字段，或 npz 没有收敛判据与标记而
                调用方也没有给出。
        """
        node_et = _require(data, "node_et")
        if anchor_index is None:
            anchor_index = _anchor_index(node_et, data)
        if "tolerance" in data:
            tolerance = float(data["tolerance"])
        elif tolerance is None:
            raise ProductFileError(
                "参考轨道结果文件没有 tolerance，需按 manifest 的 convergence 节给出。"
            )
        if "converged" in data:
            converged = bool(data["converged"])
        elif converged is None:
            raise ProductFileError(
                "参考轨道结果文件没有 converged，需按 manifest 的 convergence 节给出。"
            )
        return cls(
            preset=preset,
            x0=np.asarray(data["x0"], dtype=float) if "x0" in data else np.asarray(preset.x0),
            node_et=node_et,
            node_states=_require(data, "node_states"),
            anchor_index=int(anchor_index),
            defects=_require(data, "defects"),
            history=(),
            tolerance=float(tolerance),
            converged=bool(converged),
            sample_et=_require(data, "sample_et"),
            sample_states=_require(data, "sample_states"),
            sample_axes=_require(data, "sample_axes"),
            moon_relative_position=_require(data, "moon_relative_position"),
            moon_relative_velocity=_require(data, "moon_relative_velocity"),
            stm_rotating=_require(data, "stm_rotating"),
            segment_symplectic_defect=_require(data, "segment_symplectic_defect"),
        )


@dataclass(frozen=True, eq=False)
class LongTermB:
    """长期准 Floquet 变换 B(t)、常数标准形与诊断量。

    Attributes:
        b0: 选取后的 B(0)，形状 ``(6, 6)``。
        d: 选取后的常数标准形，形状 ``(6, 6)``。
        kappa: 剪切系数。
        nu_p: 面内椭圆频率，rad/TU。
        nu_v: 面外椭圆频率，rad/TU。
        theta: 选取参数，形状 ``(24,)``。
        ratio: 起始变换的比值 ``r = |B0(:,2)| / |B0(:,1)|``。
        lambda0: 平衡规范的尺度。
        stride: 选取用的节点步长。
        select_window: 选取窗口，单位年，``(起点, 终点)``，缺省取整条节点链的跨度。
        node_et: 节点历元，s，形状 ``(M,)``。
        sample_et: 采样历元，s，形状 ``(4(M-1)+1,)``。
        node_b: 节点上的 B，形状 ``(M, 6, 6)``。
        sample_b: 0.5 天采样上的 B，形状 ``(4(M-1)+1, 6, 6)``。
        sample_states: 采样状态，地心 J2000，形状 ``(4(M-1)+1, 6)``。
        anchor_index: ET -0.5 天的节点下标。
        continuity: 节点递推的相对 Frobenius 缺陷，形状 ``(M-1,)``。
        symplectic: 采样上 ``B^T J B - J_s`` 的 Frobenius 范数，形状 ``(4(M-1)+1,)``。
        normalized_defect: 采样上按列范数外积归一的辛缺陷最大元素，形状 ``(4(M-1)+1,)``。
        node_defect: 节点上 ``B^T J B - J_s`` 的最大元素误差。
        sample_defect: 采样上 ``B^T J B - J_s`` 的最大元素误差。
        cost0: 选取前节点上 ``||B||_F^2`` 的均值。
        cost_stage1: 第一级选取后的均值。
        cost1: 第二级选取后的均值。
        lm_evaluations: 四次 Levenberg-Marquardt 求解各自的函数求值数。
        lm_status: 四次求解各自的终止状态，取 scipy 的状态码，0 表示达到函数求值上限。
        stm_defect_before: 投影前段内 STM 辛缺陷的最大值。
        stm_defect_after: 投影后段内 STM 辛缺陷的最大值。
        max_evaluations: 选取时每次 Levenberg-Marquardt 求解的函数求值上限。
    """

    b0: np.ndarray
    d: np.ndarray
    kappa: float
    nu_p: float
    nu_v: float
    theta: np.ndarray
    ratio: float
    lambda0: float
    stride: int
    select_window: tuple[float, float]
    node_et: np.ndarray
    sample_et: np.ndarray
    node_b: np.ndarray
    sample_b: np.ndarray
    sample_states: np.ndarray
    anchor_index: int
    continuity: np.ndarray
    symplectic: np.ndarray
    normalized_defect: np.ndarray
    node_defect: float
    sample_defect: float
    cost0: float
    cost_stage1: float
    cost1: float
    lm_evaluations: tuple[int, ...]
    lm_status: tuple[int, ...]
    stm_defect_before: float
    stm_defect_after: float
    max_evaluations: int = MAX_FUNCTION_EVALUATIONS

    def arrays(self) -> dict[str, np.ndarray]:
        """npz 结果文件的字段，按数据类的字段逐一写出。"""
        return {name: np.asarray(getattr(self, name)) for name in FIELDS}

    @classmethod
    def from_arrays(
        cls,
        data: Any,
        *,
        select_window: tuple[float, float] | None = None,
    ) -> LongTermB:
        """由 npz 数组读回长期准 Floquet 变换 B(t)。

        #992 的第一版结果文件没有 ``select_window`` 字段，调用方按节点跨度给出
        ``select_window`` 补齐。第一版的乘积本来就按整条节点链统计，语义不变。

        Args:
            data: ``numpy.load`` 读出的 npz 数据。
            select_window: ``select_window`` 缺失时的补齐值，单位年。

        Returns:
            长期准 Floquet 变换 B(t)。

        Raises:
            ProductFileError: npz 缺字段，或 ``select_window`` 缺失且没有补齐值。
        """
        values = {name: data[name] for name in FIELDS if name in data}
        missing = [name for name in FIELDS if name not in values]
        # max_evaluations 有数据类缺省值，select_window 可以由调用方补齐。
        missing = [name for name in missing if name not in ("max_evaluations", "select_window")]
        if missing:
            raise ProductFileError(
                f"长期准 Floquet 变换 B(t) 结果文件缺字段：{'、'.join(missing)}。"
            )
        for name in _LONG_TERM_B_FLOATS:
            values[name] = float(values[name])
        for name in ("stride", "anchor_index", "max_evaluations"):
            if name in values:
                values[name] = int(values[name])
        if "select_window" in values:
            values["select_window"] = tuple(float(item) for item in values["select_window"])
        elif select_window is not None:
            values["select_window"] = tuple(float(item) for item in select_window)
        else:
            raise ProductFileError(
                "长期准 Floquet 变换 B(t) 结果文件没有 select_window，调用方也没有给补齐值。"
            )
        for name in ("lm_evaluations", "lm_status"):
            values[name] = tuple(int(item) for item in values[name])
        return cls(**values)


@dataclass(frozen=True, eq=False)
class QpfitResult:
    """一个窗口、一个分量的拟周期拟合结果。

    Attributes:
        m: 各条谱线的 ``m``，形状 ``(n,)``。
        k: 各条谱线的四个 ``k``，形状 ``(n, 4)``。
        omega: 各条谱线的频率 ``m*wD + k.we``，rad/TU，形状 ``(n,)``。
        order: 各条谱线的阶数 ``m + |k|_1``，形状 ``(n,)``。
        w_d: 精修基频，rad/TU。
        a_phase: 精修后的内相位多项式系数 ``a_p``，形状 ``(phase_deg - 1,)``。
        tm: 窗口半宽 ``max |tau|``，TU。
        pois_deg: 基频谱线 Poisson 项的次数。
        we: 精修后的四个外频，rad/TU。
        beta_e: 固定的二次项系数，rad/TU^2。
        tc: 窗口中心时刻，TU。
        c0: 常数项，形状 ``(nc,)``。
        cos_coef: 各条谱线的余弦系数 ``C``，形状 ``(n, nc)``。
        sin_coef: 各条谱线的正弦系数 ``S``，形状 ``(n, nc)``。
        poisson: 基频谱线 Poisson 项系数，形状 ``(2*pois_deg, nc)``。
        history: 逐批历史，列为谱线数、最大相对残差与累计秒数。
        rms: 各列残差的均方根，形状 ``(nc,)``。
        sig: 各列去掉均值后的均方根，形状 ``(nc,)``。
        ray: 窗口的瑞利分辨率，rad/TU。
        n_skip: 找不到格点候选的峰数。
        resid: 各列残差，形状 ``(N, nc)``。从结果文件读回时为 None。
    """

    m: np.ndarray
    k: np.ndarray
    omega: np.ndarray
    order: np.ndarray
    w_d: float
    a_phase: np.ndarray
    tm: float
    pois_deg: int
    we: np.ndarray
    beta_e: np.ndarray
    tc: float
    c0: np.ndarray
    cos_coef: np.ndarray
    sin_coef: np.ndarray
    poisson: np.ndarray
    history: np.ndarray
    rms: np.ndarray
    sig: np.ndarray
    ray: float
    n_skip: int
    resid: np.ndarray | None = None


@dataclass(frozen=True, eq=False)
class TorusWindow:
    """环面在一个窗口上的拟合结果。

    Attributes:
        tc: 窗口中心时刻，TU。
        center_years: 窗口中心，年。
        in_plane: 面内拟合，列为 x、y、vx、vy。
        vertical: 面外拟合，列为 z、vz。
        sample_count: 窗口内的采样数。
        year_start: 窗口内最早的采样年数。
        year_end: 窗口内最晚的采样年数。
        rms_km: 三维位置残差的均方根，km。
        max_km: 三维位置残差的最大值，km。
        max_km_inner: 去掉窗口两端各 2.5 年后的三维位置残差最大值，km。
        rms_km_z: z 向位置残差的均方根，km。
    """

    tc: float
    center_years: float
    in_plane: QpfitResult
    vertical: QpfitResult
    sample_count: int
    year_start: float
    year_end: float
    rms_km: float
    max_km: float
    max_km_inner: float
    rms_km_z: float

    @property
    def in_plane_lines(self) -> int:
        """面内拟合的谱线数。"""
        return int(self.in_plane.m.size)

    @property
    def vertical_lines(self) -> int:
        """面外拟合的谱线数。"""
        return int(self.vertical.m.size)


@dataclass(frozen=True, eq=False)
class Torus:
    """参考轨道的拟周期环面表示。

    Attributes:
        tag: 参考轨道名。
        we: 研究包记录的四个外频（``core/dm_constants``），rad/TU。各窗口的拟合从
            IERS 2003 的变率出发精修，结果在各自的拟合结果里。
        lu: 长度单位，km。
        tu: 时间单位，s。
        half_years: 窗口半宽，年。
        omega_d: 长窗口精修基频，rad/TU。
        windows: 各窗口的拟合结果，按给定顺序。
    """

    tag: str
    we: np.ndarray
    lu: float
    tu: float
    half_years: float
    omega_d: float
    windows: tuple[TorusWindow, ...]

    @property
    def centers(self) -> tuple[float, ...]:
        """各窗口中心的年数。"""
        return tuple(window.center_years for window in self.windows)

    def window_index(self, t: np.ndarray | float) -> np.ndarray:
        """时刻 ``t`` 所用的窗口下标。

        取中心最近的一个窗口，两个中心等距时取靠前的窗口。

        Args:
            t: 时刻，TU，自 J2000 起。

        Returns:
            形状 ``(nt,)`` 的整型数组。
        """
        t = np.asarray(t, dtype=float).reshape(-1)
        centers = np.array([window.tc for window in self.windows])
        return np.argmin(np.abs(t[:, None] - centers[None, :]), axis=1)

    def arrays(self) -> dict[str, np.ndarray]:
        """npz 结果文件的字段：全局量加各窗口的 ``w<i>_`` 前缀字段。"""
        arrays: dict[str, np.ndarray] = {
            "tag": np.asarray(self.tag),
            "we": self.we,
            "lu": np.asarray(self.lu),
            "tu": np.asarray(self.tu),
            "half_years": np.asarray(self.half_years),
            "omega_d": np.asarray(self.omega_d),
        }
        for index, window in enumerate(self.windows):
            prefix = f"w{index}_"
            arrays.update(
                {
                    prefix + "tc": np.asarray(window.tc),
                    prefix + "center_years": np.asarray(window.center_years),
                    prefix + "sample_count": np.asarray(window.sample_count),
                    prefix + "year_start": np.asarray(window.year_start),
                    prefix + "year_end": np.asarray(window.year_end),
                    prefix + "rms_km": np.asarray(window.rms_km),
                    prefix + "max_km": np.asarray(window.max_km),
                    prefix + "max_km_inner": np.asarray(window.max_km_inner),
                    prefix + "rms_km_z": np.asarray(window.rms_km_z),
                }
            )
            for short, attribute in _TORUS_COMPONENTS:
                fit = getattr(window, attribute)
                arrays.update(
                    {prefix + name: value for name, value in _fit_arrays(fit, short).items()}
                )
        return arrays

    @classmethod
    def from_arrays(cls, data: Any) -> Torus:
        """由 npz 数组读回环面，窗口数按 ``w<i>_tc`` 键推断。

        Args:
            data: ``numpy.load`` 读出的 npz 数据。

        Returns:
            环面表示。

        Raises:
            ProductFileError: 没有任何窗口字段。
        """
        keys = set(_keys(data))
        indices = sorted(
            int(name[1 : name.index("_")])
            for name in keys
            if name.startswith("w") and name.endswith("_tc") and name[1 : name.index("_")].isdigit()
        )
        if not indices:
            raise ProductFileError("环面结果文件没有任何窗口字段。")
        windows = tuple(
            TorusWindow(
                tc=float(data[f"w{index}_tc"]),
                center_years=float(data[f"w{index}_center_years"]),
                in_plane=_fit_from_arrays(data, f"w{index}_", "ip"),
                vertical=_fit_from_arrays(data, f"w{index}_", "vt"),
                sample_count=int(data[f"w{index}_sample_count"]),
                year_start=float(data[f"w{index}_year_start"]),
                year_end=float(data[f"w{index}_year_end"]),
                rms_km=float(data[f"w{index}_rms_km"]),
                max_km=float(data[f"w{index}_max_km"]),
                max_km_inner=float(data[f"w{index}_max_km_inner"]),
                rms_km_z=float(data[f"w{index}_rms_km_z"]),
            )
            for index in indices
        )
        return cls(
            tag=str(data["tag"].item()),
            we=data["we"],
            lu=float(data["lu"]),
            tu=float(data["tu"]),
            half_years=float(data["half_years"]),
            omega_d=float(data["omega_d"]),
            windows=windows,
        )


@dataclass(frozen=True)
class PhysicalScales:
    """六参数坐标到物理量的换算系数。

    Attributes:
        c_theta: 单位 q1 的沿轨相位，rad。
        c_theta_rel_resid_median: ``b1`` 与 ``c_theta dK/dtheta`` 的相对残差中位数。
        c_theta_rel_resid_max: 同一相对残差的最大值。
        s_a: 单位沿轨相位的沿轨偏移，km/rad。
        s_r: 单位 p1 的尺寸偏差，km。
        tangent_mean_radial: ``rhat . b1`` 的时间平均，km，规范不变时为零。
        k_p: 单位 sqrt(2I) 的面内模态位置振幅，km。
        k_v: 单位 sqrt(2I) 的面外模态位置振幅，km。
        kappa: 长期准 Floquet 变换 B(t) 的剪切系数。
        omega_d: 环面第一个窗口的面内精修基频，rad/TU。
    """

    c_theta: float
    c_theta_rel_resid_median: float
    c_theta_rel_resid_max: float
    s_a: float
    s_r: float
    tangent_mean_radial: float
    k_p: float
    k_v: float
    kappa: float
    omega_d: float


@dataclass(frozen=True)
class CharacterizationParameters:
    """参考轨道邻域一个状态的六参数表征。

    Attributes:
        z: 六参数坐标，B 的列序 (q1, p1, q2, p2, q3, p3)，形状 ``(6,)``。
        x: 同一坐标按平动点代码的顺序 (q1, q2, q3, p1, p2, p3)，形状 ``(6,)``。
        q1: 沿轨相位坐标。
        p1: 尺寸坐标。
        ip: 面内作用量。
        thp: 面内角，rad，取值 ``[0, 2 pi)``。
        iv: 面外作用量。
        thv: 面外角，rad，取值 ``[0, 2 pi)``。
        d_theta: 沿轨相位偏移，rad。
        d_s: 沿轨偏移，km。
        d_r: 尺寸偏差，km。
        a_p: 面内模态的位置振幅，km，均方根值。
        a_v: 面外模态的位置振幅，km，均方根值。
        mode: 变换模式，``"sync"`` 或 ``"matched"``。
        tau: 匹配模式的时间平移 ``dTheta / omega_d``，TU，同步模式为零。
        q1_residual: 匹配模式的 ``|q1~|`` 残差，同步模式为零。
    """

    z: np.ndarray
    x: np.ndarray
    q1: float
    p1: float
    ip: float
    thp: float
    iv: float
    thv: float
    d_theta: float
    d_s: float
    d_r: float
    a_p: float
    a_v: float
    mode: str
    tau: float = 0.0
    q1_residual: float = 0.0

    @property
    def sync_applicable(self) -> bool:
        """同步映射是否在适用范围内，即沿轨偏移小于 :data:`SYNC_APPLICABLE_KM`。"""
        return self.mode == "sync" and abs(self.d_s) < SYNC_APPLICABLE_KM


@dataclass(frozen=True)
class ExampleResult:
    """一个模式的示例：构造参数、状态、读回参数与两个方向的往返误差。

    Attributes:
        mode: 变换模式，``"sync"`` 或 ``"matched"``。
        t: 示例时刻，TU。
        target: 构造状态所用的参数。
        state: 参数到状态得到的地心 J2000 状态，km 与 km/s。
        recovered: 由状态读回的参数。
        params_relative_error: 参数到状态再到参数，六个参数的归一化最大误差。
            线性分量按 1 km 的绝对下限折算，角度误差按 2 pi 取环差后乘模态振幅，
            同样按 1 km 归一化。
        state_position_error_km: 状态到参数再到状态的位置误差，km。
    """

    mode: str
    t: float
    target: CharacterizationParameters
    state: np.ndarray
    recovered: CharacterizationParameters
    params_relative_error: float
    state_position_error_km: float


@dataclass(frozen=True, eq=False)
class SixParameter:
    """六参数表征的结果文件：物理换算系数与各模式的示例。

    Attributes:
        scales: 六参数坐标到物理量的换算系数。
        examples: 各模式的示例，按给定顺序。
    """

    scales: PhysicalScales
    examples: tuple[ExampleResult, ...]

    def arrays(self) -> dict[str, np.ndarray]:
        """npz 结果文件的字段：换算系数加各示例的 ``e<i>_`` 前缀字段。"""
        arrays: dict[str, np.ndarray] = {
            name: np.asarray(getattr(self.scales, name)) for name in _SCALES_FIELDS
        }
        for index, example in enumerate(self.examples):
            prefix = f"e{index}_"
            arrays.update(
                {f"{prefix}target_{k}": v for k, v in _parameters_arrays(example.target).items()}
            )
            arrays.update(
                {
                    f"{prefix}recovered_{k}": v
                    for k, v in _parameters_arrays(example.recovered).items()
                }
            )
            arrays.update(
                {
                    f"{prefix}t": np.asarray(example.t),
                    f"{prefix}state": example.state,
                    f"{prefix}params_relative_error": np.asarray(example.params_relative_error),
                    f"{prefix}state_position_error_km": np.asarray(example.state_position_error_km),
                }
            )
        return arrays

    @classmethod
    def from_arrays(cls, data: Any) -> SixParameter:
        """由 npz 数组读回六参数表征，示例数按 ``e<i>_t`` 键推断。

        Args:
            data: ``numpy.load`` 读出的 npz 数据。

        Returns:
            换算系数与各示例。

        Raises:
            ProductFileError: 换算系数缺字段。
        """
        missing = [name for name in _SCALES_FIELDS if name not in data]
        if missing:
            raise ProductFileError(f"六参数结果文件缺换算系数：{'、'.join(missing)}。")
        scales = PhysicalScales(**{name: float(data[name]) for name in _SCALES_FIELDS})
        indices = sorted(
            int(name[1 : name.index("_")])
            for name in _keys(data)
            if name.startswith("e") and name.endswith("_t") and name[1 : name.index("_")].isdigit()
        )
        examples = tuple(cls._example_from_arrays(data, index) for index in indices)
        return cls(scales=scales, examples=examples)

    @staticmethod
    def _example_from_arrays(data: Any, index: int) -> ExampleResult:
        """由 npz 数组读回一个示例。"""
        prefix = f"e{index}_"
        return ExampleResult(
            mode=str(data[f"{prefix}target_mode"].item()),
            t=float(data[f"{prefix}t"]),
            target=_parameters_from_arrays(data, f"{prefix}target_"),
            state=data[f"{prefix}state"],
            recovered=_parameters_from_arrays(data, f"{prefix}recovered_"),
            params_relative_error=float(data[f"{prefix}params_relative_error"]),
            state_position_error_km=float(data[f"{prefix}state_position_error_km"]),
        )


#: :class:`LongTermB` 的字段名，结果文件按它逐字段读写。
FIELDS = tuple(field.name for field in fields(LongTermB))
#: :class:`PhysicalScales` 的字段名。
_SCALES_FIELDS = tuple(field.name for field in fields(PhysicalScales))
#: 从 npz 读回时要转成浮点数的长期准 Floquet 变换 B(t) 的字段。
_LONG_TERM_B_FLOATS = (
    "kappa",
    "nu_p",
    "nu_v",
    "ratio",
    "lambda0",
    "node_defect",
    "sample_defect",
    "cost0",
    "cost_stage1",
    "cost1",
    "stm_defect_before",
    "stm_defect_after",
)
#: 环面窗口里各分量在 npz 里的前缀。
_TORUS_COMPONENTS = (("ip", "in_plane"), ("vt", "vertical"))


def _keys(data: Any) -> list[str]:
    """npz 文件对象或普通字典的键。"""
    return list(data.files) if hasattr(data, "files") else list(data.keys())


def _require(data: Any, name: str) -> np.ndarray:
    """取 npz 的必需字段，缺失时报错。"""
    if name not in data:
        raise ProductFileError(f"结果文件缺字段 {name}。")
    return data[name]


def _anchor_index(node_et: np.ndarray, data: Any) -> int:
    """锚定节点下标：优先取 npz 字段，缺省按跨过 ET 0 的一对节点定出。"""
    if "anchor_index" in data:
        return int(data["anchor_index"])
    after = np.flatnonzero(node_et > 0.0)
    if after.size:
        return int(after[0]) - 1
    return int(np.argmin(np.abs(node_et)))


def _fit_arrays(fit: QpfitResult, prefix: str) -> dict[str, np.ndarray]:
    """一个分量拟合结果的 npz 数组。"""
    return {
        f"{prefix}_m": fit.m,
        f"{prefix}_k": fit.k,
        f"{prefix}_omega": fit.omega,
        f"{prefix}_order": fit.order,
        f"{prefix}_w_d": np.asarray(fit.w_d),
        f"{prefix}_a_phase": fit.a_phase,
        f"{prefix}_tm": np.asarray(fit.tm),
        f"{prefix}_pois_deg": np.asarray(fit.pois_deg),
        f"{prefix}_we": fit.we,
        f"{prefix}_beta_e": fit.beta_e,
        f"{prefix}_c0": fit.c0,
        f"{prefix}_cos_coef": fit.cos_coef,
        f"{prefix}_sin_coef": fit.sin_coef,
        f"{prefix}_poisson": fit.poisson,
        f"{prefix}_history": fit.history,
        f"{prefix}_rms": fit.rms,
        f"{prefix}_sig": fit.sig,
        f"{prefix}_ray": np.asarray(fit.ray),
        f"{prefix}_n_skip": np.asarray(fit.n_skip),
    }


def _fit_from_arrays(data: Any, window_prefix: str, prefix: str) -> QpfitResult:
    """按 npz 数组读回一个分量的拟合结果，不含残差。"""
    key = f"{window_prefix}{prefix}"
    return QpfitResult(
        m=data[f"{key}_m"],
        k=data[f"{key}_k"],
        omega=data[f"{key}_omega"],
        order=data[f"{key}_order"],
        w_d=float(data[f"{key}_w_d"]),
        a_phase=data[f"{key}_a_phase"],
        tm=float(data[f"{key}_tm"]),
        pois_deg=int(data[f"{key}_pois_deg"]),
        we=data[f"{key}_we"],
        beta_e=data[f"{key}_beta_e"],
        tc=float(data[f"{window_prefix}tc"]),
        c0=data[f"{key}_c0"],
        cos_coef=data[f"{key}_cos_coef"],
        sin_coef=data[f"{key}_sin_coef"],
        poisson=data[f"{key}_poisson"],
        history=data[f"{key}_history"],
        rms=data[f"{key}_rms"],
        sig=data[f"{key}_sig"],
        ray=float(data[f"{key}_ray"]),
        n_skip=int(data[f"{key}_n_skip"]),
    )


def _parameters_arrays(params: CharacterizationParameters) -> dict[str, np.ndarray]:
    """一组六参数的 npz 数组。"""
    return {
        "z": params.z,
        "x": params.x,
        "q1": np.asarray(params.q1),
        "p1": np.asarray(params.p1),
        "ip": np.asarray(params.ip),
        "thp": np.asarray(params.thp),
        "iv": np.asarray(params.iv),
        "thv": np.asarray(params.thv),
        "d_theta": np.asarray(params.d_theta),
        "d_s": np.asarray(params.d_s),
        "d_r": np.asarray(params.d_r),
        "a_p": np.asarray(params.a_p),
        "a_v": np.asarray(params.a_v),
        "mode": np.asarray(params.mode),
        "tau": np.asarray(params.tau),
        "q1_residual": np.asarray(params.q1_residual),
    }


def _parameters_from_arrays(data: Any, prefix: str) -> CharacterizationParameters:
    """由 npz 数组读回一组六参数。"""
    return CharacterizationParameters(
        z=np.asarray(data[f"{prefix}z"]),
        x=np.asarray(data[f"{prefix}x"]),
        q1=float(data[f"{prefix}q1"]),
        p1=float(data[f"{prefix}p1"]),
        ip=float(data[f"{prefix}ip"]),
        thp=float(data[f"{prefix}thp"]),
        iv=float(data[f"{prefix}iv"]),
        thv=float(data[f"{prefix}thv"]),
        d_theta=float(data[f"{prefix}d_theta"]),
        d_s=float(data[f"{prefix}d_s"]),
        d_r=float(data[f"{prefix}d_r"]),
        a_p=float(data[f"{prefix}a_p"]),
        a_v=float(data[f"{prefix}a_v"]),
        mode=str(data[f"{prefix}mode"].item()),
        tau=float(data[f"{prefix}tau"]),
        q1_residual=float(data[f"{prefix}q1_residual"]),
    )
