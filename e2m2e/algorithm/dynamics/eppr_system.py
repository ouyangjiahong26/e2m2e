"""EPPR（星历脉动旋转）系统：与 CR3BP 相同的无量纲单位，加星历驱动的帧量。

``EPPRSystem`` 与 ``EPPRDynamics`` 构成 ADR 0027 模型阶梯里新的一级：状态与
CR3BP 同为无量纲（时间单位 t_c、长度单位 lstar），但坐标系为真实星历
驱动的 EPPR（x_hat 由地球指向月球、z_hat 瞬时轨道角动量、长度尺度 = 瞬时地月距离 d(t)）。
主星固定在 EPPR 无量纲 (-mu,0,0) 与 (1-mu,0,0)，帧量与各天体的 GM 由
``EPPRFrameModel`` 从同一星历查询路径供给。

帧量推导复用 ``algorithm/coordinate/eppr_frame.py``（该模块不 import dynamics，
无环）。
"""

from __future__ import annotations

from collections.abc import Sequence

from ...data.constants import Datum
from ...data.templates.enums import ReferenceFrame, UnitSystem
from ..coordinate.eppr_frame import EPPRFrameModel
from .cr3bp_system import CR3BPSystem
from .system import System


class EPPRSystem(System):
    """Earth-Moon EPPR 系统（星历脉动旋转系，无量纲）。

    第三体（默认太阳）只进入 ``EPPRDynamics`` 的直接引力项，位置与 GM 由帧量模型
    给出，配置为空时方程退回两主星模型。

    两主星的 GM 与第三体同源，都取已加载星历内核的基准（ADR 0048 决策 1），由
    帧量模型经 ``SPICEManager.get_gm`` 给出，运动方程按 ``t_c^2/lstar^3`` 换算成
    无量纲系数。``mu`` 只决定两主星的无量纲位置与质心偏移，不随内核改变。默认内核
    de440s 的 GM 取自 DE440，与 CR3BP 的 DE421 基准并存时两主星无量纲 GM 之和不再是
    1，相对差 -1.6e-8。不带 SPICE 的合成帧量模型没有星历 GM，两主星退回 ``1 - mu``
    与 ``mu``。

    不实现 ``get_body_position``（基类约定：非星历系统不提供，调用抛
    ``NotImplementedError``）：EPPR 状态下主／次天体固定于无量纲 (-mu,0,0) 与
    (1-mu,0,0)，且返回值会是 EPPR 无量纲量而非 ``EphemerisSystem`` 的 km 单位，
    仓内亦无调用方。

    不暴露 ``primary_radius_km`` / ``secondary_radius_km``：EPPR 的长度单位是瞬时
    地月距离 d(t)，静态 km 半径没有固定的无量纲对应，``Dynamics`` 的碰撞终止
    （按特征尺度静态归一）在此帧下不成立。``propagate(collision_detection=True)``
    会以“须先注入 body-radius”明确报错，而不是给出尺度错误的碰撞面。
    """

    def __init__(
        self,
        cr3bp_system: CR3BPSystem,
        spice=None,
        et0: float = 0.0,
        *,
        frame_model: EPPRFrameModel | None = None,
        third_bodies: Sequence[str] | None = None,
    ) -> None:
        """初始化 EPPR 系统。

        Args:
            cr3bp_system: 提供 mu、特征尺度与天体名的 CR3BP 系统。
            spice: ``SPICEManager``。``frame_model`` 未给出时必填（否则
                ``TypeError``）。
            et0: 参考历元 SPICE ET 秒（无量纲时间 tau = 0 对应时刻）。
            frame_model: 显式帧量模型（测试注入合成星历用）。给出时第三体由该
                模型确定。
            third_bodies: 纳入直接引力的第三体名称，默认太阳。空序列回到两主星
                模型。

        Raises:
            TypeError: 同时给出 ``frame_model`` 与 ``third_bodies``。
            ValueError: ``third_bodies`` 含主星或次星。
        """
        if frame_model is None:
            if spice is None:
                raise TypeError("EPPRSystem 需要 spice，或显式提供 frame_model")
            if third_bodies is not None:
                primaries = {
                    str(cr3bp_system.primary_body).upper(),
                    str(cr3bp_system.secondary_body).upper(),
                }
                invalid = sorted({str(name).upper() for name in third_bodies} & primaries)
                if invalid:
                    raise ValueError(
                        f"third_bodies 不能包含主星或次星：{', '.join(invalid)}，"
                        "它们已由两主星引力项表示"
                    )
            frame_model = EPPRFrameModel(
                spice,
                cr3bp_system.mu,
                third_bodies=("SUN",) if third_bodies is None else third_bodies,
            )
        elif third_bodies is not None:
            raise TypeError("传入 frame_model 时第三体由帧量模型确定，不能再传 third_bodies")

        self.cr3bp_system = cr3bp_system
        self.spice = spice
        self.et0 = float(et0)
        self.frame_model = frame_model

    @property
    def third_bodies(self) -> tuple[str, ...]:
        """纳入直接引力的第三体名称，由帧量模型确定。"""
        return self.frame_model.third_bodies

    # ---- System 抽象接口 ----

    @property
    def frame(self) -> ReferenceFrame:
        """EPPR 星历脉动旋转框架。"""
        return ReferenceFrame.EPPR

    @property
    def unit_system(self) -> UnitSystem:
        """与 CR3BP 一致的无量纲单位。"""
        return UnitSystem.DIMENSIONLESS

    def gravitational_parameter(self, body: str) -> float:
        """获取两主星的无量纲引力参数，与运动方程使用的值一致。

        Args:
            body: ``"primary"`` 或 ``"secondary"``。

        Returns:
            无量纲引力参数。帧量模型带 SPICE 时取已加载星历内核的 GM 乘
            ``t_c^2/lstar^3``，与运动方程使用的值一致，否则为 CR3BP 约定的 ``1 - mu``
            与 ``mu``。

        Raises:
            ValueError: ``body`` 不是 ``"primary"`` 或 ``"secondary"``。
        """
        names = ("primary", "secondary")
        if body not in names:
            raise ValueError(f"EPPR 系统的 body 须为 'primary' 或 'secondary'，得到 {body!r}")
        primaries_gm = self.frame_model.primaries_gm()
        if primaries_gm is None:
            return self.cr3bp_system.gravitational_parameter(body)
        scale = self.characteristic_time**2 / self.characteristic_length**3
        return primaries_gm[names.index(body)] * scale

    # ---- 委托属性 ----

    @property
    def mu(self) -> float:
        """质量参数 mu，只决定两主星的无量纲位置与质心偏移，不随星历内核改变。"""
        return self.cr3bp_system.mu

    @property
    def primary_body(self) -> str:
        """主天体名称。"""
        return self.cr3bp_system.primary_body

    @property
    def secondary_body(self) -> str:
        """次天体名称。"""
        return self.cr3bp_system.secondary_body

    @property
    def characteristic_time(self) -> float:
        """特征时间 t_c (s)。未设置时改用 ``Datum.DE421.char_time_s``。"""
        characteristic_time = self.cr3bp_system.characteristic_time
        if characteristic_time is None:
            return float(Datum.DE421.char_time_s)
        return float(characteristic_time)

    @property
    def characteristic_length(self) -> float:
        """特征长度 lstar (km)。未设置时改用 ``Datum.DE421.char_length_km``。"""
        characteristic_length = self.cr3bp_system.characteristic_length
        if characteristic_length is None:
            return float(Datum.DE421.char_length_km)
        return float(characteristic_length)
