"""ECOM 光压模型（DFH 兼容 9 系数 DYB 参数化）。

ECOM（Empirical CODE Orbit Model）将光压加速度分解到 D（太阳到航天器
方向）、Y、B（D×Y）三轴，每个方向用常量+周期项展开。本实现取 Y 为轨道
法向 ``normalize(r×v)``，不引入姿态输入，因此 Y 不是实际帆板法向。

DFH 的 DYB 9 系数含义：
- dyb[0] = 等效面质比 (m^2/kg)
- dyb[1:5] = D 方向周期项（cos(u), sin(u), cos(2u), sin(2u)）
- dyb[5:7] = Y 方向（cos(u), sin(u)）
- dyb[7:9] = B 方向（常量, cos(u)）

幅角 u 取 ``u = atan2(r·b, r·d)``，r 为传播原点到航天器的位置，d 与 b
为 D 与 B 向量。B = D×Y 不归一化，r·b 与 r·d 都随 D 在轨道面内的投影
同比例缩放，因此 u 是 D 的面内投影到 r 的有符号夹角，覆盖 -pi 到 pi。
u 为零表示 r 落在 D 的面内投影方向，u 为 pi 表示反向，cos(u) 在相隔半轨
的两点反号。太阳方向与轨道面法向重合时 B 为零，u 没有唯一定义，实现取
u = 0，B 分量贡献为零，加速度保持有限。r 与 v 平行时轨道法向无定义，
Y 按垂直 D 的固定坐标轴回退。正 dyb[0] 沿 D 给出背离太阳的加速度。

外部 ECOM 系数换算
------------------

标准 ECOM 取 D_std 为航天器到太阳的单位向量，Y 为帆板轴，
B_std = unit(D_std × Y)，系数是绝对加速度。D 方向按
D0 + D1 cos(u) + D2 sin(u) + D3 cos(2u) + D4 sin(2u) 展开，Y 方向按
Y0 + Y1 cos(u) + Y2 sin(u) 展开，B 方向按 B0 + B1 cos(u) + B2 sin(u)
展开。本仓取 D = -D_std，Y 为轨道法向，B = D×Y。若外部 Y 也取轨道法向，
则 B = -k B_std，其中 k = |D×Y|。设 P_eff 为全光照下按日心距平方反比
缩放的辐射压，a0 = P_eff * dyb[0]，D 与 a0 取同一单位（建议 m/s^2），
则在同一相位口径下

    dyb[0] = -D0 / P_eff
    dyb[1] = -D1 / a0
    dyb[2] = -D2 / a0
    dyb[3] = -D3 / a0
    dyb[4] = -D4 / a0
    dyb[5] = Y1 / a0
    dyb[6] = Y2 / a0
    dyb[7] = -B0 / (a0 * k)
    dyb[8] = -B1 / (a0 * k)

标准 ECOM 的 Y0 常数项、B 的 sin(u) 项与高于 2u 的 D 项在本仓没有对应
位置，不能表示。标准 ECOM 的 Y 是帆板轴且与 D 正交，本仓 Y 是轨道法向，
两者一般不垂直，换算只在外部也按轨道法向给出 Y 与 B 系数时成立。外部
拟合若按标准纬度幅角给出系数，要先统一相位原点再套用上式。

算例：1 AU 全光照，太阳位于轨道面内使 k = 1，默认参考辐照度
1367 W/m^2，P_eff 约 4.56e-6 N/m^2。取标准系数 D0 = -1.0e-7、
D1 = 2.0e-8、D2 = -1.0e-8、Y1 = 1.0e-8、B0 = 1.0e-8，单位 m/s^2，
得 dyb[0] = 0.0219，a0 = 1.0e-7 m/s^2，
dyb = [0.0219, -0.2, 0.1, 0, 0, 0.1, 0, -0.1, 0]。

当仅 dyb[0] 非零时，模型退化为标准 cannonball SRP。

加速度计算全部由 Rust 编译路径承载（``("ecom_srp", dyb, shadow_bodies,
shadow_radii, reference_irradiance)`` 力元组，
``crates/e2m2e-forces/src/forces/ecom.rs``），Python 侧不保留参考实现。
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt

from .physical_model import PhysicalModel

if TYPE_CHECKING:
    from ..dynamics.system import System
    from .shadow import ConicalShadowModel


class EcomSolarRadiationPressure(PhysicalModel):
    """ECOM 光压模型（DFH 兼容 9 系数 DYB 参数化）。

    Args:
        dyb: DYB 系数列表（长度 9）。
            - dyb[0] = 等效面质比 (m^2/kg)
            - dyb[1:5] = D 方向周期项（cos(u), sin(u), cos(2u), sin(2u)）
            - dyb[5:7] = Y 方向（cos(u), sin(u)）
            - dyb[7:9] = B 方向（常量, cos(u)）
        shadow: 阴影模型（注入）。``None`` 表示全光照（flux_factor 恒为 1）。
        reference_irradiance_w_m2: 1 AU 参考太阳辐照度，单位 W/m^2。
            ``None`` 表示使用项目常量（当前由 1367 W/m^2 派生）。
    """

    def __init__(
        self,
        dyb: list[float],
        shadow: ConicalShadowModel | None = None,
        *,
        reference_irradiance_w_m2: float | None = None,
    ) -> None:
        if len(dyb) != 9:
            raise ValueError(f"dyb must have 9 elements, got {len(dyb)}")
        self._dyb = [float(v) for v in dyb]
        self._shadow = shadow
        if reference_irradiance_w_m2 is not None:
            reference_irradiance_w_m2 = float(reference_irradiance_w_m2)
            if not math.isfinite(reference_irradiance_w_m2) or reference_irradiance_w_m2 <= 0.0:
                raise ValueError("reference_irradiance_w_m2 must be positive and finite")
        self._reference_irradiance_w_m2 = reference_irradiance_w_m2

    @property
    def dyb(self) -> list[float]:
        """DYB 系数列表副本。"""
        return list(self._dyb)

    @property
    def shadow(self) -> ConicalShadowModel | None:
        """注入的阴影模型，``None`` 表示全光照。"""
        return self._shadow

    @property
    def reference_irradiance_w_m2(self) -> float | None:
        """1 AU 参考太阳辐照度（W/m^2），``None`` 表示使用项目常量。"""
        return self._reference_irradiance_w_m2

    def compute_acceleration(
        self,
        et: float,
        state: npt.ArrayLike,
        observer: str = "EARTH",
    ) -> npt.NDArray[np.float64]:
        """查询给定状态的 ECOM 光压加速度，单位 km/s^2。

        Args:
            et: SPICE et 秒。
            state: 状态矢量，至少含前三个位置分量（km）与后三个速度分量
                （km/s）。
            observer: 观察者天体，通常为传播原点。

        Returns:
            加速度矢量 ``[ax, ay, az]``（km/s^2）。
        """
        from e2m2e.integrators import ecom_acceleration, require_rust_extension

        require_rust_extension("ecom_acceleration")
        state_arr = np.asarray(state, dtype=float)
        if state_arr.ndim != 1 or state_arr.size < 6:
            raise ValueError("state must be a 1-D array with at least 6 elements")
        shadow_bodies = list(self._shadow.bodies) if self._shadow is not None else []
        shadow_radii = self._shadow.radii if self._shadow is not None else None
        acceleration = ecom_acceleration(
            float(et),
            state_arr[:3].tolist(),
            state_arr[3:6].tolist(),
            self._dyb,
            shadow_bodies,
            observer,
            shadow_radii,
            self._reference_irradiance_w_m2,
        )
        return np.asarray(acceleration, dtype=float)

    def to_rust_spec(self, system: System | None = None) -> tuple:
        """序列化为 ``("ecom_srp", dyb, shadow_bodies, radii, irradiance)``。"""
        shadow_bodies = list(self._shadow.bodies) if self._shadow is not None else []
        shadow_radii = self._shadow.radii if self._shadow is not None else None
        return (
            "ecom_srp",
            self._dyb,
            shadow_bodies,
            shadow_radii,
            self._reference_irradiance_w_m2,
        )

    def to_config(self) -> dict:
        """序列化为配置字典。"""
        shadow_cfg = None
        if self._shadow is not None:
            shadow_cfg = {
                "type": "ConicalShadowModel",
                "params": {"bodies": list(self._shadow.bodies), "radii": self._shadow.radii},
            }
        return {
            "dyb": self._dyb,
            "shadow": shadow_cfg,
            "reference_irradiance_w_m2": self._reference_irradiance_w_m2,
        }

    @classmethod
    def from_config(cls, config: dict) -> EcomSolarRadiationPressure:
        """从配置字典构造实例。"""
        shadow = None
        shadow_cfg = config.get("shadow")
        if shadow_cfg is not None:
            from .shadow import ConicalShadowModel

            shadow = ConicalShadowModel(**shadow_cfg.get("params", {}))
        return cls(
            dyb=list(config["dyb"]),
            shadow=shadow,
            reference_irradiance_w_m2=config.get("reference_irradiance_w_m2"),
        )
