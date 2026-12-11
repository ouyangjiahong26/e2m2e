"""轨道库术语清单（ADR 0044）：调用方渲染结果所需的全部闭值集。


四份闭值集作为静态参考数据放在这个模块里：43 标签分类学表（自
``algorithm/orbit_taxonomy`` 迁入。分类器判据留在算法层、向上读本表，
依赖方向合法）、``orbit_class`` 类别、记录侧 ``orbit_family`` 族名与
``transfer_type`` 转移类型。标签表、族名与转移类型三者经一个注册工具
出库（``catalog_terminology``，ADR 0043 决策 6 第二款准入的首例执行），
``orbit_class`` 类别闭值随后一并出库（ADR 0068 决策 1 与 6）。
包版本即术语版本：清单随发布冻结，调用方每会话取一次、升级后刷新
（ADR 0044 决策 4）。

命名约定（自 ADR 0042 随表迁入）：

- 规范字符串为 snake_case，如 ``halo_l2_northern``、``low_prograde_eastern``。
  它是序列化键（MCP 响应、catalog 记录），结构化字段是语义载荷。
- 共振比 p:q = 航天器惯性圈数绝对值:月球圈数：主分支满足
  ``|n_sc|/n_moon = p/q``，会合系闭合周期为 q 个恒星月
  （``T/T_moon = q``）。方向是独立修饰，缺省顺行，顺行净卷绕
  ``w = p-q``，逆行 ``w = -(p+q)``（2:1 内共振、1:2 外共振，
  月心/L4/L5 辅助标签另保留其共转小环周期语义，ADR 0042）。
- 南北（northern/southern）由轨迹 z 极值符号定义，东西
  （eastern/western）由月心会合系近月点方向定义（ADR 0042 判据）。
"""

from __future__ import annotations

import enum
from dataclasses import dataclass

__all__ = [
    "TAXONOMY",
    "TAXONOMY_BY_CANONICAL",
    "ORBIT_CLASSES",
    "Hemisphere",
    "ResonanceDirection",
    "TaxonomyCategory",
    "TaxonomyLabel",
    "RECORD_ORBIT_FAMILIES",
    "TRANSFER_TYPES",
    "label_legend",
    "parse_taxonomy_label",
]


class TaxonomyCategory(enum.Enum):
    """标签顶层类别。"""

    LIBRATION_POINT = "libration_point"
    MOON_CENTERED = "moon_centered"
    RESONANT = "resonant"


class Hemisphere(enum.Enum):
    """半球/朝向修饰词。"""

    NORTHERN = "northern"
    SOUTHERN = "southern"
    EASTERN = "eastern"
    WESTERN = "western"


class ResonanceDirection(enum.Enum):
    """共振方向修饰词：顺行为惯性运动与月球公转同向。"""

    PROGRADE = "prograde"
    RETROGRADE = "retrograde"


@dataclass(frozen=True)
class TaxonomyLabel:
    """单个分类标签：类别 + 族 + 平动点/半球/共振比/方向修饰。

    ``canonical`` 是序列化键。结构化字段描述语义（catalog 记录与 MCP
    响应只落规范字符串，结构经 :func:`label_legend` 或
    :func:`parse_taxonomy_label` 还原）。``resonance_direction`` 只对
    共振标签有意义，``None`` 表示方向未限定（术语清单条目与解析结果）。
    """

    category: TaxonomyCategory
    family: str
    libration_point: int | None = None
    hemisphere: Hemisphere | None = None
    resonance: tuple[int, int] | None = None
    resonance_direction: ResonanceDirection | None = None

    @property
    def canonical(self) -> str:
        parts = [self.family]
        if self.resonance is not None:
            parts.append(f"{self.resonance[0]}_{self.resonance[1]}")
        elif self.libration_point is not None:
            parts.append(f"l{self.libration_point}")
        if self.hemisphere is not None:
            parts.append(self.hemisphere.value)
        return "_".join(parts)


def _collinear_l(name: str, family: str) -> TaxonomyLabel:
    point = int(name[-1])
    return TaxonomyLabel(TaxonomyCategory.LIBRATION_POINT, family, libration_point=point)


def _hemis_pair() -> tuple[Hemisphere, Hemisphere]:
    return (Hemisphere.NORTHERN, Hemisphere.SOUTHERN)


def _hemispheric(family: str, point: int | None, hemisphere: Hemisphere) -> TaxonomyLabel:
    return TaxonomyLabel(
        TaxonomyCategory.LIBRATION_POINT, family, libration_point=point, hemisphere=hemisphere
    )


#: 43 标签全集，顺序即 issue #581 清单与 ADR 0068 增补后的清单顺序。
TAXONOMY: tuple[TaxonomyLabel, ...] = tuple(
    [
        # 平动点轨道（Libration Point Orbits）
        *(_collinear_l(f"lyapunov_l{i}", "lyapunov") for i in (1, 2, 3)),
        *(
            _hemispheric("halo", point, hemisphere)
            for point in (1, 2, 3)
            for hemisphere in (Hemisphere.NORTHERN, Hemisphere.SOUTHERN)
        ),
        *(_collinear_l(f"axial_l{i}", "axial") for i in (1, 2, 3, 4, 5)),
        *(_collinear_l(f"vertical_l{i}", "vertical") for i in (1, 2, 3, 4, 5)),
        *(_collinear_l(f"longperiod_l{i}", "longperiod") for i in (4, 5)),
        *(_collinear_l(f"shortperiod_l{i}", "shortperiod") for i in (4, 5)),
        *(_hemispheric("butterfly", None, hemisphere) for hemisphere in _hemis_pair()),
        *(_hemispheric("dragonfly", None, hemisphere) for hemisphere in _hemis_pair()),
        # 月球中心轨道（Moon Centered Orbits）
        TaxonomyLabel(TaxonomyCategory.MOON_CENTERED, "distant_retrograde"),
        TaxonomyLabel(TaxonomyCategory.MOON_CENTERED, "low_retrograde"),
        TaxonomyLabel(TaxonomyCategory.MOON_CENTERED, "distant_prograde"),
        TaxonomyLabel(
            TaxonomyCategory.MOON_CENTERED,
            "low_prograde",
            hemisphere=Hemisphere.EASTERN,
        ),
        TaxonomyLabel(
            TaxonomyCategory.MOON_CENTERED,
            "low_prograde",
            hemisphere=Hemisphere.WESTERN,
        ),
        # 共振轨道（Resonant Orbits），p:q = 卫星:月球
        *(
            TaxonomyLabel(TaxonomyCategory.RESONANT, "resonant", resonance=(p, q))
            for (p, q) in (
                (1, 1),
                (1, 2),
                (1, 3),
                (1, 4),
                (2, 1),
                (3, 1),
                (3, 2),
                (3, 4),
                (2, 3),
                (4, 1),
                (4, 3),
            )
        ),
    ]
)

TAXONOMY_BY_CANONICAL: dict[str, TaxonomyLabel] = {label.canonical: label for label in TAXONOMY}


def parse_taxonomy_label(canonical: str) -> TaxonomyLabel:
    """由规范字符串得到标签。不在术语清单内时抛 ``ValueError``。"""
    try:
        return TAXONOMY_BY_CANONICAL[canonical]
    except KeyError as exc:
        raise ValueError(f"未知的轨道分类学标签：{canonical!r}") from exc


def label_legend() -> dict[str, dict[str, object]]:
    """规范字符串对应结构化字段的图例（``catalog_terminology`` 的载荷源）。"""
    legend: dict[str, dict[str, object]] = {}
    for label in TAXONOMY:
        legend[label.canonical] = {
            "category": label.category.value,
            "family": label.family,
            "libration_point": label.libration_point,
            "hemisphere": None if label.hemisphere is None else label.hemisphere.value,
            "resonance_p": None if label.resonance is None else label.resonance[0],
            "resonance_q": None if label.resonance is None else label.resonance[1],
            "resonance_direction": (
                None if label.resonance_direction is None else label.resonance_direction.value
            ),
        }
    return legend


#: orbit_class 闭值集（ADR 0068 决策 1）：按中心天体与运动区域划分，与
#: 周期族标签正交。记录与响应只落规范字符串。
ORBIT_CLASSES: tuple[str, ...] = (
    "low_earth_orbit",
    "medium_earth_orbit",
    "highly_elliptical_orbit",
    "elliptical_lunar_frozen_orbit",
    "low_lunar_orbit",
    "distant_lunar_orbit",
)


#: 记录侧 orbit_family 闭值集（ADR 0044 决策 2，2026-11-08 修订）：ingest 能
#: 登记到库记录上的全部族名 = 映射表像 cup 小写生成器类型 cup design_orbit 里
#: 不在映射表的类型改用小写名。与 api/catalog_ingest 的同步由
#: tests/api/test_catalog_terminology.py 双向固定（清单漂移即测试失败）。
RECORD_ORBIT_FAMILIES: tuple[str, ...] = (
    "axial",
    "direct_prograde_orbit",
    "dro",
    "elliptical_lunar_frozen_orbit",
    "figure_eight",
    "halo",
    "highly_elliptical_orbit",
    "horseshoe",
    "lissajous",
    "long_period_orbit",
    "low_earth_orbit",
    "low_lunar_orbit",
    "lyapunov",
    "medium_earth_orbit",
    "nrho",
    "resonant_orbit",
    "ring",
    "short_period_orbit",
    "vertical",
)


#: 转移类型闭值集：算法层 state_frame 派生键的同源镜像
#:（同步同样由测试固定）。
TRANSFER_TYPES: tuple[str, ...] = (
    "hohmann",
    "lunar_gravity_assist",
    "weak_stability_boundary",
    "low_thrust",
    "patched_conic",
)
