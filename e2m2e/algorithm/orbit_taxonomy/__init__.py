"""轨道分类学内核（orbit taxonomy）：43 标签与轨道类别分类器（术语清单在数据层）。

词汇与判据的权威记录是 ADR 0042。本包只做实现。分类是给一条轨迹
推断族标签，与设计侧的 ``OrbitFamilyType``（生成时已知族）是两个
方向的问题，两者经 ADR 0042 映射表对应。43 标签表自 ADR 0044 起是
数据层静态参考数据（``e2m2e.data.catalog.terminology``，随
``catalog_terminology`` 出库）。本包经 ``__init__`` 转出既有公共名，
算法层内用法不变。
"""

from ...data.catalog.terminology import (
    TAXONOMY,
    TAXONOMY_BY_CANONICAL,
    Hemisphere,
    ResonanceDirection,
    TaxonomyCategory,
    TaxonomyLabel,
    label_legend,
    parse_taxonomy_label,
)
from .classify import LOW_MOON_RHO_MAX_DU, TaxonomyResult, classify_orbit

__all__ = [
    "LOW_MOON_RHO_MAX_DU",
    "TAXONOMY",
    "TAXONOMY_BY_CANONICAL",
    "Hemisphere",
    "ResonanceDirection",
    "TaxonomyCategory",
    "TaxonomyLabel",
    "TaxonomyResult",
    "classify_orbit",
    "label_legend",
    "parse_taxonomy_label",
]
