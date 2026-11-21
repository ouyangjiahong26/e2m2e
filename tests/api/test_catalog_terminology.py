"""catalog_terminology 出口测试（ADR 0044）：响应内容与工具注册。"""

from __future__ import annotations

import pytest

from e2m2e.api.facade import Facade, mcp_tools, tool_inventory
from e2m2e.data.catalog.terminology import (
    ORBIT_CLASSES,
    RECORD_ORBIT_FAMILIES,
    TRANSFER_TYPES,
    label_legend,
)

pytestmark = pytest.mark.interface


class TestCatalogTerminology:
    def test_response_carries_the_four_lists(self):
        response = Facade().catalog.catalog_terminology()
        assert response.taxonomy_labels == label_legend()
        assert len(response.taxonomy_labels) == 43
        assert response.orbit_classes == list(ORBIT_CLASSES)
        assert response.orbit_families == list(RECORD_ORBIT_FAMILIES)
        assert "lyapunov" in response.orbit_families
        assert response.transfer_types == list(TRANSFER_TYPES)

    def test_orbit_classes_lock_ingest_measured_values(self):
        """类别闭值与 ingest 实测来源双向锁定（ADR 0068 决策 1 与 6）。

        术语清单按 ORBIT_CLASSES 原序出库且为六类；设计侧能写入的实测
        类别必须落在闭值内。
        """
        from e2m2e.data.templates.design import (
            EARTH_ORBIT_CLASS_BY_TYPE,
            earth_orbit_class,
        )

        orbit_classes = Facade().catalog.catalog_terminology().orbit_classes
        assert orbit_classes == list(ORBIT_CLASSES)
        assert len(orbit_classes) == 6
        emitted = set(EARTH_ORBIT_CLASS_BY_TYPE.values())
        emitted.add(earth_orbit_class(0.0, 500.0))
        emitted.add(earth_orbit_class(0.0, 5000.0))
        emitted.add(earth_orbit_class(0.3, 500.0))
        assert emitted <= set(ORBIT_CLASSES)
        assert "elliptical_lunar_frozen_orbit" in ORBIT_CLASSES

    def test_record_families_cover_every_ingestable_family(self):
        """闭值集 = 映射表像 cup 小写生成器类型 cup 设计回落族名（ADR 0044 决策 2）。

        漂移是静默的（#627 新增 RO 时 ro 就漏在闭值集外）：设计映射表与
        族生成入口，以及 design_orbit 里不在映射表的类型走的小写回落，
        三处能盖上库记录的族名必须落在闭值集内。
        """
        from e2m2e.api.catalog_ingest import _DESIGN_FAMILY_POINT
        from e2m2e.api.models import DesignOrbitRequest, FamilyGenerationRequest

        expected = {family for family, _ in _DESIGN_FAMILY_POINT.values()}
        expected |= {
            orbit_type.lower() for orbit_type, _ in FamilyGenerationRequest.valid_range_contexts()
        }
        expected |= {
            orbit_type.lower()
            for orbit_type, _ in DesignOrbitRequest.valid_range_contexts()
            if orbit_type not in _DESIGN_FAMILY_POINT
        }
        assert expected <= set(RECORD_ORBIT_FAMILIES), (
            f"闭值集缺 {sorted(expected - set(RECORD_ORBIT_FAMILIES))}"
        )

    def test_transfer_types_mirror_state_frame_keys(self):
        """闭值集与算法层 state_frame 派生键同源（ADR 0044 决策 2）。"""
        from e2m2e.algorithm.transfer.contracts import _STATE_FRAME_BY_TRANSFER_TYPE

        assert set(TRANSFER_TYPES) == set(_STATE_FRAME_BY_TRANSFER_TYPE)

    def test_tool_is_registered_on_catalog_class(self):
        # ADR 0043 决策 6 第二款准入：内容被响应字段引用且无既有工具可供给
        facade = Facade()
        assert "catalog_terminology" in set(mcp_tools(facade.catalog))
        assert any(i.name == "catalog_terminology" for i in tool_inventory(facade))
