"""分类学打标的接入测试：入库打标、冲突告警、索引列、响应补标签、成员提升继承。

族对象由随包 baseline 真实成员组装（单状态 + 周期，与包内 ingest 的输入
同构），不依赖设计计算流程的重型生成。RO 方向用例例外，构造一条精确逆行
成员作为单成员族。
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from e2m2e.algorithm.dynamics.cr3bp_system import CR3BPSystem
from e2m2e.api.catalog import _family_generation_payload
from e2m2e.api.catalog_ingest import build_design_record, build_family_records
from e2m2e.api.models import DesignOrbitRequest, FamilyGenerationRequest
from e2m2e.data.catalog import CatalogFilter, CatalogStore
from e2m2e.data.constants import Datum
from e2m2e.data.types.orbit import Orbit, OrbitFamily
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.interface

BASELINE_DIR = Path(__file__).resolve().parents[2] / "datasets" / "catalog_baseline"


def _baseline_member(name: str) -> Orbit:
    """取 baseline 的首个成员并补上周期，与包内 ingest 的单点输入同构。"""
    meta = json.loads((BASELINE_DIR / f"baseline-{name}.json").read_text(encoding="utf-8"))
    bundle = np.load(BASELINE_DIR / f"baseline-{name}.npz")
    system = CR3BPSystem(mu=Datum.DE421.mu, primary="earth", secondary="moon")
    orbit = Orbit(
        states=bundle["cr3bp/members/0000/states"][0].reshape(1, -1),
        times=np.array([0.0]),
        system=system,
    )
    orbit.period = meta["members"][0]["period"]
    return orbit


def _family_from_baseline(
    name: str, family_type: str, max_members: int = 3
) -> tuple[OrbitFamily, FamilyGenerationRequest]:
    """用 baseline 成员组装族对象与对应请求模型。"""
    meta = json.loads((BASELINE_DIR / f"baseline-{name}.json").read_text(encoding="utf-8"))
    bundle = np.load(BASELINE_DIR / f"baseline-{name}.npz")
    system = CR3BPSystem(mu=Datum.DE421.mu, primary="earth", secondary="moon")
    orbits: list[Orbit] = []
    for i, member in enumerate(meta["members"][:max_members]):
        state = bundle[f"cr3bp/members/{i:04d}/states"][0]
        orbit = Orbit(states=state.reshape(1, -1), times=np.array([0.0]), system=system)
        orbit.period = member["period"]
        orbit.parameters = dict(member.get("parameters", {}))
        orbits.append(orbit)
    family = OrbitFamily(orbits=orbits, family_type=family_type, system=system)
    family.metadata = {"periodicity": meta["scalars"].get("periodicity", "periodic")}
    return family, FamilyGenerationRequest(orbit_type=family_type)


def _record(family: OrbitFamily, request: FamilyGenerationRequest):
    built = build_family_records(
        request,
        family=family,
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="ok",
        requested_members=len(family),
        generated_members=len(family),
    )
    assert built is not None
    return built


def test_family_record_stamps_dro():
    family, request = _family_from_baseline("dro", "dro")
    _, records = _record(family, request)
    assert all(
        meta["classification"]["taxonomy_labels"] == ["low_retrograde"] for meta, _arrays in records
    )


def test_family_record_quasi_periodic_family_gets_empty_labels():
    family, request = _family_from_baseline("lissajous-l1", "lissajous")
    _, records = _record(family, request)
    assert all(meta["classification"]["taxonomy_labels"] is None for meta, _arrays in records)


def test_family_records_leave_orbit_class_empty():
    """CR3BP 周期族的轨道记录只带族标签，orbit_class 留空（ADR 0068 决策 6）。"""
    family, request = _family_from_baseline("dro", "dro")
    _, records = _record(family, request)
    assert all(meta["classification"]["orbit_class"] is None for meta, _arrays in records)


def test_family_record_conflict_warns_and_keeps_measured(caplog):
    """设计侧族与实测不符：记 warning，按实测值入库（两边都保留）。"""
    family, request = _family_from_baseline("halo-l1", "dro")  # 谎报族：期望 low/distant retrograde
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        _, records = _record(family, request)
    assert all(
        meta["classification"]["taxonomy_labels"] == ["halo_l1_northern"]
        for meta, _arrays in records
    )
    assert any("分类学冲突" in record.message for record in caplog.records)


def test_ro_resonance_direction_conflict_warns(caplog):
    """RO 逆行成员按 |n| 打 resonant_2_1，方向不符时告警不失败。"""
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family import design_resonant_orbit, earth_moon_system
    from e2m2e.api.catalog_ingest import stamp_taxonomy_labels

    orbit = design_resonant_orbit(
        2, 1, direction="retrograde", dynamics=CR3BPDynamics(earth_moon_system())
    )
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        labels, member_labels = stamp_taxonomy_labels(
            "resonant_orbit", [orbit], resonance_direction="prograde"
        )
    assert labels == ["resonant_2_1"]
    assert member_labels == ["resonant_2_1"]
    assert any("共振方向冲突" in record.message for record in caplog.records)

    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        stamp_taxonomy_labels("resonant_orbit", [orbit], resonance_direction="retrograde")
    assert not any("共振方向冲突" in record.message for record in caplog.records)


def test_family_records_forward_ro_direction(caplog):
    """build_family_records 把请求方向交给打标：一致不告警，不一致告警。"""
    from e2m2e.algorithm.dynamics import CR3BPDynamics
    from e2m2e.algorithm.family import design_resonant_orbit, earth_moon_system

    orbit = design_resonant_orbit(
        2, 1, direction="retrograde", dynamics=CR3BPDynamics(earth_moon_system())
    )
    family = OrbitFamily(orbits=[orbit], family_type="resonant_orbit", system=orbit.system)
    family.metadata = {"periodicity": "periodic"}
    retro = FamilyGenerationRequest(
        orbit_type="resonant_orbit",
        resonance_p=2,
        resonance_q=1,
        resonance_direction="retrograde",
        min_amplitude_km=235000.0,
        max_amplitude_km=250000.0,
    )
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        _, records = _record(family, retro)
    assert records[0][0]["classification"]["taxonomy_labels"] == ["resonant_2_1"]
    assert not any("共振方向冲突" in record.message for record in caplog.records)

    prograde = FamilyGenerationRequest(
        orbit_type="resonant_orbit",
        resonance_p=2,
        resonance_q=1,
        min_amplitude_km=235000.0,
        max_amplitude_km=250000.0,
    )
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        _record(family, prograde)
    assert any("共振方向冲突" in record.message for record in caplog.records)


def test_family_payload_enrichment():
    family, _ = _family_from_baseline("spo-l4", "short_period_orbit")
    response = _family_generation_payload(family)
    assert response.taxonomy_labels == ["shortperiod_l4"]


def _low_lunar_family(name: str, direction: str) -> tuple[OrbitFamily, FamilyGenerationRequest]:
    family, _ = _family_from_baseline(name, "low_lunar_orbit")
    return family, FamilyGenerationRequest(orbit_type="low_lunar_orbit", direction=direction)


def test_low_lunar_family_direction_match_has_no_warning(caplog):
    """顺行请求配顺行成员、逆行请求配逆行成员都不告警。"""
    prograde_family, prograde_request = _low_lunar_family("dpo", "prograde")
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        _, records = _record(prograde_family, prograde_request)
    assert all(
        meta["classification"]["taxonomy_labels"] == ["low_prograde_western"]
        for meta, _arrays in records
    )
    assert not any("分类学冲突" in record.message for record in caplog.records)

    caplog.clear()
    retro_family, retro_request = _low_lunar_family("dro", "retrograde")
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        _, records = _record(retro_family, retro_request)
    assert all(
        meta["classification"]["taxonomy_labels"] == ["low_retrograde"] for meta, _arrays in records
    )
    assert not any("分类学冲突" in record.message for record in caplog.records)


def test_low_lunar_family_direction_mismatch_warns_and_keeps_measured(caplog):
    """顺行请求配逆行成员、逆行请求配顺行成员都告警，标签按实测保留。"""
    prograde_family, prograde_request = _low_lunar_family("dro", "prograde")
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        _, records = _record(prograde_family, prograde_request)
    assert all(
        meta["classification"]["taxonomy_labels"] == ["low_retrograde"] for meta, _arrays in records
    )
    assert any("分类学冲突" in record.message for record in caplog.records)

    caplog.clear()
    retro_family, retro_request = _low_lunar_family("dpo", "retrograde")
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        _, records = _record(retro_family, retro_request)
    assert all(
        meta["classification"]["taxonomy_labels"] == ["low_prograde_western"]
        for meta, _arrays in records
    )
    assert any("分类学冲突" in record.message for record in caplog.records)


def test_low_lunar_payload_enrichment_uses_request_direction(caplog):
    """族生成响应补标签时按请求方向收窄期望集，方向不符走冲突告警。"""
    family, _ = _low_lunar_family("dro", "prograde")
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        response = _family_generation_payload(family, direction="prograde")
    assert response.taxonomy_labels == ["low_retrograde"]
    assert any("分类学冲突" in record.message for record in caplog.records)


def test_low_lunar_design_record_uses_request_direction(caplog):
    """设计侧入库按请求方向收窄期望集，方向不符走冲突告警并保留实测。"""
    request = DesignOrbitRequest(orbit_type="low_lunar_orbit", direction="prograde")
    result = SimpleNamespace(
        cr3bp_orbit=_baseline_member("dro"),
        ephemeris=None,
        orbit_class=None,
        status=ConvergenceState.CONVERGED,
        cause=FailureCause.NONE,
        message="任务完成",
        cr3bp_jacobi=None,
        correction=None,
        epoch_utc="2024-01-01T00:00:00",
        duration_day=1.0,
        output_step_sec=7200.0,
        correction_method="segmented",
    )
    with caplog.at_level(logging.WARNING, logger="e2m2e.api.catalog_ingest"):
        built = build_design_record(request, result)
    assert built is not None
    meta, _arrays = built
    assert meta["classification"]["taxonomy_labels"] == ["low_retrograde"]
    assert any("分类学冲突" in record.message for record in caplog.records)


def test_store_roundtrip_members_carry_labels(tmp_path):
    """入库后索引摘要带标签。族成员逐条入库（ADR 0045）。"""
    family, request = _family_from_baseline("dro", "dro")
    _, records = _record(family, request)
    store = CatalogStore(tmp_path / "catalog")
    for meta, arrays in records:
        store.put(meta, arrays)
    summaries = store.query(CatalogFilter())
    assert len(summaries) == len(records)
    assert all(s["classification"]["taxonomy_labels"] == ["low_retrograde"] for s in summaries)
    store.close()


def test_summary_without_taxonomy_key_reads_as_none(tmp_path):
    """未打标的旧记录（classification 缺 taxonomy_labels 键）可读且摘要为 None。"""
    family, request = _family_from_baseline("dro", "dro")
    _, records = _record(family, request)
    meta, arrays = records[0]
    del meta["classification"]["taxonomy_labels"]  # 模拟旧 schema 记录
    store = CatalogStore(tmp_path / "catalog")
    store.put(meta, arrays)
    summaries = store.query(CatalogFilter())
    assert summaries[0]["classification"]["taxonomy_labels"] is None
    store.close()
