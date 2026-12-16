"""TimeFrameSystem 独立构造、模型边界与批量转换测试。"""

from __future__ import annotations

import os

import numpy as np
import pytest
from kernel_helpers import SPICE_KERNEL_DIR, requires_spice
from pydantic import ValidationError

from e2m2e.api import (
    EBCRSToGCRSRequest,
    EPPRToJ2000Request,
    GCRSToEBCRSRequest,
    J2000ToEPPRRequest,
    J2000ToSynodicRequest,
    SynodicToJ2000Request,
    TimeFrameSystem,
    default_tool_providers,
    mcp_tools,
    tool_inventory,
)
from e2m2e.api.models import OrbitError
from e2m2e.data.constants import Datum
from e2m2e.status import ConvergenceState, FailureCause

pytestmark = pytest.mark.interface

_TIME_EPHEMERIS = os.path.join(SPICE_KERNEL_DIR, "de440t.bsp")


def test_time_frame_system_is_independent_and_registers_six_tools() -> None:
    system = TimeFrameSystem()
    names = {
        "synodic_to_j2000",
        "j2000_to_synodic",
        "j2000_to_eppr",
        "eppr_to_j2000",
        "gcrs_to_ebcrs",
        "ebcrs_to_gcrs",
    }
    assert set(mcp_tools(system)) == names

    inventory = {item.name: item for item in tool_inventory(default_tool_providers())}
    assert names <= set(inventory)
    assert "spacetime_transform" not in inventory
    assert inventory["synodic_to_j2000"].request_model is SynodicToJ2000Request
    assert inventory["j2000_to_synodic"].request_model is J2000ToSynodicRequest
    assert inventory["j2000_to_eppr"].request_model is J2000ToEPPRRequest
    assert inventory["eppr_to_j2000"].request_model is EPPRToJ2000Request
    assert inventory["gcrs_to_ebcrs"].request_model is GCRSToEBCRSRequest
    assert inventory["ebcrs_to_gcrs"].request_model is EBCRSToGCRSRequest
    assert not inventory["synodic_to_j2000"].long_running


def test_time_frame_system_does_not_load_kernels_during_construction(monkeypatch) -> None:
    from e2m2e.api.config import Config
    from e2m2e.data.kernels import manager

    def fail(*args, **kwargs):
        raise AssertionError("构造阶段不应创建 SPICEManager")

    monkeypatch.setattr(manager, "SPICEManager", fail)
    system = TimeFrameSystem()
    assert isinstance(system.config, Config)


def test_synodic_converter_is_reused_within_instance(monkeypatch) -> None:
    from e2m2e.algorithm import coordinate

    created: list[tuple[object, object]] = []

    class _FakeSynodic:
        def __init__(self, *, cr3bp_system, spice) -> None:
            created.append((cr3bp_system, spice))

        def batch_synodic_to_j2000(self, states, times, et0):
            return np.asarray(states, dtype=float)

    monkeypatch.setattr(coordinate, "SynodicJ2000System", _FakeSynodic)
    system = TimeFrameSystem()
    monkeypatch.setattr(system, "_ensure_spice_system", lambda: (object(), object()))
    monkeypatch.setattr(system, "_characteristic_time", lambda: 1.0)
    request = SynodicToJ2000Request(states=[[1.0] * 6], times=[0.0], et0_jd=2459000.0)
    system.synodic_to_j2000(request)
    system.synodic_to_j2000(request)
    assert len(created) == 1


def test_gcrs_batch_reuses_one_ephemeris_handle(monkeypatch) -> None:
    from e2m2e.algorithm import coordinate

    created: list[str] = []
    calls: list[float] = []

    class _FakeGCRS:
        def __init__(self, ephemeris_path) -> None:
            created.append(ephemeris_path)

        def gcrs_to_ebcrs(self, jd_tt, position):
            calls.append(float(jd_tt))
            return float(jd_tt) + 0.5 / 86400.0, np.asarray(position, dtype=float) + 100.0

    monkeypatch.setattr(coordinate, "GCRSEBCRSSystem", _FakeGCRS)
    system = TimeFrameSystem()
    response = system.gcrs_to_ebcrs(
        GCRSToEBCRSRequest(
            positions=[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]],
            times_jd_tt=[2459000.0, 2459001.0],
            ephemeris_path="fake.bsp",
        )
    )
    assert created == ["fake.bsp"]
    assert calls == [2459000.0, 2459001.0]
    assert response.times_jd_tdb == pytest.approx(
        [2459000.0 + 0.5 / 86400.0, 2459001.0 + 0.5 / 86400.0]
    )
    np.testing.assert_allclose(response.positions, [[101.0, 102.0, 103.0], [104.0, 105.0, 106.0]])


def test_time_frame_requests_reject_empty_mismatched_and_wrong_dimensions() -> None:
    with pytest.raises(ValidationError, match="at least 1"):
        SynodicToJ2000Request(states=[], times=[], et0_jd=2459000.0)
    with pytest.raises(ValidationError, match="长度必须一致"):
        SynodicToJ2000Request(
            states=[[1.0] * 6],
            times=[0.0, 1.0],
            et0_jd=2459000.0,
        )
    with pytest.raises(ValidationError):
        SynodicToJ2000Request(
            states=[[1.0] * 5],
            times=[0.0],
            et0_jd=2459000.0,
        )
    with pytest.raises(ValidationError):
        GCRSToEBCRSRequest(
            positions=[[7000.0, 0.0, 0.0, 0.0]],
            times_jd_tt=[2459000.0],
            ephemeris_path="de440t.bsp",
        )


def test_batch_conversion_passes_whole_batch_to_one_converter(monkeypatch) -> None:
    system = TimeFrameSystem()
    calls: list[tuple[int, int, float]] = []

    class _FakeConverter:
        def batch_synodic_to_j2000(self, states, times, et0):
            calls.append((len(states), len(times), et0))
            return np.arange(len(states) * 6, dtype=float).reshape(-1, 6)

    monkeypatch.setattr(system, "_synodic_converter", lambda: _FakeConverter())
    monkeypatch.setattr(system, "_characteristic_time", lambda: 1.0)
    et0_jd = 2459000.0
    response = system.synodic_to_j2000(
        SynodicToJ2000Request(
            states=[[1.0] * 6, [2.0] * 6],
            times=[0.0, 2.0],
            et0_jd=et0_jd,
        )
    )

    assert calls == [(2, 2, (et0_jd - 2451545.0) * 86400.0)]
    assert np.asarray(response.states).shape == (2, 6)
    assert response.times_jd_tdb == pytest.approx([et0_jd, et0_jd + 2.0 / 86400.0])


def test_conversion_errors_are_mapped_to_tool_failure(monkeypatch) -> None:
    system = TimeFrameSystem()

    class _Boom:
        def batch_synodic_to_j2000(self, states, times, et0):
            raise ValueError("bad state")

    monkeypatch.setattr(system, "_synodic_converter", lambda: _Boom())
    with pytest.raises(OrbitError) as exc_info:
        system.synodic_to_j2000(
            SynodicToJ2000Request(
                states=[[1.0] * 6],
                times=[0.0],
                et0_jd=2459000.0,
            )
        )
    assert exc_info.value.code == "TRANSFORM_FAILED"
    assert exc_info.value.details == {"exception": "ValueError"}


def test_not_implemented_conversion_error_carries_exception_details(monkeypatch) -> None:
    system = TimeFrameSystem()

    class _NotImplemented:
        def batch_synodic_to_j2000(self, states, times, et0):
            raise NotImplementedError("转换后端未实现")

    monkeypatch.setattr(system, "_synodic_converter", lambda: _NotImplemented())
    monkeypatch.setattr(system, "_characteristic_time", lambda: 1.0)
    with pytest.raises(OrbitError) as exc_info:
        system.synodic_to_j2000(
            SynodicToJ2000Request(
                states=[[1.0] * 6],
                times=[0.0],
                et0_jd=2459000.0,
            )
        )
    assert exc_info.value.code == "NOT_IMPLEMENTED"
    assert exc_info.value.details == {"exception": "NotImplementedError"}


@pytest.mark.spice
@requires_spice
def test_synodic_j2000_roundtrip() -> None:
    system = TimeFrameSystem()
    et0_jd = 2459000.0
    states = [[380000.0, 0.0, 0.0, 0.0, 1.0, 0.0]] * 2
    times = [0.0, 0.05]

    synodic = system.j2000_to_synodic(
        J2000ToSynodicRequest(states=states, times=times, et0_jd=et0_jd)
    )
    back = system.synodic_to_j2000(
        SynodicToJ2000Request(states=synodic.states, times=times, et0_jd=et0_jd)
    )

    assert np.asarray(synodic.states).shape == (2, 6)
    assert synodic.times_jd_tdb == pytest.approx(
        [et0_jd, et0_jd + 0.05 * Datum.DE421.char_time_s / 86400.0]
    )
    np.testing.assert_allclose(back.states, states, rtol=1e-6, atol=1e-9)


@pytest.mark.spice
@requires_spice
def test_eppr_j2000_roundtrip() -> None:
    system = TimeFrameSystem()
    et0_jd = 2459000.0
    states = [[380000.0, 0.0, 0.0, 0.0, 1.0, 0.0]] * 2
    times = [0.0, 0.05]

    eppr = system.j2000_to_eppr(J2000ToEPPRRequest(states=states, times=times, et0_jd=et0_jd))
    back = system.eppr_to_j2000(EPPRToJ2000Request(states=eppr.states, times=times, et0_jd=et0_jd))

    assert np.asarray(eppr.states).shape == (2, 6)
    assert eppr.times_jd_tdb == pytest.approx(
        [et0_jd, et0_jd + 0.05 * Datum.DE421.char_time_s / 86400.0]
    )
    np.testing.assert_allclose(back.states, states, rtol=1e-9)


@pytest.mark.spice
@requires_spice
@pytest.mark.skipif(not os.path.exists(_TIME_EPHEMERIS), reason="de440t.bsp not available")
def test_gcrs_ebcrs_roundtrip() -> None:
    system = TimeFrameSystem()
    positions = [[7000.0, 0.0, 0.0], [7100.0, 10.0, 0.0]]
    jd_tt = 2459000.0

    ebcrs = system.gcrs_to_ebcrs(
        GCRSToEBCRSRequest(
            positions=positions,
            times_jd_tt=[jd_tt, jd_tt],
            ephemeris_path=_TIME_EPHEMERIS,
        )
    )
    back = system.ebcrs_to_gcrs(
        EBCRSToGCRSRequest(
            positions=ebcrs.positions,
            times_jd_tdb=ebcrs.times_jd_tdb,
            ephemeris_path=_TIME_EPHEMERIS,
        )
    )

    assert ebcrs.status is ConvergenceState.CONVERGED
    assert ebcrs.cause is FailureCause.NONE
    assert np.asarray(ebcrs.positions).shape == (2, 3)
    np.testing.assert_allclose(back.positions, positions, rtol=1e-6)
