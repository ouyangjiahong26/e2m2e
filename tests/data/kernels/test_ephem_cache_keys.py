"""``SPICEManager.enable_ephem_cache`` 的天体名到 NAIF 键映射契约。

单个天体查不到 NAIF 编号只让该天体退回大写名，不影响其余天体。
``spiceypy`` 缺失时全部退回名字。其余异常原样上抛（ADR 0020 决策 4）。
"""

from __future__ import annotations

import pytest
from spiceypy.utils.exceptions import SpiceyError

import e2m2e.data.kernels.manager as manager_mod
from e2m2e.data.kernels.manager import SPICEManager

pytestmark = pytest.mark.data


class _FakeSpice:
    """只实现 ``bods2c`` 的 SPICE 桩。"""

    def __init__(self, mapping: dict[str, int], exc: BaseException | None = None) -> None:
        self.mapping = mapping
        self.exc = exc
        self.calls: list[str] = []

    def bods2c(self, body: str) -> int:
        self.calls.append(body)
        if self.exc is not None:
            raise self.exc
        if body in self.mapping:
            return self.mapping[body]
        raise SpiceyError(f"unknown body {body}")


@pytest.fixture
def captured_targets(monkeypatch: pytest.MonkeyPatch) -> list[tuple[str, str]]:
    """桩掉缓存构建与 Rust 注册，捕获传给 Rust 的 (key, observer) 对。"""
    import e2m2e.data.kernels.ephem_cache as ephem_cache
    import e2m2e.spice_ext as spice_ext

    captured: list[tuple[str, str]] = []
    monkeypatch.setattr(ephem_cache, "build_ephem_cache", lambda *args, **kwargs: object())
    monkeypatch.setattr(spice_ext, "require_rust_extension", lambda *args, **kwargs: None)

    def _enable(targets, frame_pairs, et_start, et_end, *, dt=None, sxform_pairs=None):
        captured.extend((str(key), str(observer)) for key, observer in targets)

    monkeypatch.setattr(spice_ext, "enable_ephem_cache", _enable)
    return captured


def test_unknown_body_only_falls_back_for_itself(
    captured_targets: list[tuple[str, str]], monkeypatch: pytest.MonkeyPatch
) -> None:
    """一个天体查不到 NAIF 编号时，其余天体仍注册编号键。"""
    fake = _FakeSpice({"MOON": 301})
    monkeypatch.setattr(manager_mod, "get_spiceypy", lambda: fake)

    SPICEManager().enable_ephem_cache(["MOON", "BOGUS"], 0.0, 100.0, dt=10.0)

    assert ("301", "EARTH") in captured_targets
    assert ("MOON", "EARTH") in captured_targets
    assert ("BOGUS", "EARTH") in captured_targets
    assert ("BOGUS", "SOLAR SYSTEM BARYCENTER") in captured_targets
    # 每个天体只查一次编号。
    assert fake.calls == ["MOON", "BOGUS"]


def test_missing_spiceypy_falls_back_to_names(
    captured_targets: list[tuple[str, str]], monkeypatch: pytest.MonkeyPatch
) -> None:
    """``spiceypy`` 缺失时全部退回大写名字。"""

    def _missing():
        raise ImportError("spiceypy not installed")

    monkeypatch.setattr(manager_mod, "get_spiceypy", _missing)

    SPICEManager().enable_ephem_cache(["moon"], 0.0, 100.0, dt=10.0)

    assert ("MOON", "EARTH") in captured_targets
    assert all(not key.isdigit() for key, _ in captured_targets)


def test_unexpected_lookup_error_propagates(
    captured_targets: list[tuple[str, str]], monkeypatch: pytest.MonkeyPatch
) -> None:
    """非 SPICE 异常的编程错误原样上抛，不静默退回名字。"""
    fake = _FakeSpice({}, exc=TypeError("simulated programming error"))
    monkeypatch.setattr(manager_mod, "get_spiceypy", lambda: fake)

    with pytest.raises(TypeError, match="simulated programming error"):
        SPICEManager().enable_ephem_cache(["MOON"], 0.0, 100.0, dt=10.0)
