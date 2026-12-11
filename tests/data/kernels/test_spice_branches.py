"""SPICEManager 未覆盖分支测试（无需真实内核）。

覆盖内核文件缺失、GM 缓存、闰秒内核搜索。
"""

import logging
from unittest.mock import MagicMock, patch

import pytest

from e2m2e.data.constants import EARTH, MOON, SUN
from e2m2e.data.kernels.manager import SPICEManager

pytestmark = pytest.mark.data


class TestLoadKernelFileNotFound:
    def test_raises_for_missing_file(self):
        mgr = SPICEManager()
        with pytest.raises(FileNotFoundError, match="Kernel file not found"):
            mgr.load_kernel("/nonexistent/path.bsp")


class TestGetGmFromBodies:
    def test_earth_gm_from_bodies(self):
        mgr = SPICEManager()
        gm = mgr.get_gm("EARTH")
        assert gm == EARTH.gm_by_datum["DE440"]

    def test_moon_gm_from_bodies(self):
        mgr = SPICEManager()
        gm = mgr.get_gm("MOON")
        assert gm == MOON.gm_by_datum["DE440"]

    def test_sun_gm_from_bodies(self):
        mgr = SPICEManager()
        gm = mgr.get_gm("SUN")
        assert gm == SUN.gm_by_datum["DE440"]

    def test_case_insensitive_lookup(self):
        mgr = SPICEManager()
        assert mgr.get_gm("earth") == EARTH.gm_by_datum["DE440"]


class TestFindEphemerisKernelNonexistent:
    def test_nonexistent_dir_raises(self):
        mgr = SPICEManager()
        with pytest.raises(FileNotFoundError):
            mgr.find_ephemeris_kernel("/nonexistent/dir")


class TestFindLeapsecondsKernel:
    def test_returns_none_for_empty_paths(self):
        from e2m2e.data.kernels.manager import _find_leapseconds_kernel

        with patch("e2m2e.data.kernels.manager._LEAPSECOND_SEARCH_PATHS", ["", "/nonexistent"]):
            result = _find_leapseconds_kernel()
            assert result is None


def _write_lsk(path, *entries: str) -> None:
    """写一份只保留 DELTET/DELTA_AT 的最小 LSK，entries 按内核列表原样拼接。"""
    body = "\n                    ".join(entries)
    path.write_text(
        f"KPL/LSK\n\n\\begindata\nDELTET/DELTA_AT = ( {body} )\n\n\\begintext\n",
        encoding="utf-8",
    )


class TestFindLeapsecondsKernelSelection:
    """同目录多份 .tls 时选闰秒表覆盖最新的一份，而非第一个命中的文件。"""

    def test_picks_kernel_with_latest_leap_second(self, tmp_path):
        from e2m2e.data.kernels.manager import _find_leapseconds_kernel

        _write_lsk(tmp_path / "naif0011.tls", "36, @2015-JUL-1")
        _write_lsk(tmp_path / "naif0012.tls", "36, @2015-JUL-1", "37, @2017-JAN-1")

        assert _find_leapseconds_kernel([str(tmp_path)]) == str(tmp_path / "naif0012.tls")

    def test_selection_independent_of_file_name_order(self, tmp_path):
        from e2m2e.data.kernels.manager import _find_leapseconds_kernel

        latest = tmp_path / "a_latest.tls"
        older = tmp_path / "z_older.tls"
        _write_lsk(latest, "36, @2015-JUL-1", "37, @2017-JAN-1")
        _write_lsk(older, "36, @2015-JUL-1")

        assert _find_leapseconds_kernel([str(tmp_path)]) == str(latest)

    def test_single_kernel_unchanged(self, tmp_path):
        from e2m2e.data.kernels.manager import _find_leapseconds_kernel

        only = tmp_path / "naif0011.tls"
        _write_lsk(only, "36, @2015-JUL-1")

        assert _find_leapseconds_kernel([str(tmp_path)]) == str(only)

    def test_search_path_priority_not_crossing_directories(self, tmp_path):
        from e2m2e.data.kernels.manager import _find_leapseconds_kernel

        first = tmp_path / "first"
        second = tmp_path / "second"
        first.mkdir()
        second.mkdir()
        older = first / "naif0011.tls"
        _write_lsk(older, "36, @2015-JUL-1")
        _write_lsk(second / "naif0012.tls", "37, @2017-JAN-1")

        assert _find_leapseconds_kernel([str(first), str(second)]) == str(older)

    def test_unparseable_candidates_are_deterministic(self, tmp_path):
        from e2m2e.data.kernels.manager import _find_leapseconds_kernel

        (tmp_path / "a.tls").write_text("fake tls", encoding="utf-8")
        (tmp_path / "b.tls").write_text("fake tls", encoding="utf-8")

        # 都解析不出闰秒表时按路径字典序取最后一份，不抛异常。
        assert _find_leapseconds_kernel([str(tmp_path)]) == str(tmp_path / "b.tls")


class TestRepoLeapsecondsEndToEnd:
    """仓库 kernels/ 下 naif0011 与 naif0012 并存时按最新闰秒表换算。"""

    @pytest.mark.spice
    def test_repo_kernels_use_latest_leapsecond_table(self, isolated_leapsecond_state):
        import spiceypy as sp

        from e2m2e.data.kernels import manager as manager_mod

        kernels = manager_mod._REPO_ROOT / "kernels"
        if not (kernels / "naif0011.tls").is_file() or not (kernels / "naif0012.tls").is_file():
            pytest.skip(f"repo leapseconds kernels not found: {kernels}")

        assert manager_mod._find_leapseconds_kernel([str(kernels)]) == str(kernels / "naif0012.tls")

        SPICEManager()._ensure_leapseconds(search_dir=str(kernels))
        assert SPICEManager._leapseconds_python_loaded is True

        et_2017 = sp.str2et("2017-01-01T00:00:00")
        assert abs(sp.deltet(et_2017, "ET") - 69.184) < 0.01
        assert sp.et2utc(et_2017, "ISOC", 3) == "2017-01-01T00:00:00.000"
        # 2017 年闰秒生效之前仍按 36 秒计算。
        assert abs(sp.deltet(sp.str2et("2016-12-31T00:00:00"), "ET") - 68.184) < 0.01

        from e2m2e.spice_ext import spice_furnsh

        if spice_furnsh is None:
            pytest.skip("Rust spice_ext extension not available")
        assert SPICEManager._leapseconds_native_loaded is True
        assert SPICEManager._leapseconds_native_instances == 1
        from e2m2e.integrators import batch_et_to_utc_py

        year, month, day, hour, minute, second = batch_et_to_utc_py([et_2017])
        assert (year[0], month[0], day[0], hour[0], minute[0], second[0]) == (
            2017,
            1,
            1,
            0,
            0,
            0.0,
        )


@pytest.fixture
def isolated_leapsecond_state():
    """隔离闰秒加载状态与仓库 kernels/ 目录，避免类变量跨测试串扰。"""
    _reset_leapsecond_state()
    # 把默认搜索路径指向不存在的目录，确保只依赖测试自造的文件。
    with patch(
        "e2m2e.data.kernels.manager._LEAPSECOND_SEARCH_PATHS",
        ["", "/nonexistent/isolated"],
    ):
        yield
    _reset_leapsecond_state()


def _reset_leapsecond_state() -> None:
    """清空两池的闰秒加载簿记。"""
    SPICEManager._leapseconds_python_loaded = False
    SPICEManager._leapseconds_native_loaded = False
    SPICEManager._leapseconds_native_instances = 0
    SPICEManager._leapseconds_path = None


class TestLoadKernelAutoLoadsLeapseconds:
    """load_kernel 应在被加载 .bsp 的同级目录查找并自动加载 .tls。"""

    def test_sibling_dir_leapseconds_loaded(self, tmp_path, isolated_leapsecond_state):
        tls_path = tmp_path / "naif0012.tls"
        bsp_path = tmp_path / "de440s.bsp"
        tls_path.write_text("fake tls")
        bsp_path.write_bytes(b"fake bsp")

        fake_spice = MagicMock()
        with (
            patch("e2m2e.data.kernels.manager.get_spiceypy", return_value=fake_spice),
            # 屏蔽 Rust cspice furnsh：假 bsp 进 cspice 会报错，且与闰秒逻辑无关。
            patch("e2m2e.spice_ext.spice_furnsh", None),
        ):
            mgr = SPICEManager()
            mgr.load_kernel(str(bsp_path))

        # 闰秒内核（同级目录）应先于 .bsp 被 furnsh。Rust 桥被屏蔽时只加载 Python 池。
        assert SPICEManager._leapseconds_python_loaded is True
        assert SPICEManager._leapseconds_native_loaded is False
        assert SPICEManager._leapseconds_native_instances == 0
        loaded = [call.args[0] for call in fake_spice.furnsh.call_args_list]
        assert str(tls_path) in loaded
        assert loaded[0] == str(tls_path)
        assert str(bsp_path) in loaded

    def test_missing_leapseconds_warns_without_raising(
        self, tmp_path, isolated_leapsecond_state, caplog
    ):
        # 仅放 .bsp，无任何 .tls。
        bsp_path = tmp_path / "de440s.bsp"
        bsp_path.write_bytes(b"fake bsp")

        fake_spice = MagicMock()
        with (
            patch("e2m2e.data.kernels.manager.get_spiceypy", return_value=fake_spice),
            patch("e2m2e.spice_ext.spice_furnsh", None),
        ):
            mgr = SPICEManager()
            with caplog.at_level(logging.WARNING, logger="e2m2e.data.kernels.manager"):
                # 不应抛异常：用户仍可自行 furnsh。
                mgr.load_kernel(str(bsp_path))

        # 未找到 .tls：标志保持 False（允许重试），仅 .bsp 被 furnsh。
        assert SPICEManager._leapseconds_python_loaded is False
        assert SPICEManager._leapseconds_native_loaded is False
        loaded = [call.args[0] for call in fake_spice.furnsh.call_args_list]
        assert loaded == [str(bsp_path)]
        assert any("naif0012.tls" in r.message for r in caplog.records)
        assert any("NOLEAPSECONDS" in r.message for r in caplog.records)


class TestSpiceFurnshSmoke:
    """spice_furnsh 将内核文件加载到 Rust 侧内核后端（与 Python 的 spiceypy 池独立）。"""

    @pytest.mark.spice
    def test_furnsh_loads_kernel_successfully(self):
        """furnsh 一个真实内核文件不抛异常（Rust cspice 静默加载）。"""
        from e2m2e.integrators import spice_furnsh

        # naif0012.tls 是项目仓库内置的闰秒内核
        kernel_path = "kernels/naif0012.tls"
        spice_furnsh(kernel_path)
        # 函数签名返回 ()，不抛异常即成功。
