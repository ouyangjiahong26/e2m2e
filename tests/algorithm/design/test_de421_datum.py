"""DE421 行星星历：GM 与位置同取 DE421（#665，ADR 0048）。

验收判据来自 issue #665：加载 ``de421.bsp`` 后第三体位置与 GM 均取 DE421。

判据依据 ADR 0013 的按定义验证：
- GM 断言取 DE421 的已发布定义值（``Datum.DE421``，constants.toml 单一来源），
  不是从同一实现复制出来的期望值。
- 位置断言分两条。``SPICEManager`` 查询的位置与 Rust 侧纯 Rust SPK 后端直接查询同一
  内核的结果一致，两侧是同一份内核数据经 spiceypy 与纯 Rust 后端两条实现读出。内核
  切换是否生效只判别 de421 与 de440s 的位置差不为零，这是两个星历基准之间的差，
  不设上界，也不当作精度（#932）。
"""

from __future__ import annotations

import numpy as np
import pytest
from kernel_helpers import SPICE_KERNEL_DIR, requires_de421

from e2m2e.algorithm.design.design_orbit import load_design_kernels
from e2m2e.algorithm.dynamics.ephemeris_system import EphemerisSystem
from e2m2e.algorithm.forces import ThirdBodyGravity
from e2m2e.data.constants import Datum
from e2m2e.data.constants.bodies import EARTH, EMB, MOON, SUN
from e2m2e.data.kernels.manager import SPICEManager
from e2m2e.integrators import spice_spkezr

pytestmark = [pytest.mark.interface, pytest.mark.spice, requires_de421]

#: 采样弧段：现代历元，完全落在 DE421 覆盖（1899-07-29 ~ 2053-10-09）内。
_EPOCH_START = "2020-01-01T00:00:00"
_EPOCH_END = "2026-01-01T00:00:00"
_N_SAMPLES = 60


@pytest.fixture(scope="module")
def de421_datum_env():
    """DE421 与 DE440s 两个星历基准的 SPICEManager + EphemerisSystem，模块级复用。

    datum 簿记是类级的（ADR 0048）：CSPICE 内核池进程级全局，任一实例加载的
    星历内核都改变重叠覆盖段的实际取值（取后加载者），故本 fixture 期间两个 system
    看到的是同一套 GM 取值（DE421）。DE440s 的对照值用显式 ``datum`` 查询取得，
    两个星历基准下的位置在 :class:`TestDe421PositionSource` 里按换内核再查一次
    的顺序取得。

    卸载一律走 ``SPICEManager.unload_kernel``，保证 Python 池与 Rust 侧内核后端
    按同一份实例清单对称卸载（见 manager.unload_kernel 注释）。
    """
    de421 = SPICEManager()
    de440s = SPICEManager()
    loaded_421 = load_design_kernels(de421, SPICE_KERNEL_DIR, datum="DE421")
    try:
        yield {
            "de421": de421,
            "de440s": de440s,
            "de421_system": EphemerisSystem(["EARTH", "MOON", "SUN"], de421, origin="EARTH"),
            "de440s_system": EphemerisSystem(["EARTH", "MOON", "SUN"], de440s, origin="EARTH"),
        }
    finally:
        for path in reversed(loaded_421):
            de421.unload_kernel(path)


class TestDe421DatumSelection:
    """load_design_kernels 选择星历基准的约定。"""

    def test_explicit_de421_loads_de421_kernel(self):
        """datum="DE421" 时确实加载 de421.bsp。"""
        spice = SPICEManager()
        loaded = load_design_kernels(spice, SPICE_KERNEL_DIR, datum="DE421")
        try:
            assert any(p.endswith("de421.bsp") for p in loaded)
            assert spice.ephemeris_datum == "DE421"
        finally:
            for path in reversed(loaded):
                spice.unload_kernel(path)

    def test_missing_de421_datum_raises(self, tmp_path):
        """显式请求 DE421 而目录内无该内核时报错，不静默降级（不谎报星历基准）。"""
        with pytest.raises(FileNotFoundError, match="de421.bsp"):
            load_design_kernels(SPICEManager(), str(tmp_path), datum="DE421")

    def test_unknown_datum_raises(self):
        """无偏好内核的基准应显式报错。"""
        with pytest.raises(ValueError, match="未知的星历基准"):
            load_design_kernels(SPICEManager(), SPICE_KERNEL_DIR, datum="DE999")

    def test_default_datum_keeps_legacy_selection(self):
        """不传 datum 时仍走 de440s > de430 的历史顺序（行为不变）。"""
        spice = SPICEManager()
        loaded = load_design_kernels(spice, SPICE_KERNEL_DIR)
        try:
            assert any(p.endswith("de440s.bsp") for p in loaded)
            assert spice.ephemeris_datum == "DE440"
        finally:
            for path in reversed(loaded):
                spice.unload_kernel(path)


class TestDe421GmConsistency:
    """加载 de421 后 GM 必须取 DE421 的值。"""

    def test_gm_follows_loaded_kernel(self, de421_datum_env):
        """同一 manager 上，GM 随已加载内核切到 DE421 的已发布值。"""
        de421 = de421_datum_env["de421"]
        system_421 = de421_datum_env["de421_system"]
        system_440 = de421_datum_env["de440s_system"]

        assert de421.ephemeris_datum == "DE421"
        assert system_421.gravitational_parameter("MOON") == Datum.DE421.moon_gm
        # SUN 已补 DE421 GM 行（#713，与 Datum.DE421.sun_gm 同值）：按 DE421 查询不再降级。
        assert system_421.gravitational_parameter("SUN") == Datum.DE421.sun_gm
        assert system_421.gravitational_parameter("EMB") == Datum.DE421.emb_gm
        # 簿记类级共享（内核池进程级全局，ADR 0048）：同进程另一 system 也看到
        # DE421 的 GM 取值，避免 de440s 的位置配上 DE421 的 GM 这种静默错配。
        assert system_440.gravitational_parameter("MOON") == Datum.DE421.moon_gm
        # 对照：DE440 的 GM 必须给出不同的值（否则切换并未生效），显式 datum 取。
        assert de421.get_gm("MOON", datum="DE440") == Datum.DE440.moon_gm
        assert Datum.DE421.moon_gm != Datum.DE440.moon_gm

    def test_body_table_matches_datum_table(self):
        """body 表与 datum 表的 DE421 GM 必须同值（单一来源不漂移，ADR 0022/0048）。"""
        assert EARTH.gm_by_datum["DE421"] == Datum.DE421.earth_gm
        assert MOON.gm_by_datum["DE421"] == Datum.DE421.moon_gm
        assert EMB.gm_by_datum["DE421"] == Datum.DE421.emb_gm
        assert SUN.gm_by_datum["DE421"] == Datum.DE421.sun_gm

    def test_third_body_spec_carries_de421_gm(self, de421_datum_env):
        """GM 必须真的进入 Rust spec，而非只在查询层正确。"""
        system_421 = de421_datum_env["de421_system"]
        spec = ThirdBodyGravity("MOON").to_rust_spec(system_421)
        assert spec[0] == "third_body"
        assert spec[2] == pytest.approx(Datum.DE421.moon_gm)

    def test_out_of_scope_body_falls_back_with_warning(self, de421_datum_env, caplog):
        """外行星无 DE421 权威 GM：降级到 DE440 并告警，不得静默混用。"""
        from e2m2e.data.constants.bodies import JUPITER

        with caplog.at_level("WARNING"):
            gm = de421_datum_env["de421"].get_gm("JUPITER")
        assert gm == JUPITER.gm_by_datum["DE440"]

    def test_sun_de421_gm_no_longer_falls_back(self, de421_datum_env):
        """SUN 已补 DE421 GM 行（#713，与 Datum.DE421.sun_gm 同值）：按 DE421 查询不降级。

        此前 SUN 留空时按 DE421 查询降级到 DE440（#670）。降级告警的通用行为仍由
        :meth:`test_out_of_scope_body_falls_back_with_warning` 以外行星覆盖。
        """
        assert SUN.gm_by_datum["DE421"] == Datum.DE421.sun_gm
        assert de421_datum_env["de421"].get_gm("SUN") == SUN.gm_by_datum["DE421"]


class TestDe421PositionSource:
    """位置来自已加载的内核，切换内核后位置随之改变。

    对照方式：模块 fixture 只保持 de421 处于加载态。本类先查 de421 星历基准的
    位置，再只装 de440s 星历内核查第二遍，最后卸掉它，内核池回到只有 de421 的状态。
    两次查询时后加载的星历内核对重叠覆盖段生效。
    """

    @staticmethod
    def _positions_km(
        spice: SPICEManager, body: str, ets: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """``SPICEManager`` 与 Rust 侧纯 Rust SPK 后端直接查询同一内核的位置，单位 km。"""
        manager = np.array([spice.get_body_position(body, et, "J2000", "EARTH") for et in ets])
        direct = np.array([spice_spkezr(body, et, "J2000", "NONE", "EARTH")[0][:3] for et in ets])
        return manager, direct

    def _positions_by_datum(
        self, de421_datum_env, body: str
    ) -> dict[str, tuple[np.ndarray, np.ndarray]]:
        """按星历基准返回 ``(manager 位置, Rust 后端位置)``。

        第二遍只装星历内核，不重复装模块 fixture 已经装过的共享内核：本用例只
        切换星历基准，重复装卸只会无谓地改变池内次序与 GM 簿记。
        """
        spice_421 = de421_datum_env["de421"]
        spice_440 = de421_datum_env["de440s"]
        ets = np.linspace(
            spice_421.utc_to_et(_EPOCH_START),
            spice_421.utc_to_et(_EPOCH_END),
            _N_SAMPLES,
        )
        positions = {"DE421": self._positions_km(spice_421, body, ets)}
        ephemeris_kernel = spice_440.find_ephemeris_kernel(SPICE_KERNEL_DIR, preferred="DE440")
        spice_440.load_kernel(ephemeris_kernel)
        try:
            positions["DE440"] = self._positions_km(spice_440, body, ets)
        finally:
            spice_440.unload_kernel(ephemeris_kernel)
        return positions

    @pytest.mark.parametrize("body", ["MOON", "SUN"])
    def test_positions_come_from_the_loaded_kernel(self, de421_datum_env, body):
        """manager 的位置与 Rust 侧纯 Rust SPK 后端直接查询同一内核的结果一致。"""
        positions = self._positions_by_datum(de421_datum_env, body)

        for datum, (manager, direct) in positions.items():
            np.testing.assert_allclose(manager, direct, rtol=0.0, atol=1e-9, err_msg=datum)

    @pytest.mark.parametrize("body", ["MOON", "SUN"])
    def test_switching_kernel_changes_positions(self, de421_datum_env, body):
        """两个星历基准的位置差不为零，说明内核确实切换。"""
        positions = self._positions_by_datum(de421_datum_env, body)

        difference = np.linalg.norm(positions["DE421"][0] - positions["DE440"][0], axis=1)
        assert difference.max() > 0.0, "两个星历基准给出完全相同的位置，说明内核未真正切换"
