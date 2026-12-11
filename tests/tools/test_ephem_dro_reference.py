"""星历 DRO 短弧参考轨道与长窗口频谱的回归（#991，#996）。

参考轨道按 2 天节点网格上的分块锚定多重打靶构造，频谱在 0.5 天采样上做解调、低通、
抽样与格点最小二乘。默认 pytest 只跑短弧与合成信号，不跑 ±20 年与 ±140 年的长弧。
"""

from __future__ import annotations

import hashlib
import json
import sys
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from kernel_helpers import de430_kernel_file, requires_de430  # noqa: E402

from scripts.research import ephem_dro_reference  # noqa: E402
from scripts.research.dro_model.naff import naff  # noqa: E402
from scripts.research.ephem_dro_kernel import (  # noqa: E402
    DAY_S,
    EXTERNAL_MU,
    LU,
    MU_EARTH,
    S46M_X0,
    TU,
    BatchIntegrator,
    De430Ephemeris,
    PointMassForceModel,
)
from scripts.research.ephem_dro_reference import (  # noqa: E402
    BLOCK_TOLERANCE,
    GUESS_FAST,
    GUESS_STRICT,
    S46M_PRESET,
    SpectrumBand,
    build_reference_orbit,
    danger_indices,
    extend_reference_orbit,
    fit_band_lines,
    lattice_lines,
    main,
    measure_spectrum,
    write_products,
)

_SYMPLECTIC_J = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.eye(3), np.zeros((3, 3))]])


def _axes(position: np.ndarray, velocity: np.ndarray) -> np.ndarray:
    """月球地心状态给出的旋转系 C = [e_x e_y e_z]，e_x 沿地月连线，e_z 沿轨道面法向。"""
    ex = position / np.linalg.norm(position)
    normal = np.cross(position, velocity)
    ez = normal / np.linalg.norm(normal)
    return np.column_stack([ex, np.cross(ez, ex), ez])


#: 参考轨道里逐位比较的数组。
_ORBIT_ARRAYS = (
    "node_states",
    "defects",
    "sample_states",
    "sample_axes",
    "moon_relative_position",
    "moon_relative_velocity",
    "stm_rotating",
    "segment_symplectic_defect",
)


def _block_records(blocks):
    """各块除耗时以外的诊断量。"""
    return [
        (
            block.direction,
            block.block,
            block.start_index,
            block.end_index,
            block.iterations,
            block.max_defect,
            block.tolerance,
            block.converged,
            block.guess,
        )
        for block in blocks
    ]


def _symplectic_defect(phi: np.ndarray) -> np.ndarray:
    """辛缺陷 ``||Phi^T J Phi - J||_F``，按末两维逐个计算。"""
    defect = np.einsum("...ji,jk,...kl->...il", phi, _SYMPLECTIC_J, phi) - _SYMPLECTIC_J
    return np.linalg.norm(defect, axis=(-2, -1))


@pytest.fixture(scope="module")
def ephemeris() -> De430Ephemeris:
    """DE430 记录，内核缺失时整模块跳过。"""
    path = de430_kernel_file()
    if path is None:
        pytest.skip("DE430 kernel (de430.bsp) not available")
    return De430Ephemeris.from_file(path)


@pytest.fixture(scope="module")
def short_orbit(ephemeris: De430Ephemeris):
    """±0.1 年（约 36 天）的短弧参考轨道。"""
    return build_reference_orbit(S46M_PRESET, ephemeris=ephemeris, years_back=0.1, years_fwd=0.1)


@pytest.fixture(scope="module")
def extended_orbit(ephemeris: De430Ephemeris, short_orbit):
    """±0.1 年短弧按 0.1 年一块延拓到 ±0.5 年的参考轨道。"""
    return extend_reference_orbit(
        short_orbit, ephemeris=ephemeris, years_back=0.5, years_fwd=0.5, block_years=0.1
    )


# ---------------------------------------------------------------------------
# 预设
# ---------------------------------------------------------------------------


@pytest.mark.data
def test_preset_carries_research_inputs() -> None:
    """S46m 预设的初值与频率猜测取自研究包 pipeline/dm_presets.m。"""
    assert S46M_PRESET.name == "S46m"
    assert np.array_equal(S46M_PRESET.x0, S46M_X0)
    assert S46M_PRESET.nu_p == 0.9446989242308904
    assert S46M_PRESET.nu_v == 0.7248694651392693
    assert S46M_PRESET.mean_moon_distance_km == 46087.0


# ---------------------------------------------------------------------------
# 参考轨道：分块锚定多重打靶
# ---------------------------------------------------------------------------


@requires_de430
@pytest.mark.orchestration
def test_short_arc_converges_below_continuity_tolerance(short_orbit) -> None:
    """短弧上分块锚定多重打靶收敛，节点连续性缺陷不超过 1e-14。"""
    assert short_orbit.converged
    assert [entry.iteration for entry in short_orbit.history] == list(
        range(1, len(short_orbit.history) + 1)
    )
    assert short_orbit.history[-1].max_defect < 1e-14
    assert np.max(np.linalg.norm(short_orbit.defects, axis=1)) <= 1e-14
    assert all(entry.seconds >= 0.0 for entry in short_orbit.history)


@requires_de430
@pytest.mark.orchestration
def test_anchor_node_is_the_initial_state_half_day_back(short_orbit, ephemeris) -> None:
    """ET -0.5 天的锚定节点等于初值后退 0.5 天的状态。"""
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    xa, _phi = integrator.integrate(S46M_X0, 0.0, -0.5 * DAY_S / TU)

    assert short_orbit.node_et[short_orbit.anchor_index] == -0.5 * DAY_S
    assert np.array_equal(short_orbit.node_states[short_orbit.anchor_index], xa[0])


@requires_de430
@pytest.mark.orchestration
def test_samples_join_nodes_every_half_day(short_orbit) -> None:
    """0.5 天采样等间隔，各段末采样与下一节点相接。"""
    orbit = short_orbit
    segments = orbit.node_et.size - 1

    assert orbit.sample_et.size == 4 * segments + 1
    assert np.all(np.diff(orbit.sample_et) == 0.5 * DAY_S)
    assert orbit.sample_et[0] == orbit.node_et[0]
    assert np.array_equal(orbit.sample_states[0], orbit.node_states[0])
    assert np.max(np.abs(orbit.sample_states[4::4] - orbit.node_states[1:])) <= 1e-14


@requires_de430
@pytest.mark.orchestration
def test_rotating_stm_is_symplectic(short_orbit) -> None:
    """旋转系 STM 保持辛结构，段辛缺陷中位数不超过 1e-14。"""
    orbit = short_orbit

    assert orbit.stm_rotating.shape == (orbit.node_et.size - 1, 4, 6, 6)
    assert np.median(orbit.segment_symplectic_defect) <= 1e-14
    rotating = _symplectic_defect(orbit.stm_rotating)
    assert np.median(rotating) <= 1e-14
    assert rotating.max() <= 1e-13


@requires_de430
@pytest.mark.orchestration
def test_rotating_axes_follow_the_moon(short_orbit, ephemeris) -> None:
    """旋转系第一轴沿地月连线，三轴正交归一，月心相对位置在该系下给出。"""
    orbit = short_orbit
    segments = orbit.node_et.size - 1
    node = np.concatenate([[orbit.node_et[0]], np.repeat(orbit.node_et[:-1], 4)])
    offset = np.concatenate([[0.0], np.tile([0.5, 1.0, 1.5, 2.0], segments)]) * DAY_S
    moon = ephemeris.evaluate_split(node, offset).positions[:, 0]
    axes = orbit.sample_axes

    assert np.allclose(np.einsum("nij,nik->njk", axes, axes), np.eye(3), atol=1e-14)
    unit = moon / np.linalg.norm(moon, axis=1, keepdims=True)
    assert np.allclose(axes[:, :, 0], unit, atol=1e-14)
    relative = np.einsum("nji,nj->ni", axes, orbit.sample_states[:, :3] - moon)
    assert np.allclose(relative, orbit.moon_relative_position, atol=1e-14)


@requires_de430
@pytest.mark.orchestration
def test_moon_distance_stays_in_the_dro_range(short_orbit) -> None:
    """月心距落在 DRO 的 42,000 到 51,000 km 范围内。

    上界取 51,000 km 的依据是研究包记录的同尺寸 S46 月心距 42,284 到 50,278 km，
    以及 ±20 年窗口的实际运行结果 42,294.7 到 50,268.9 km，两组都略高于 50,000 km。
    """
    distance = np.linalg.norm(short_orbit.moon_relative_position, axis=1) * LU

    assert distance.min() >= 42000.0
    assert distance.max() <= 51000.0


# ---------------------------------------------------------------------------
# 参考轨道：10 年分块延拓
# ---------------------------------------------------------------------------


@requires_de430
@pytest.mark.orchestration
def test_block_extension_covers_the_target_window(extended_orbit) -> None:
    """分块延拓覆盖目标窗口，锚定节点留在 ET -0.5 天，连续性与辛缺陷达标。"""
    orbit = extended_orbit

    assert orbit.node_et.size == 184
    assert orbit.node_et[0] == (2 * -91 - 0.5) * DAY_S
    assert orbit.node_et[-1] == (2 * 92 - 0.5) * DAY_S
    assert orbit.anchor_index == 91
    assert orbit.node_et[orbit.anchor_index] == -0.5 * DAY_S
    assert orbit.converged
    assert np.max(np.linalg.norm(orbit.defects, axis=1)) <= 1e-14
    assert np.median(orbit.segment_symplectic_defect) <= 1e-14
    assert orbit.sample_et.size == 4 * 183 + 1
    assert orbit.stm_rotating.shape == (183, 4, 6, 6)


@requires_de430
@pytest.mark.orchestration
def test_block_extension_keeps_the_existing_nodes(short_orbit, extended_orbit) -> None:
    """延拓保留已有节点，锚定节点逐位不变，其余已有节点只在舍入量级上被修正。"""
    known = np.searchsorted(extended_orbit.node_et, short_orbit.node_et)

    assert np.array_equal(extended_orbit.node_et[known], short_orbit.node_et)
    assert np.array_equal(
        extended_orbit.node_states[extended_orbit.anchor_index],
        short_orbit.node_states[short_orbit.anchor_index],
    )
    assert np.allclose(
        extended_orbit.node_states[known], short_orbit.node_states, rtol=0.0, atol=1e-12
    )


@requires_de430
@pytest.mark.orchestration
def test_block_extension_history_marches_block_by_block(short_orbit, extended_orbit) -> None:
    """延拓历史按方向逐块给出，块与块首尾相接，直到窗口两端。"""
    orbit = extended_orbit
    history = orbit.extension
    assert history is not None
    assert history.years_back == 0.5
    assert history.years_fwd == 0.5
    assert history.block_years == 0.1

    known = np.searchsorted(orbit.node_et, short_orbit.node_et)
    forward = [block for block in history.blocks if block.direction == 1]
    backward = [block for block in history.blocks if block.direction == -1]

    assert [block.block for block in forward] == list(range(1, len(forward) + 1))
    assert [block.block for block in backward] == list(range(1, len(backward) + 1))
    assert forward[0].start_index == known[-1]
    assert forward[-1].end_index == orbit.node_et.size - 1
    assert backward[0].start_index == known[0]
    assert backward[-1].end_index == 0
    assert all(a.end_index == b.start_index for a, b in zip(forward, forward[1:], strict=False))
    assert all(a.end_index == b.start_index for a, b in zip(backward, backward[1:], strict=False))
    for block in history.blocks:
        span = block.end_index - block.start_index
        assert span * block.direction > 0
        assert 1 <= abs(span) <= 18
        assert block.end_et_s == orbit.node_et[block.end_index]
        assert 1 <= block.iterations <= 8
        assert np.isfinite(block.max_defect) and block.max_defect >= 0.0
        assert block.tolerance == BLOCK_TOLERANCE
        assert block.converged == (block.max_defect < BLOCK_TOLERANCE)
        assert block.guess == GUESS_STRICT
        assert block.workers == 1
        assert block.seconds >= 0.0


@requires_de430
@pytest.mark.orchestration
def test_block_extension_matches_one_shot_construction(ephemeris, extended_orbit) -> None:
    """分块延拓与一次完成的锚定多重打靶给出同一条轨道。"""
    direct = build_reference_orbit(S46M_PRESET, ephemeris=ephemeris, years_back=0.5, years_fwd=0.5)

    assert np.array_equal(extended_orbit.node_et, direct.node_et)
    assert np.allclose(extended_orbit.node_states, direct.node_states, rtol=0.0, atol=1e-11)


@requires_de430
@pytest.mark.orchestration
def test_asymmetric_extension_matches_one_shot_construction(ephemeris, short_orbit) -> None:
    """向过去与向未来不等宽的分块延拓与一次完成的锚定多重打靶给出同一条轨道。"""
    extended = extend_reference_orbit(
        short_orbit, ephemeris=ephemeris, years_back=0.3, years_fwd=0.5, block_years=0.1
    )
    direct = build_reference_orbit(S46M_PRESET, ephemeris=ephemeris, years_back=0.3, years_fwd=0.5)

    assert np.array_equal(extended.node_et, direct.node_et)
    assert np.allclose(extended.node_states, direct.node_states, rtol=0.0, atol=1e-11)
    assert extended.extension is not None
    assert extended.extension.years_back == 0.3
    assert extended.extension.years_fwd == 0.5


@requires_de430
@pytest.mark.orchestration
def test_parallel_extension_matches_serial_bitwise(ephemeris, short_orbit) -> None:
    """进程池并行与就地计算按同一批划分给出逐位相同的轨道，各块的收敛记录也相同。"""
    serial = extend_reference_orbit(
        short_orbit, ephemeris=ephemeris, years_back=0.5, years_fwd=0.5, block_years=0.1, chunk=8
    )
    parallel = extend_reference_orbit(
        short_orbit,
        ephemeris=ephemeris,
        years_back=0.5,
        years_fwd=0.5,
        block_years=0.1,
        chunk=8,
        workers=2,
    )

    assert parallel.extension is not None and serial.extension is not None
    assert all(block.workers == 2 for block in parallel.extension.blocks)
    for name in _ORBIT_ARRAYS:
        assert np.array_equal(getattr(parallel, name), getattr(serial, name)), name
    assert _block_records(parallel.extension.blocks) == _block_records(serial.extension.blocks)


@requires_de430
@pytest.mark.orchestration
def test_batch_size_does_not_change_the_orbit(ephemeris, short_orbit, extended_orbit) -> None:
    """批大小不改变结果：末批只剩 1 段的划分并入前一批后与整段一批逐位相同。"""
    batched = extend_reference_orbit(
        short_orbit, ephemeris=ephemeris, years_back=0.5, years_fwd=0.5, block_years=0.1, chunk=91
    )

    for name in _ORBIT_ARRAYS:
        assert np.array_equal(getattr(batched, name), getattr(extended_orbit, name)), name


@requires_de430
@pytest.mark.orchestration
def test_parallel_construction_matches_serial_bitwise(ephemeris, short_orbit) -> None:
    """参考轨道构造在进程池并行下与就地计算逐位相同。"""
    parallel = build_reference_orbit(
        S46M_PRESET,
        ephemeris=ephemeris,
        years_back=0.1,
        years_fwd=0.1,
        chunk=8,
        workers=2,
    )

    for name in _ORBIT_ARRAYS:
        assert np.array_equal(getattr(parallel, name), getattr(short_orbit, name)), name
    assert [
        (entry.iteration, entry.max_defect, entry.max_correction_km) for entry in parallel.history
    ] == [
        (entry.iteration, entry.max_defect, entry.max_correction_km)
        for entry in short_orbit.history
    ]


@requires_de430
@pytest.mark.orchestration
def test_failing_direction_stops_the_other(ephemeris, short_orbit, monkeypatch) -> None:
    """一个方向的猜测失败时异常向上传播，另一个方向不再开始新的块。"""
    real = ephem_dro_reference._submit_guess
    started: list[float] = []

    def flaky(integrator, t0, x0, target, *, guess, pool):
        started.append(t0)
        if t0 > 0.0:
            raise RuntimeError("猜测失败")
        return real(integrator, t0, x0, target, guess=guess, pool=pool)

    monkeypatch.setattr(ephem_dro_reference, "_submit_guess", flaky)

    with pytest.raises(RuntimeError, match="猜测失败"):
        extend_reference_orbit(
            short_orbit,
            ephemeris=ephemeris,
            years_back=0.5,
            years_fwd=0.5,
            block_years=0.1,
            workers=2,
        )

    assert len(started) <= 2
    assert sum(1 for t0 in started if t0 < 0.0) <= 1


@requires_de430
@pytest.mark.orchestration
def test_fast_guess_converges_to_the_same_orbit(ephemeris, short_orbit, extended_orbit) -> None:
    """放宽容差的猜测各块仍收敛到块内判据，收敛后的轨道与严格设置一致。"""
    fast = extend_reference_orbit(
        short_orbit,
        ephemeris=ephemeris,
        years_back=0.5,
        years_fwd=0.5,
        block_years=0.1,
        guess=GUESS_FAST,
    )

    assert fast.extension is not None
    assert all(block.guess == GUESS_FAST for block in fast.extension.blocks)
    assert fast.converged
    assert all(block.converged for block in fast.extension.blocks)
    assert np.array_equal(
        fast.node_states[fast.anchor_index],
        extended_orbit.node_states[extended_orbit.anchor_index],
    )
    assert np.allclose(fast.node_states, extended_orbit.node_states, rtol=0.0, atol=1e-11)


@requires_de430
@pytest.mark.orchestration
def test_block_extension_of_the_same_window_changes_nothing(short_orbit, ephemeris) -> None:
    """目标窗口与已有轨道相同时不延拓，节点状态逐位不变。"""
    orbit = extend_reference_orbit(
        short_orbit, ephemeris=ephemeris, years_back=0.1, years_fwd=0.1, block_years=0.1
    )

    assert orbit.extension is None
    assert np.array_equal(orbit.node_states, short_orbit.node_states)


@requires_de430
@pytest.mark.orchestration
def test_chained_extension_keeps_the_whole_history(ephemeris, extended_orbit) -> None:
    """在已延拓的轨道上继续延拓时，历史保留此前的块，下标换到新网格，块序号接着编。"""
    history = extended_orbit.extension
    assert history is not None

    wider = extend_reference_orbit(
        extended_orbit,
        ephemeris=ephemeris,
        years_back=1.0,
        years_fwd=1.0,
        block_years=0.1,
        guess=GUESS_FAST,
    )
    again = extend_reference_orbit(
        extended_orbit, ephemeris=ephemeris, years_back=0.5, years_fwd=0.5, block_years=0.1
    )

    assert wider.extension is not None
    assert wider.extension.years_back == 1.0
    assert wider.extension.years_fwd == 1.0
    shift = int(np.searchsorted(wider.node_et, extended_orbit.node_et[0]))
    assert shift > 0
    assert _block_records(wider.extension.blocks[: len(history.blocks)]) == _block_records(
        replace(block, start_index=block.start_index + shift, end_index=block.end_index + shift)
        for block in history.blocks
    )
    # ±0.5 年到 ±1.0 年每个方向再延拓 91 个节点：5 个整块加 1 个尾块。
    assert len(wider.extension.blocks) == len(history.blocks) + 12
    forward = [block.block for block in wider.extension.blocks if block.direction == 1]
    assert forward == list(range(1, len(forward) + 1))
    for block in wider.extension.blocks:
        assert wider.node_et[block.end_index] == block.end_et_s
    assert all(block.guess == GUESS_FAST for block in wider.extension.blocks[len(history.blocks) :])
    assert wider.converged
    assert again.extension is not None
    assert _block_records(again.extension.blocks) == _block_records(history.blocks)


@requires_de430
@pytest.mark.orchestration
def test_block_iteration_limit_leaves_a_verified_block(ephemeris, short_orbit) -> None:
    """块内判据不可达时块在上限那一遍停下，记录的是复核后的缺陷，全时段打靶仍作补充修正。"""
    orbit = extend_reference_orbit(
        short_orbit,
        ephemeris=ephemeris,
        years_back=0.5,
        years_fwd=0.5,
        block_years=0.1,
        block_tolerance=1e-30,
        max_iterations=2,
    )

    assert orbit.extension is not None
    assert all(block.iterations == 2 for block in orbit.extension.blocks)
    # 记录的是第二遍复核后的缺陷，第一遍的缺陷在 8e-15 到 1e-12 之间。
    assert all(block.max_defect < 5e-15 for block in orbit.extension.blocks)
    # 正向尾块只有一段，修正后缺陷恰好为零，按判据也算收敛，其余各块停在上限。
    assert any(not block.converged for block in orbit.extension.blocks)
    assert np.array_equal(
        orbit.node_states[orbit.anchor_index], short_orbit.node_states[short_orbit.anchor_index]
    )
    assert orbit.converged
    assert np.max(np.linalg.norm(orbit.defects, axis=1)) <= 1e-14


@requires_de430
@pytest.mark.orchestration
def test_block_extension_rejects_unusable_requests(short_orbit, ephemeris) -> None:
    """目标窗口容不下已有轨道、节点不在网格上或分块参数不合法时报错。"""
    with pytest.raises(ValueError, match="不超出目标窗口"):
        extend_reference_orbit(
            short_orbit, ephemeris=ephemeris, years_back=0.05, years_fwd=0.05, block_years=0.1
        )
    with pytest.raises(ValueError, match="不超出目标窗口"):
        extend_reference_orbit(
            short_orbit, ephemeris=ephemeris, years_back=0.05, years_fwd=0.5, block_years=0.1
        )
    with pytest.raises(ValueError, match="须为正"):
        extend_reference_orbit(
            short_orbit, ephemeris=ephemeris, years_back=0.5, years_fwd=0.5, block_years=0.0
        )
    with pytest.raises(ValueError, match="须为正"):
        extend_reference_orbit(
            short_orbit,
            ephemeris=ephemeris,
            years_back=0.5,
            years_fwd=0.5,
            block_years=0.1,
            max_iterations=0,
        )
    with pytest.raises(ValueError, match="须为正"):
        extend_reference_orbit(
            short_orbit,
            ephemeris=ephemeris,
            years_back=0.5,
            years_fwd=0.5,
            block_years=0.1,
            workers=0,
        )
    with pytest.raises(ValueError, match="不小于 2"):
        extend_reference_orbit(
            short_orbit,
            ephemeris=ephemeris,
            years_back=0.5,
            years_fwd=0.5,
            block_years=0.1,
            chunk=1,
        )
    with pytest.raises(ValueError, match="不小于 2"):
        build_reference_orbit(S46M_PRESET, ephemeris=ephemeris, years_back=0.1, chunk=1)
    shifted = replace(short_orbit, node_et=short_orbit.node_et + 1.0)
    with pytest.raises(ValueError, match="节点网格"):
        extend_reference_orbit(
            shifted, ephemeris=ephemeris, years_back=0.5, years_fwd=0.5, block_years=0.1
        )
    with pytest.raises(ValueError, match="连续"):
        gapped = replace(
            short_orbit,
            node_et=np.delete(short_orbit.node_et, 3),
            node_states=np.delete(short_orbit.node_states, 3, axis=0),
        )
        extend_reference_orbit(
            gapped, ephemeris=ephemeris, years_back=0.5, years_fwd=0.5, block_years=0.1
        )


# ---------------------------------------------------------------------------
# 频率分析：NAFF 与频带拟合
# ---------------------------------------------------------------------------


@pytest.mark.theory
def test_naff_recovers_lines_of_a_synthetic_signal() -> None:
    """NAFF 恢复合成信号各谱线的频率、幅度与常数项，按幅度降序给出。"""
    t = np.arange(-200, 201) * 0.25
    y = 0.3 + 1.5 * np.exp(2j * t) + 0.4 * np.exp(-0.7j * t) + 0.05 * np.exp(5j * t)

    result = naff(t, y, 3)

    assert np.allclose(result.omega, [2.0, -0.7, 5.0], atol=1e-7)
    assert np.allclose(result.amplitude, [1.5, 0.4, 0.05], rtol=1e-7)
    assert result.constant == pytest.approx(0.3, abs=1e-9)
    assert result.rayleigh == pytest.approx(2.0 * np.pi / 100.0)
    assert result.residual_rms < 1e-6


@pytest.mark.theory
def test_naff_stops_at_the_noise_floor_and_validates_input() -> None:
    """残差低于阈值时提前停止，常数信号没有谱线，时间网格不合法时报错。"""
    t = np.arange(-50, 51) * 0.5
    result = naff(t, 0.2 + 1.0 * np.exp(1j * t), 5, tolerance=1e-8)

    assert result.omega.size == 1
    assert result.omega[0] == pytest.approx(1.0, abs=1e-7)
    assert naff(t, np.full(t.size, 2.0 + 1.0j), 3).omega.size == 0

    with pytest.raises(ValueError, match="等间距"):
        naff(np.array([0.0, 1.0, 3.0]), np.ones(3), 1)
    with pytest.raises(ValueError, match="不少于"):
        naff(np.array([0.0]), np.ones(1), 1)


@pytest.mark.theory
def test_band_fit_recovers_free_line_and_line_amplitudes() -> None:
    """解调、低通、抽样后的最小二乘恢复载频处的自由谱线与各偏移处格点谱线的幅度。"""
    day = DAY_S / TU
    t = np.arange(-150, 151) * day
    carrier = -0.9447
    offsets = np.array([0.4, -1.3, 4.5])
    lines = np.array([1.0, 0.25, 2.0]) * (1.0 + 0.3j)
    free = 0.7 * np.exp(-0.2j)
    signal = free * np.exp(1j * carrier * t) + sum(
        a * np.exp(1j * (carrier + f) * t) for f, a in zip(offsets, lines, strict=True)
    )

    fit = fit_band_lines(t, signal, carrier, offsets, lowpass_years=0.02, decimation_days=2.0)

    assert abs(fit.free_line) == pytest.approx(abs(free), rel=1e-6)
    assert np.allclose(fit.amplitude, np.abs(lines), rtol=1e-6)
    assert fit.attenuation[2] < 0.5
    assert fit.condition < 100.0
    assert fit.sample_count == 144


@pytest.mark.theory
def test_band_fit_rejects_unusable_windows() -> None:
    """窗口容不下低通核、时间网格不等间距或参数不为正时报错。"""
    day = DAY_S / TU
    t = np.arange(-5, 5) * day

    with pytest.raises(ValueError, match="低通"):
        fit_band_lines(t, np.ones(t.size, dtype=complex), 0.0, np.zeros(0), lowpass_years=0.02)
    with pytest.raises(ValueError, match="等间距"):
        fit_band_lines(np.array([0.0, 1.0, 3.0]), np.ones(3), 0.0, np.zeros(0))
    with pytest.raises(ValueError, match="须为正"):
        fit_band_lines(t, np.ones(t.size, dtype=complex), 0.0, np.zeros(0), lowpass_years=0.0)


# ---------------------------------------------------------------------------
# 长窗口频谱
# ---------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class _SyntheticOrbit:
    """频谱测量所需的最小轨道接口：预设、采样历元与月心旋转系位置。"""

    preset: object
    sample_et: np.ndarray
    moon_relative_position: np.ndarray


@pytest.mark.theory
def test_lattice_lines_follow_the_definition() -> None:
    """格点谱线取 m*omega_D + k.omega_E，遵守宇称、阶数与半宽，偏移按升序给出。"""
    omega_d = S46M_PRESET.expect["omega_d"]
    carrier = -S46M_PRESET.nu_p

    lines = lattice_lines(carrier, omega_d, 0, max_order=8)

    # 两条格点谱线按定义手算：2l - 2l' - 3D 与 -omega_D - 2l + 5D，再减去载频。
    assert lines.offsets == pytest.approx([-0.0004220376091096, 0.0025980241308904], abs=1e-15)
    assert lines.m.tolist() == [-1, 0]
    assert lines.k.tolist() == [[-2, 0, 5, 0], [2, -2, -3, 0]]
    assert lines.order.tolist() == [8, 7]

    # 面外频带只取 k_F 为奇数的格点谱线：omega_D + 2l' - 3F 与 omega_D + l - l' - 3D - F。
    vertical = lattice_lines(S46M_PRESET.nu_v, omega_d, 1, max_order=7)
    assert vertical.offsets == pytest.approx([0.0002781978707307, 0.0006844909507307], abs=1e-15)
    assert vertical.m.tolist() == [1, 1]
    assert vertical.k.tolist() == [[1, -1, -3, -1], [0, 2, 0, -3]]


@pytest.mark.theory
def test_spectrum_defines_six_bands_on_a_synthetic_orbit() -> None:
    """频谱给出六个频带，载频、宇称与研究包一致，扭转频带的自由谱线按代码置零。"""
    day = DAY_S / TU
    t = np.arange(-300, 301) * 0.5 * day
    omega_d = S46M_PRESET.expect["omega_d"]
    rho = np.zeros((t.size, 3))
    rho[:, 0] = 0.12 * np.cos(omega_d * t)
    rho[:, 1] = -0.12 * np.sin(omega_d * t)
    orbit = _SyntheticOrbit(S46M_PRESET, t * TU, rho)

    spectrum = measure_spectrum(orbit, lowpass_years=0.02, decimation_days=2.0)

    assert spectrum.omega_d == pytest.approx(omega_d, abs=1e-7)
    assert spectrum.main_line_km == pytest.approx(0.12 * LU, rel=1e-6)
    assert [band.name for band in spectrum.bands] == [
        "in-plane -nuP",
        "in-plane +nuP",
        "vertical nuV",
        "vertical wD-nuV",
        "vertical wD+nuV",
        "twist (main line)",
    ]
    assert [band.signal for band in spectrum.bands] == [
        "in-plane",
        "in-plane",
        "vertical",
        "vertical",
        "vertical",
        "in-plane",
    ]
    assert [band.parity for band in spectrum.bands] == [0, 0, 1, 1, 1, 0]
    nu_p, nu_v = S46M_PRESET.nu_p, S46M_PRESET.nu_v
    assert [band.carrier for band in spectrum.bands] == pytest.approx(
        [-nu_p, nu_p, nu_v, omega_d - nu_v, omega_d + nu_v, -omega_d]
    )
    assert spectrum.bands[5].free_line_km == 0.0
    assert spectrum.sample_count == 144
    assert spectrum.span_tu == pytest.approx(286 * day)
    assert spectrum.rayleigh == pytest.approx(2.0 * np.pi / (286 * day))
    # 面外信号恒为零，面外指数为零。面内与扭转频带的格点谱线在短窗口上分不开，
    # 最小二乘条件数很大，这里只要求指数有限。
    assert spectrum.i_v == pytest.approx(0.0, abs=1e-9)
    assert all(np.isfinite(value) and value >= 0.0 for value in (spectrum.i_p, spectrum.i_t))

    # 带内格点谱线多于窗口能分辨的自由度，频带标记为未分辨。不带格点谱线时可分辨。
    assert spectrum.bands[0].degrees_of_freedom == pytest.approx(
        3e-3 * spectrum.span_tu / np.pi + 1.0
    )
    assert spectrum.bands[0].offsets.size > 1
    assert not spectrum.bands[0].resolved
    without_lines = measure_spectrum(orbit, lowpass_years=0.02, decimation_days=2.0, max_order=0)
    assert all(band.offsets.size == 0 and band.resolved for band in without_lines.bands)

    # 每个频带自带瑞利分辨率、条件数与 resolved 标记，六个频带共用同一拟合窗口。
    assert all(band.rayleigh == pytest.approx(spectrum.rayleigh) for band in spectrum.bands)
    assert all(band.condition > 1.0 and np.isfinite(band.condition) for band in spectrum.bands)
    assert all(
        band.resolved == (band.offsets.size + 1 <= band.degrees_of_freedom)
        for band in spectrum.bands
    )


@pytest.mark.theory
def test_danger_indices_follow_band_definitions() -> None:
    """I_P 只累加 -nu_p 频带，I_V 累加三个面外频带，I_T 忽略 |f| < 2e-5 的边带。"""

    def band(name: str, offsets: list[float], m: list[int], amplitude_km: list[float]):
        return SpectrumBand(
            name=name,
            signal="x",
            carrier=0.0,
            parity=0,
            free_line_km=0.0,
            condition=1.0,
            rayleigh=1.0,
            degrees_of_freedom=10.0,
            resolved=True,
            sample_count=0,
            offsets=np.array(offsets),
            m=np.array(m),
            order=np.abs(np.array(m)),
            k=np.zeros((len(offsets), 4), dtype=int),
            amplitude_km=np.array(amplitude_km),
            coefficient=np.array(amplitude_km, dtype=complex),
        )

    bands = (
        band("in-plane -nuP", [1e-3, 2e-3], [1, 0], [2.0, 4.0]),
        band("in-plane +nuP", [1e-3], [1], [100.0]),
        band("vertical nuV", [1e-3], [2], [1.0]),
        band("vertical wD-nuV", [1e-3], [0], [3.0]),
        band("vertical wD+nuV", [1e-3], [-1], [2.0]),
        band("twist (main line)", [1e-5, 1e-4, 2e-3], [0, 1, 2], [1.0, 2.0, 3.0]),
    )

    i_p, i_v, i_t = danger_indices(bands, 10.0)

    # sqrt((1.85*2)^2 + (0.10*4)^2)、sqrt(1.85^2 + 0.30^2 + 3.70^2)、sqrt(2000^2 + 150^2)
    assert i_p == pytest.approx(3.721558813185679, rel=1e-12)
    assert i_v == pytest.approx(4.147589661478098, rel=1e-12)
    assert i_t == pytest.approx(2005.617112013158, rel=1e-12)


@requires_de430
@pytest.mark.orchestration
def test_spectrum_runs_on_the_short_arc(short_orbit) -> None:
    """短弧上频谱测量可运行，精修基频等于月心旋转系位置矢量的平均角速率。"""
    spectrum = measure_spectrum(short_orbit, lowpass_years=0.02, decimation_days=2.0)

    # 位置矢量 z = rho_x + i rho_y 每个周期绕月球一周，精修基频是它的平均角速率。
    t = short_orbit.sample_et / TU
    rho = short_orbit.moon_relative_position
    rate = -np.polyfit(t, np.unwrap(np.angle(rho[:, 0] + 1j * rho[:, 1])), 1)[0]

    assert spectrum.omega_d == pytest.approx(rate, abs=5e-3)
    assert spectrum.main_line_km > 0.0
    assert all(np.isfinite(band.free_line_km) for band in spectrum.bands)
    assert all(np.all(np.isfinite(band.amplitude_km)) for band in spectrum.bands)
    assert all(band.sample_count == spectrum.sample_count for band in spectrum.bands)


# ---------------------------------------------------------------------------
# 结果文件与命令行
# ---------------------------------------------------------------------------


@requires_de430
@pytest.mark.orchestration
def test_products_carry_a_manifest_with_checksums(short_orbit, tmp_path) -> None:
    """结果文件目录含参考轨道、频谱与 manifest，manifest 记录输入、诊断与文件校验和。"""
    spectrum = measure_spectrum(short_orbit, lowpass_years=0.02, decimation_days=2.0)

    manifest_path = write_products(tmp_path, short_orbit, spectrum)

    assert manifest_path == tmp_path / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["schema"] == "e2m2e.dro_model/1"
    assert "extension" not in manifest
    assert manifest["reference_orbit"] == "S46m"
    assert manifest["window"]["node_count"] == short_orbit.node_count
    assert manifest["window"]["sample_count"] == short_orbit.sample_et.size
    assert manifest["window"]["sample_interval_s"] == 0.5 * DAY_S
    assert manifest["constants"]["LU_km"] == LU
    assert manifest["constants"]["TU_s"] == TU
    assert manifest["constants"]["external_bodies"][0]["name"] == "Moon"
    assert manifest["input"]["x0"] == S46M_X0.tolist()
    assert manifest["input"]["nu_p"] == S46M_PRESET.nu_p
    assert manifest["convergence"]["converged"] is True
    assert manifest["convergence"]["max_defect"] <= 1e-14
    assert manifest["convergence"]["iterations"][-1]["max_defect"] < 1e-14
    assert manifest["spectrum"]["omega_d"] == pytest.approx(spectrum.omega_d)
    assert manifest["spectrum"]["free_lines_km"].keys() == {band.name for band in spectrum.bands}
    assert len(manifest["spectrum"]["band_notes"]) == 7
    assert {entry["name"] for entry in manifest["files"]} == {
        "reference_orbit.npz",
        "spectrum.json",
    }
    for entry in manifest["files"]:
        data = (tmp_path / entry["name"]).read_bytes()
        assert entry["bytes"] == len(data)
        assert entry["sha256"] == hashlib.sha256(data).hexdigest()
    with np.load(tmp_path / "reference_orbit.npz") as stored:
        assert np.array_equal(stored["node_states"], short_orbit.node_states)
        assert np.array_equal(stored["stm_rotating"], short_orbit.stm_rotating)
        assert np.array_equal(stored["moon_relative_position"], short_orbit.moon_relative_position)
    stored_spectrum = json.loads((tmp_path / "spectrum.json").read_text(encoding="utf-8"))
    assert stored_spectrum["bands"][5]["free_line_km"] == 0.0
    assert len(stored_spectrum["bands"][0]["lines"]) == spectrum.bands[0].offsets.size


@requires_de430
@pytest.mark.orchestration
def test_products_record_the_extension_history(extended_orbit, tmp_path) -> None:
    """扩展轨道的 manifest 记录逐块延拓历史，并按频带给出瑞利分辨率、条件数与 resolved。"""
    spectrum = measure_spectrum(extended_orbit, lowpass_years=0.02, decimation_days=2.0)
    history = extended_orbit.extension
    assert history is not None

    manifest_path = write_products(tmp_path, extended_orbit, spectrum)

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["schema"] == "e2m2e.dro_model/1"
    assert manifest["extension"]["years_back"] == 0.5
    assert manifest["extension"]["years_fwd"] == 0.5
    assert manifest["extension"]["block_years"] == 0.1
    assert manifest["extension"]["block_count"] == len(history.blocks)
    assert manifest["extension"]["all_blocks_converged"] is all(
        block.converged for block in history.blocks
    )
    assert manifest["extension"]["blocks"] == [asdict(block) for block in history.blocks]
    assert manifest["spectrum"]["bands"] == [
        {
            "name": band.name,
            "free_line_km": band.free_line_km,
            "rayleigh_rad_per_tu": band.rayleigh,
            "condition": band.condition,
            "resolved": band.resolved,
        }
        for band in spectrum.bands
    ]
    stored_spectrum = json.loads((tmp_path / "spectrum.json").read_text(encoding="utf-8"))
    assert [band["rayleigh_rad_per_tu"] for band in stored_spectrum["bands"]] == [
        band.rayleigh for band in spectrum.bands
    ]


@requires_de430
@pytest.mark.orchestration
def test_cli_writes_products_for_a_short_window(tmp_path, capsys) -> None:
    """命令行在短窗口上运行成功，写出 manifest 并打印六个频带。"""
    code = main(
        [
            "--years-back",
            "0.1",
            "--years-fwd",
            "0.1",
            "--lowpass-years",
            "0.02",
            "--decimation-days",
            "2",
            "--serial",
            "--output",
            str(tmp_path),
        ]
    )

    assert code == 0
    assert (tmp_path / "manifest.json").is_file()
    manifest = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["spectrum"]["settings"]["max_order"] == 14
    out = capsys.readouterr().out
    assert "S46m" in out
    assert "最近格点谱线离载频" in out
    for name in (
        "in-plane -nuP",
        "in-plane +nuP",
        "vertical nuV",
        "vertical wD-nuV",
        "vertical wD+nuV",
        "twist (main line)",
    ):
        assert name in out


@requires_de430
@pytest.mark.orchestration
def test_cli_extends_a_short_window_block_by_block(tmp_path) -> None:
    """命令行在短窗口上分块延拓到更宽的窗口，写出的 manifest 带延拓历史。"""
    code = main(
        [
            "--years-back",
            "0.1",
            "--years-fwd",
            "0.1",
            "--extend-back",
            "0.5",
            "--extend-fwd",
            "0.5",
            "--block-years",
            "0.1",
            "--lowpass-years",
            "0.02",
            "--decimation-days",
            "2",
            "--workers",
            "2",
            "--guess",
            "fast",
            "--output",
            str(tmp_path),
        ]
    )

    assert code == 0
    manifest = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["window"]["node_count"] == 184
    assert manifest["convergence"]["converged"] is True
    assert manifest["extension"]["block_count"] == 10
    assert manifest["extension"]["all_blocks_converged"] is True
    assert manifest["spectrum"]["settings"]["max_order"] == 13
    assert manifest["extension"]["blocks"][0]["workers"] == 2
    assert manifest["extension"]["blocks"][0]["guess"] == {
        "rtol": 1e-9,
        "atol": 1e-13,
        "max_step": 0.5,
    }


@requires_de430
@pytest.mark.orchestration
def test_cli_extends_to_an_asymmetric_window(tmp_path) -> None:
    """命令行把短窗口延拓到向过去与向未来不等宽的窗口，manifest 记下两个方向的目标。"""
    code = main(
        [
            "--years-back",
            "0.1",
            "--years-fwd",
            "0.1",
            "--extend-back",
            "0.3",
            "--extend-fwd",
            "0.5",
            "--block-years",
            "0.1",
            "--lowpass-years",
            "0.02",
            "--decimation-days",
            "2",
            "--serial",
            "--guess",
            "fast",
            "--output",
            str(tmp_path),
        ]
    )

    assert code == 0
    manifest = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["extension"]["years_back"] == 0.3
    assert manifest["extension"]["years_fwd"] == 0.5
    assert manifest["window"]["node_et_start_s"] == (2 * -54 - 0.5) * DAY_S
    assert manifest["window"]["node_et_end_s"] == (2 * 92 - 0.5) * DAY_S
    assert manifest["convergence"]["converged"] is True


@pytest.mark.orchestration
def test_cli_rejects_a_half_specified_extension_window(capsys) -> None:
    """只给一个方向的延拓目标时命令行报错退出，不取缺省值。"""
    with pytest.raises(SystemExit) as only_back:
        main(["--extend-back", "0.5"])
    assert only_back.value.code == 2
    assert "同时给出" in capsys.readouterr().err


@requires_de430
@pytest.mark.orchestration
def test_rotating_stm_maps_from_node_axes_to_sample_axes(short_orbit, ephemeris) -> None:
    """旋转系 STM 的输入端是节点处的旋转系，输出端是各采样处的旋转系。"""
    orbit = short_orbit
    integrator = BatchIntegrator(PointMassForceModel(MU_EARTH, EXTERNAL_MU), ephemeris)
    keep = (4, 8, 12, 16)
    for j in (0, 5, orbit.node_et.size - 2):
        node = orbit.node_et[j]
        result = integrator.integrate_segments(node, orbit.node_states[j], with_stm=True, keep=keep)
        assert result.sample_stm is not None
        start = ephemeris.evaluate_split(node, 0.0)
        c0 = _axes(start.positions[0, 0], start.velocities[0, 0])
        for k in range(4):
            end = ephemeris.evaluate_split(node, (k + 1) * 0.5 * DAY_S)
            ck = _axes(end.positions[0, 0], end.velocities[0, 0])
            phi = result.sample_stm[k, 0]
            expected = np.block(
                [
                    [ck.T @ phi[:3, :3] @ c0, ck.T @ phi[:3, 3:] @ c0],
                    [ck.T @ phi[3:, :3] @ c0, ck.T @ phi[3:, 3:] @ c0],
                ]
            )
            assert np.allclose(orbit.stm_rotating[j, k], expected, atol=1e-12)
