"""Python（spiceypy）与 Rust 侧内核后端的双池一致性测试。

Rust 侧自 ADR 0051 与 ADR 0056 起是纯 Rust 后端：星历走 native SPK 注册表，
帧旋转走 native 帧池，时间走 native 时间池，查询不跨 cspice FFI；Rust 侧另有
一份 cspice 池只用于内核注册与校验。两套池互不共享，``SPICEManager.load_kernel``
是唯一在两侧同时 furnsh + boddef 的入口，两侧都按实例计数。本测试经诊断 API
``spice_spkezr`` 从 Python 直接查询 Rust 后端，对比两侧结果，守护同步不被破坏。

- ``test_spkezr_dual_consistency_by_id``：用 NAIF ID 查询，守内核**数据**同步。
- ``test_spkezr_dual_consistency_by_name``：用名字查询，守 **boddef** 同步
  （两侧都须把 "MARS" 解析成质心 ID 4，否则 de440 不含本体段会报错）。
- ``test_rust_query_no_kernel_clear_error``：Rust 侧无内核时，诊断 API 应抛
  项目语境错误（含“无内核加载”、不含裸 CSPICE 码）。用子进程隔离 Rust 全局
  状态——主进程的其他测试可能已 furnsh 过 Rust 侧且无法 unload。
- ``test_repeated_load_survives_until_last_unload``：同一内核加载两次卸载一次后
  两侧仍可查询且一致，末次卸载后两侧都失效（装卸按实例计数）。同样用子进程
  隔离两侧的进程级状态。
"""

from __future__ import annotations

import os
import subprocess
import sys

import numpy as np
import pytest
import spiceypy
from kernel_helpers import SPICE_KERNEL_DIR

from e2m2e.integrators import spice_spkezr

pytestmark = [
    pytest.mark.data,
    pytest.mark.spice,
]


def test_spkezr_dual_consistency_by_id(spice_manager):
    """两侧 spkezr 用 NAIF ID 查询应数值一致（守内核数据同步）。"""
    et = 0.0  # J2000，de440 覆盖范围内
    py_state, _py_lt = spiceypy.spkezr("399", et, "J2000", "NONE", "10")
    rust_state, _rust_lt = spice_spkezr("399", et, "J2000", "NONE", "10")
    np.testing.assert_allclose(py_state, rust_state, atol=1e-9)


def test_spkezr_dual_consistency_by_name(spice_manager):
    """两侧 spkezr 用名字查询应数值一致（守 boddef 同步：MARS→质心 4）。"""
    et = 0.0
    py_state, _py_lt = spiceypy.spkezr("MARS", et, "J2000", "NONE", "10")
    rust_state, _rust_lt = spice_spkezr("MARS", et, "J2000", "NONE", "10")
    np.testing.assert_allclose(py_state, rust_state, atol=1e-9)


def test_rust_query_no_kernel_clear_error():
    """Rust 侧内核后端无内核时，spice_spkezr 抛项目语境错误（子进程隔离）。"""
    # 子进程：全新 Python 解释器，Rust 侧内核池与 cspice 全局状态都干净（未 furnsh）。
    # 主进程内 Rust 侧可能已被其他测试 furnsh 且无 unload 包装，无法清理。
    code = (
        "from e2m2e.integrators import spice_spkezr\n"
        "try:\n"
        "    spice_spkezr('399', 0.0, 'J2000', 'NONE', '10')\n"
        "    print('NO_ERROR')\n"
        "except RuntimeError as e:\n"
        "    print('ERROR:', str(e))\n"
        "except Exception as e:\n"
        "    print('OTHER:', type(e).__name__, str(e))\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=False
    )
    output = result.stdout + result.stderr
    assert "ERROR:" in output, f"期望 RuntimeError（项目语境错误），实际输出: {output!r}"
    assert "无内核加载" in output, f"错误信息应含'无内核加载'，实际: {output!r}"
    # 不含裸 CSPICE 内部错误码（项目语境错误优先于内部码翻译）
    assert "SPKINSUFFDATA" not in output, f"不应含裸 CSPICE 码，实际: {output!r}"


def test_unload_kernel_removes_rust_kernel(spice_kernel_path):
    """SPICEManager.unload_kernel 应对称卸载 Rust 侧内核。

    load_kernel 双 furnsh（Python 池 + Rust 后端），unload_kernel 也须
    双侧卸载：否则 Rust 侧内核池残留已卸载文件，测试结果依赖同进程
    执行顺序（先跑过加载内核的测试会让后续测试的 Rust 查询侥幸成功）。
    用子进程隔离 Rust 全局状态，验证 unload 后 Rust 侧 spkezr 报项目语境错误
    （native 注册表为空时的“无内核加载”消息，ADR 0051 决策 2；闰秒内核常驻
    两侧实例，与 Python 侧 ``_ensure_leapseconds`` 对称，不参与 unload——
    详见 manager.load_kernel 注释）。
    """
    code = (
        "from e2m2e.integrators import spice_spkezr\n"
        "from e2m2e.data.kernels.manager import SPICEManager\n"
        f"K = {spice_kernel_path!r}\n"
        "m = SPICEManager()\n"
        "m.load_kernel(K)\n"
        "try:\n"
        "    spice_spkezr('399', 0.0, 'J2000', 'NONE', '10')\n"
        "    print('LOADED_OK')\n"
        "except RuntimeError:\n"
        "    print('LOADED_FAIL')\n"
        "m.unload_kernel(K)\n"
        "try:\n"
        "    spice_spkezr('399', 0.0, 'J2000', 'NONE', '10')\n"
        "    print('UNLOADED_STILL_OK')\n"
        "except RuntimeError as e:\n"
        "    print('UNLOADED_FAIL', str(e))\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=False
    )
    output = result.stdout + result.stderr
    assert "LOADED_OK" in output, f"load 后 Rust 侧应可查询，实际: {output!r}"
    assert "UNLOADED_FAIL" in output, f"unload 后 Rust 侧应无内核，实际: {output!r}"
    assert "UNLOADED_STILL_OK" not in output, f"Rust 侧应已卸载，实际: {output!r}"
    # SPK 已卸载的精确信号：native 注册表为空，查询报项目语境错误（ADR 0051
    # 决策 2：空注册表直接报项目语境错误，不回退 CSPICE）。
    assert "无内核加载" in output, f"错误应为项目语境的无内核消息，实际: {output!r}"
    assert "NOLOADEDFILES" not in output, f"不应回退 CSPICE 报裸内核码，实际: {output!r}"


def test_repeated_load_survives_until_last_unload(spice_kernel_path):
    """同一内核加载两次卸载一次后两侧仍可查询，末次卸载后两侧都失效（#938）。

    两侧都按实例计数：CSPICE ``unload`` 抹掉最近一次 ``furnsh``，Rust 侧清单
    同样计数。Rust 侧若按路径去重，第一次卸载就会把内核从 native 三池整体移除，
    出现 Python 还能查、Rust 报未知参考帧或找不到数据的静默分叉。用子进程隔离
    两侧的进程级状态。
    """
    code = (
        "import spiceypy\n"
        "from e2m2e.data.kernels.manager import SPICEManager\n"
        "from e2m2e.integrators import spice_spkezr\n"
        f"K = {spice_kernel_path!r}\n"
        "m = SPICEManager()\n"
        "m.load_kernel(K)\n"
        "m.load_kernel(K)\n"
        "\n"
        "def probe(tag):\n"
        "    try:\n"
        "        py_state, _ = spiceypy.spkezr('399', 0.0, 'J2000', 'NONE', '10')\n"
        "    except Exception:\n"
        "        py_state = None\n"
        "    try:\n"
        "        rust_state, _ = spice_spkezr('399', 0.0, 'J2000', 'NONE', '10')\n"
        "    except Exception as exc:\n"
        "        rust_state = None\n"
        "        print(tag, 'RUST_ERR', exc)\n"
        "    print(\n"
        "        tag,\n"
        "        'PY_OK' if py_state is not None else 'PY_FAIL',\n"
        "        'RUST_OK' if rust_state is not None else 'RUST_FAIL',\n"
        "    )\n"
        "    if py_state is not None and rust_state is not None:\n"
        "        print(tag, 'MAXDELTA', max(abs(a - b) for a, b in zip(py_state, rust_state)))\n"
        "\n"
        "probe('FIRST')\n"
        "m.unload_kernel(K)\n"
        "probe('AFTER_ONE')\n"
        "m.unload_kernel(K)\n"
        "probe('AFTER_TWO')\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=False
    )
    output = result.stdout + result.stderr
    assert "FIRST PY_OK RUST_OK" in output, f"加载两次后两侧都应可查询，实际: {output!r}"
    assert "AFTER_ONE PY_OK RUST_OK" in output, (
        f"卸载一次后池里仍有实例，两侧都应可查询，实际: {output!r}"
    )
    deltas = [
        float(line.rsplit(" ", 1)[1])
        for line in output.splitlines()
        if line.startswith("AFTER_ONE MAXDELTA")
    ]
    assert deltas and deltas[0] < 1e-9, f"部分卸载后两侧结果应一致，实际: {output!r}"
    assert "AFTER_TWO PY_FAIL RUST_FAIL" in output, (
        f"卸载次数等于加载次数后两侧都应失效，实际: {output!r}"
    )
    # 末次卸载后 Rust 侧是空注册表，报项目语境错误（ADR 0051 决策 2）。
    assert "无内核加载" in output, f"错误应为项目语境的无内核消息，实际: {output!r}"
    assert "NOLOADEDFILES" not in output, f"不应回退 CSPICE 报裸内核码，实际: {output!r}"


def _printed_float(output: str, prefix: str) -> float | None:
    """取子进程输出里 ``<prefix> <数值>`` 行的数值。"""
    for line in output.splitlines():
        if line.startswith(prefix):
            return float(line.split()[1])
    return None


def test_repeated_frame_kernel_survives_one_unload():
    """帧内核重复加载后卸载一次，MOON_PA 仍在两侧可解析（#938 的现场症状）。

    issue 里的失败就是 ``spice_pxform`` 报 ``NATIVE_FRAME_UNKNOWN_FRAME``：共享的
    帧内核被重复加载，卸载一次后 Rust 侧把 native 帧池整条移除。这里覆盖
    ``native_frame`` 的部分卸载分支，与星历用例的 ``native_spk`` 分支互补。
    用子进程隔离两侧的进程级状态。
    """
    bpc = os.path.join(SPICE_KERNEL_DIR, "SPICELunaCurrentKernel.bpc")
    fk = os.path.join(SPICE_KERNEL_DIR, "SPICELunaFrameKernel.tf")
    if not (os.path.isfile(bpc) and os.path.isfile(fk)):
        pytest.skip(f"lunar frame kernels not found: {SPICE_KERNEL_DIR}")
    code = (
        "import spiceypy\n"
        "from e2m2e.data.kernels.manager import SPICEManager\n"
        "from e2m2e.integrators import spice_pxform\n"
        f"BPC = {bpc!r}\n"
        f"FK = {fk!r}\n"
        "m = SPICEManager()\n"
        "m.load_kernel(BPC)\n"
        "m.load_kernel(FK)\n"
        "m.load_kernel(FK)\n"
        "m.unload_kernel(FK)\n"
        "try:\n"
        "    print('RUST_FRAME_OK', spice_pxform('MOON_PA', 'J2000', 0.0)[0][0])\n"
        "except Exception as exc:\n"
        "    print('RUST_FRAME_FAIL', exc)\n"
        "try:\n"
        "    print('PY_FRAME_OK', spiceypy.pxform('MOON_PA', 'J2000', 0.0)[0][0])\n"
        "except Exception as exc:\n"
        "    print('PY_FRAME_FAIL', exc)\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=False
    )
    output = result.stdout + result.stderr
    assert "RUST_FRAME_OK" in output, f"卸载一次后 Rust 侧应仍能解析 MOON_PA，实际: {output!r}"
    assert "PY_FRAME_OK" in output, f"卸载一次后 Python 侧应仍能解析 MOON_PA，实际: {output!r}"
    assert "NATIVE_FRAME_UNKNOWN_FRAME" not in output, f"不应报未知参考帧，实际: {output!r}"
    rust = _printed_float(output, "RUST_FRAME_OK")
    py = _printed_float(output, "PY_FRAME_OK")
    assert rust is not None and py is not None, f"两侧都应给出旋转，实际: {output!r}"
    assert abs(rust - py) < 1e-12, f"两侧旋转应一致，实际: {output!r}"
