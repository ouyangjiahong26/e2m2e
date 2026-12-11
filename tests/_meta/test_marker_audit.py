"""主功能类标记审计插件的收集面约定。

审计在收集阶段生效，判据是过滤之前的完整收集面：``-m`` 与 ``-k`` 会把未
选中的用例移出会话，若只在会话里剩下的用例上判定，违例会被筛选掩盖。
本文件用子进程跑真实 pytest，覆盖四条约定：未标主类的用例让本次运行失败，
被 ``-k`` 过滤掉的违例同样失败，只带正交标记的违例被 ``-m`` 筛掉时同样失败，
全部合规时运行正常结束。
"""

from __future__ import annotations

import os
import pathlib
import subprocess
import sys

import pytest

pytestmark = pytest.mark.aux

_TESTS_DIR = pathlib.Path(__file__).resolve().parents[1]

_MIXED_CASE = """\
import pytest


@pytest.mark.aux
def test_marked():
    pass


def test_unmarked():
    pass
"""

_SPICE_ONLY_CASE = """\
import pytest

pytestmark = pytest.mark.spice


def test_spice_only():
    pass
"""

_DOUBLE_PRIMARY_CASE = """\
import pytest

pytestmark = [pytest.mark.aux, pytest.mark.data]


def test_two_primaries():
    pass
"""

_CLEAN_CASE = """\
import pytest

pytestmark = pytest.mark.aux


def test_marked():
    pass
"""


def _run_pytest(target: pathlib.Path, *args: str) -> subprocess.CompletedProcess[str]:
    """在隔离目录里以 marker_audit 插件跑一次真实 pytest。"""
    env = dict(os.environ, PYTHONPATH=str(_TESTS_DIR))
    return subprocess.run(
        [
            sys.executable,
            "-m",
            "pytest",
            str(target),
            "-p",
            "marker_audit",
            "-p",
            "no:cacheprovider",
            "-q",
            *args,
        ],
        cwd=target,
        env=env,
        capture_output=True,
        text=True,
    )


def test_unmarked_case_aborts_run(tmp_path):
    """漏标主功能类的用例让本次运行失败，输出点名违例 nodeid。"""
    (tmp_path / "test_case.py").write_text(_MIXED_CASE, encoding="utf-8")

    result = _run_pytest(tmp_path)

    assert result.returncode != 0, result.stdout + result.stderr
    assert "test_unmarked" in result.stdout + result.stderr


def test_unmarked_case_aborts_run_under_keyword_filter(tmp_path):
    """被 -k 过滤掉的违例同样让运行失败：判定看到过滤前的收集面。"""
    (tmp_path / "test_case.py").write_text(_MIXED_CASE, encoding="utf-8")

    result = _run_pytest(tmp_path, "-k", "test_marked")

    assert result.returncode != 0, result.stdout + result.stderr
    assert "test_unmarked" in result.stdout + result.stderr


def test_orthogonal_only_case_aborts_run_under_marker_filter(tmp_path):
    """只带正交标记的违例在 -m 筛选下同样失败：-m 去选发生在审计之后。

    这类用例在 ``-m "not spice"`` 下会被移出会话，若判定读的是会话剩下的
    用例就完全看不到它。断言输出点名该 nodeid，排除“没有用例被选中”也
    会以非零码退出的假通过。
    """
    (tmp_path / "test_case.py").write_text(_SPICE_ONLY_CASE, encoding="utf-8")

    result = _run_pytest(tmp_path, "-m", "not spice")

    assert result.returncode != 0, result.stdout + result.stderr
    assert "test_spice_only" in result.stdout + result.stderr


def test_two_primary_markers_abort_run(tmp_path):
    """带两个主功能类标记的用例同样失败，且输出列出这两个标记名。

    判定是 ``!= 1``，上界分支与漏标分支的报错格式不同，只覆盖漏标会让
    “多标”那一半没有测试覆盖。
    """
    (tmp_path / "test_case.py").write_text(_DOUBLE_PRIMARY_CASE, encoding="utf-8")

    result = _run_pytest(tmp_path)

    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert "test_two_primaries" in output
    assert "主标记=data、aux" in output


def test_fully_marked_case_passes(tmp_path):
    """每个用例都带一个主功能类标记时运行正常通过。"""
    (tmp_path / "test_case.py").write_text(_CLEAN_CASE, encoding="utf-8")

    result = _run_pytest(tmp_path)

    assert result.returncode == 0, result.stdout + result.stderr
