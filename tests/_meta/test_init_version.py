"""e2m2e 包元数据与子包导入测试。

验证版本号、作者、导出列表与可导入性。mbse 是非运行时的文档生成子系统
（ADR 0039 第 6 条），包根只保留惰性导出，本文件用子进程观察导入后果，
避免同进程里先前的属性访问掩盖急切加载。
"""

import pathlib
import subprocess
import sys

import pytest

import e2m2e

pytestmark = pytest.mark.aux


class TestPackageMetadata:
    def test_version_attribute_exists(self):
        assert hasattr(e2m2e, "__version__")
        assert isinstance(e2m2e.__version__, str)
        assert len(e2m2e.__version__) > 0

    def test_author(self):
        assert e2m2e.__author__ == "天疆说"

    def test_email(self):
        assert e2m2e.__email__ == "ouyangjiahong22@nudt.edu.cn"

    def test_all_exports(self):
        assert "data" in e2m2e.__all__
        assert "algorithm" in e2m2e.__all__
        assert "api" in e2m2e.__all__
        assert "tools" in e2m2e.__all__
        assert "mbse" in e2m2e.__all__
        assert "integrators" in e2m2e.__all__

    def test_subpackages_importable(self):
        assert hasattr(e2m2e, "data")
        assert hasattr(e2m2e, "algorithm")
        assert hasattr(e2m2e, "api")
        assert hasattr(e2m2e, "tools")
        assert hasattr(e2m2e, "mbse")
        assert hasattr(e2m2e, "integrators")


class TestPackageImportBehavior:
    def _run(self, code: str) -> str:
        repo_root = pathlib.Path(__file__).resolve().parents[2]
        result = subprocess.run(
            [sys.executable, "-c", code],
            cwd=repo_root,
            capture_output=True,
            text=True,
            check=True,
        )
        return result.stdout.strip()

    def test_mbse_is_not_loaded_by_package_import(self):
        """import e2m2e 不加载非运行时的 mbse 子树。"""
        assert self._run("import sys, e2m2e; print('e2m2e.mbse' in sys.modules)") == "False"

    def test_dir_lists_all_exports_without_loading_mbse(self):
        """首次访问前 dir() 就覆盖 __all__，且列出 mbse 不触发加载。"""
        out = self._run(
            "import sys, e2m2e; "
            "names = dir(e2m2e); "
            "print(set(e2m2e.__all__) <= set(names), 'mbse' in names, "
            "'e2m2e.mbse' in sys.modules)"
        )
        assert out == "True True False"

    def test_dir_stable_across_mbse_access(self):
        """访问 mbse 前后 dir() 结果相同。"""
        out = self._run(
            "import e2m2e; before = dir(e2m2e); _ = e2m2e.mbse; print(before == dir(e2m2e))"
        )
        assert out == "True"

    def test_mbse_resolves_on_explicit_access(self):
        """显式访问、from 导入与星号导入都能拿到 mbse。"""
        assert (
            self._run(
                "import e2m2e; import sys; "
                "assert e2m2e.mbse.register_default_model; "
                "print('e2m2e.mbse' in sys.modules)"
            )
            == "True"
        )
        assert (
            self._run(
                "from e2m2e import mbse; "
                "print(mbse.register_default_model.__name__ == 'register_default_model')"
            )
            == "True"
        )
        assert self._run("from e2m2e import *; print(mbse.__name__ == 'e2m2e.mbse')") == "True"
