"""e2m2e 包元数据与子包导入测试。

验证版本号、作者、导出列表与可导入性。MBSE 已移出产品包，本文件确认旧的
包根入口和模块导入不再存在。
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
        assert "orbit" in e2m2e.__all__
        assert "coordinate" in e2m2e.__all__
        assert "catalog" in e2m2e.__all__
        assert "tools" in e2m2e.__all__
        assert "integrators" in e2m2e.__all__
        assert "api" not in e2m2e.__all__
        assert "mbse" not in e2m2e.__all__

    def test_subpackages_importable(self):
        assert hasattr(e2m2e, "data")
        assert hasattr(e2m2e, "algorithm")
        assert hasattr(e2m2e, "orbit")
        assert hasattr(e2m2e, "coordinate")
        assert hasattr(e2m2e, "catalog")
        assert hasattr(e2m2e, "tools")
        assert hasattr(e2m2e, "integrators")
        assert not hasattr(e2m2e, "api")
        assert not hasattr(e2m2e, "mbse")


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

    def test_mbse_module_path_has_no_implementation(self):
        """旧模块路径没有可加载的 MBSE 实现，空缓存目录不算实现。"""
        out = self._run(
            "import importlib.util; "
            "spec = importlib.util.find_spec('e2m2e.mbse'); "
            "print(spec is None or (spec.origin is None and spec.loader is None))"
        )
        assert out == "True"


class TestDevelopmentCommands:
    def test_mbse_generation_is_not_a_make_target(self):
        """模型生成不再属于产品仓库的开发命令。"""
        repo_root = pathlib.Path(__file__).resolve().parents[2]
        result = subprocess.run(
            ["make", "-n", "mbse"],
            cwd=repo_root,
            capture_output=True,
            text=True,
        )
        assert result.returncode != 0
