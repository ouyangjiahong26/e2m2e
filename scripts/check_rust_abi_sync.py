"""Python 侧所需 ABI 版本与 ``abi-version.txt`` 的一致性门禁（issue #895）。

``crates/e2m2e-integrators/abi-version.txt`` 是 ABI 版本的唯一来源，
``build.rs`` 按它生成入库的 ``e2m2e/_rust_abi.py``。两者不一致说明有人改了
版本文件却没有重新构建并提交生成结果，此时 ABI 门会拿旧的所需版本与旧二进制
比较而放行。本脚本不导入 ``e2m2e``，只解析源码，接入 ``make check`` 与 CI 的
lint 作业，使这种遗漏在合并前暴露。
"""

from __future__ import annotations

import ast
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]

_VERSION_FILE = pathlib.Path("crates/e2m2e-integrators/abi-version.txt")
_CONSTANT_FILE = pathlib.Path("e2m2e/_rust_abi.py")


def read_required_abi(constant_file: pathlib.Path) -> int | None:
    """从入库常量模块取 ``_ABI_VERSION``；缺失或非整数赋值返回 ``None``。"""
    tree = ast.parse(constant_file.read_text(encoding="utf-8"))
    for node in tree.body:
        if (
            isinstance(node, ast.AnnAssign)
            and isinstance(node.target, ast.Name)
            and node.target.id == "_ABI_VERSION"
        ):
            try:
                value = ast.literal_eval(node.value)
            except (ValueError, TypeError):
                return None
            return value if isinstance(value, int) else None
    return None


def violations(root: pathlib.Path = ROOT) -> list[str]:
    """返回不一致项；空列表表示通过。``root`` 供测试构造合成源码树。"""
    version_file = root / _VERSION_FILE
    constant_file = root / _CONSTANT_FILE
    try:
        expected = int(version_file.read_text(encoding="utf-8").strip())
    except (OSError, ValueError) as exc:
        return [f"{version_file}: 读取 ABI 版本来源失败：{exc}"]
    try:
        actual = read_required_abi(constant_file)
    except OSError as exc:
        return [f"{constant_file}: 读取入库常量失败：{exc}"]
    except SyntaxError as exc:
        return [f"{constant_file}: 解析入库常量失败：{exc}"]
    if actual is None:
        return [f"{constant_file}: 缺少整数常量 _ABI_VERSION"]
    if actual != expected:
        return [
            f"{constant_file}: _ABI_VERSION = {actual}，"
            f"abi-version.txt = {expected}。请运行 make dev 重新生成并提交该文件"
        ]
    return []


def main() -> int:
    problems = violations()
    if problems:
        for problem in problems:
            print(problem, file=sys.stderr)
        print("ABI 版本一致性检查失败", file=sys.stderr)
        return 1
    print("ABI 版本一致性检查通过")
    return 0


if __name__ == "__main__":
    sys.exit(main())
