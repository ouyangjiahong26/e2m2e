"""Sphinx 配置：e2m2e 在线文档站（issue #651）。

构建机不安装 e2m2e 本身（无 Rust 扩展、无 SPICE 内核），因此：

- 版本号不 import 包，用 tomllib 读仓库根 ``pyproject.toml`` 的 ``[project] version``
  （与 ``e2m2e/__init__.py`` 的 importlib.metadata 同源，Python >= 3.11 标准库）；
- API 参考由 sphinx-autoapi 静态解析源码生成，不执行任何模块代码。
"""

from __future__ import annotations

import sys
from pathlib import Path

import tomllib

_DOCS = Path(__file__).resolve().parent
_REPO = _DOCS.parent

# 站点自带的构建扩展（字段描述注入、docutils 告警按路径过滤）。
sys.path.insert(0, str(_DOCS / "_ext"))

with open(_REPO / "pyproject.toml", "rb") as _f:
    _pyproject = tomllib.load(_f)

project = "e2m2e"
author = _pyproject["project"]["authors"][0]["name"]
copyright = "2026, e2m2e authors"
release = _pyproject["project"]["version"]
version = release

extensions = [
    "autoapi.extension",
    "myst_parser",
    "e2m2e_docs",
]

language = "zh_CN"
# CONTRIBUTING/GLOSSARY 经 include 以 myst 引入站点，文内同文档锚点
# （如 #正文写作约定）依赖标题自动锚点，否则报 cross-reference 告警。
myst_heading_anchors = 3

# 主题：shibuya（明暗双模式、中文排版友好）。构建机只装文档工具链，
# 不 import 包本体。
html_theme = "shibuya"
# 标志与站点图标（docs/_static/）。Sphinx 的 html_static_path 默认为空，整套
# 静态目录要显式登记，否则只有被 html_logo 或 html_favicon 点名的文件会复制。
html_static_path = ["_static"]
# shibuya 按明暗模式分别取两个标志，模板用 pathto 解析，
# 取值写相对文档源目录的完整路径。
html_theme_options = {
    "light_logo": "_static/logo.png",
    "dark_logo": "_static/logo-dark.png",
}
html_favicon = "_static/favicon.ico"

# autoapi 的静态导入解析无法解析 Rust 扩展符号（e2m2e.integrators.*），
# 告警属预期而非文档缺陷。docutils 告警不再全局压制：算法层 docstring 是
# Google 风格，autoapi 直接当 reST 渲染会断行，这些生成页的告警由
# e2m2e_docs 扩展按路径过滤；手写页面的 docutils 缺陷照常报告，构建仍零告警。
suppress_warnings = ["autoapi.python_import_resolution"]

# 模型字段的 Field(description=...) 由 e2m2e_docs 扩展静态解析后注入参考页，
# 构建机不导入模型。缺失描述的字段在构建末尾汇总告警。
e2m2e_models_root = str(_REPO / "e2m2e" / "api" / "models")

exclude_patterns = [
    "_build",
    # myst_parser 注册 .md 后缀后，ADR 会被当作待构建文档产生大量 toctree 告警；
    # ADR 不是面向用户的文档，不收录进站点
    "adr",
    "adr/*",
    # agents/ 是 AI 工作文档（如 issue-tracker.md），不面向用户，避免 toctree 告警
    "agents",
    "agents/*",
    # plans/ 是内部评估留档（如 ADR 0052 的基准证据），不面向用户，避免 toctree 告警
    "plans",
    "plans/*",
    # 维护者内容（ADR 0073 决策 1）：发版流程、贡献流程与收录审计留在仓库，
    # 不再生成站点页面。:orphan: 只免去孤立页告警、页面仍会生成，故用排除。
    "release.rst",
    "contrib.rst",
    "api/coverage.rst",
    # reference/mbse/generated 是 make mbse 生成的受管产物（模型图表与追溯矩阵），
    # 供仓库内阅读与漂移门禁比对，不作为站点页面
    "reference/mbse",
    "reference/mbse/*",
]

# ---- sphinx-autoapi：静态解析源码生成 API 参考，构建机无需可运行的扩展 ----

autoapi_dirs = [str(_REPO / "e2m2e")]
autoapi_type = "python"
autoapi_add_toctree_entry = False
autoapi_output_dir = "autoapi"
# 关闭 imported-members：包级重导出与定义模块会各注册一次同名对象，产生
# 重复对象描述与歧义交叉引用告警（algorithm 层 6 条）。定义模块保留，包级
# 重导出只在 toctree 里以模块页形式出现。
autoapi_options = [
    "members",
    "undoc-members",
    "private-members",
    "show-inheritance",
    "show-module-summary",
    "special-members",
]
# mbse 是独立顶层子系统（不在五层依赖链内），不在文档站收录范围。
# data/kernels 是隐式命名空间子包（无 __init__.py，sphinx-autoapi 的模块名
# 推导在其下截断出错）。
# algorithm/ 入站（ADR 0073 决策 4）：对外承诺的三块算法能力要给出签名级
# 参考。跨模块重导出造成的重复对象与歧义交叉引用由 autoapi_options 关闭
# imported-members 解决；Google 风格 docstring 的渲染告警由 e2m2e_docs 扩展
# 按路径过滤，内容整编另单处理。
autoapi_ignore = [
    "*/mbse/*",
    "*/mbse/*/*",
    "*/data/kernels/*",
    "*/data/*",
    "*/_rust_abi.py",
]
