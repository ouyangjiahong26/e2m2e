"""许可证声明一致性门禁（issue #885）。

核对 LICENSE、NOTICE 与 pyproject.toml 的许可声明一致，并检查 NOTICE 覆盖
运行时直接依赖、可选 extra、Rust workspace 直接依赖与随包分发的内嵌组件。
每个组件小节必须写明许可证、版权或署名、来源与获取方式，已知组件的许可证
取值与预期一致。脚本只解析文本，只用 Python 标准库，不调用 cargo，不访问
网络，可在 CI 的 gates 作业中与 make check 以同一命令运行。

用法：``python scripts/check_licenses.py [--root 仓库根目录]``。
"""

from __future__ import annotations

import argparse
import pathlib
import re
import sys

import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[1]

# 随包分发或静态链接、但不出现在依赖清单中的组件。
EMBEDDED_COMPONENTS: tuple[str, ...] = (
    "CSPICE Toolkit",
    "Lambert 求解器",
    "DACE",
)

# 已登记组件的许可证预期取值。NOTICE 的许可证行必须包含对应片段。
EXPECTED_LICENSES: dict[str, str] = {
    "CSPICE Toolkit": "NAIF",
    "Lambert 求解器": "BSD-3-Clause",
    "DACE": "Apache-2.0",
    "numpy": "BSD-3-Clause",
    "scipy": "BSD-3-Clause",
    "tqdm": "MPL-2.0",
    "spiceypy": "MIT",
    "pydantic": "MIT",
    "pyerfa": "BSD-3-Clause",
    "r2s2": "GPL-3.0-or-later",
    "calcephpy": "CeCILL",
    "sympy": "BSD-3-Clause",
    "mcp": "MIT",
    "anyio": "MIT",
    "cvxpy": "Apache-2.0",
    "clarabel": "Apache-2.0",
    "pyo3": "MIT OR Apache-2.0",
    "cspice-rs": "LGPL-3.0",
    "cspice-rs-sys": "LGPL-3.0",
    "rayon": "MIT OR Apache-2.0",
    "crossbeam-channel": "MIT OR Apache-2.0",
    "parking_lot": "MIT OR Apache-2.0",
    "nalgebra": "Apache-2.0",
    "rustfft": "MIT OR Apache-2.0",
    "num-complex": "MIT OR Apache-2.0",
    "dace-rs": "Apache-2.0",
}

# 组件小节必须出现的额外出处或第三方声明标记。
SECTION_MARKERS: dict[str, tuple[str, ...]] = {
    "CSPICE Toolkit": ("https://naif.jpl.nasa.gov/naif/toolkit.html",),
    "Lambert 求解器": ("Jacob Williams", "Fortran-Astrodynamics-Toolkit"),
    "cspice-rs": ("jacob-pro/cspice-rs", "https://github.com/cislunarspace/cspice-rs"),
    "dace-rs": (
        "DACE 2.1",
        "Politecnico di Milano",
        "Dinamica Srl",
        "PSIFN",
        "Cephes",
        "Moshier",
        "puruspe",
    ),
    "r2s2": ("https://github.com/r2s2-astro/r2s2", "Zhang Jing", "Lu Xu"),
    "calcephpy": ("https://calceph.imcce.fr/", "Mickael Gastineau"),
}

_LICENSE_LINE = re.compile(r"^许可证[:：]\s*(\S.*)$", re.MULTILINE)
_SOURCE_LINE = re.compile(r"^来源[:：]\s*\S", re.MULTILINE)
_OBTAIN_LINE = re.compile(r"^获取方式[:：]\s*\S", re.MULTILINE)
_REQUIREMENT = re.compile(r"\s*([A-Za-z0-9][A-Za-z0-9._-]*)")
_BANNED_NOTICE_TERMS = ("ToolboxLS", "非商业", "NonCommercial", "Non-Commercial")


def _normalize(name: str) -> str:
    return name.strip().lower().replace("_", "-")


def _load_toml(path: pathlib.Path, problems: list[str]) -> dict:
    try:
        return tomllib.loads(path.read_text(encoding="utf-8"))
    except OSError as exc:
        problems.append(f"{path}: 读取失败：{exc}")
    except tomllib.TOMLDecodeError as exc:
        problems.append(f"{path}: 不是合法 TOML：{exc}")
    return {}


def _read_text(path: pathlib.Path, problems: list[str]) -> str:
    try:
        return path.read_text(encoding="utf-8")
    except OSError as exc:
        problems.append(f"{path}: 读取失败：{exc}")
        return ""


def _notice_sections(text: str) -> list[tuple[str, str]]:
    """按 setext 下划线标题或 Markdown 二级标题切分 NOTICE。"""
    lines = text.splitlines()
    headings: list[tuple[int, int, str]] = []
    index = 0
    while index < len(lines):
        stripped = lines[index].strip()
        if stripped.startswith("## ") and stripped[3:].strip():
            headings.append((index, index + 1, stripped[3:].strip()))
            index += 1
            continue
        underline = lines[index + 1].strip() if index + 1 < len(lines) else ""
        if stripped and len(underline) >= 3 and set(underline) == {"-"}:
            headings.append((index, index + 2, stripped))
            index += 2
            continue
        index += 1

    sections: list[tuple[str, str]] = []
    for position, (_, body_start, title) in enumerate(headings):
        end = headings[position + 1][0] if position + 1 < len(headings) else len(lines)
        sections.append((title, "\n".join(lines[body_start:end]).strip()))
    return sections


def _intro(text: str) -> str:
    """第一个组件标题之前的导语。"""
    lines = text.splitlines()
    for index, line in enumerate(lines):
        stripped = line.strip()
        underline = lines[index + 1].strip() if index + 1 < len(lines) else ""
        if stripped.startswith("## ") and stripped[3:].strip():
            return "\n".join(lines[:index])
        if stripped and len(underline) >= 3 and set(underline) == {"-"}:
            return "\n".join(lines[:index])
    return text


def _heading_has_name(heading: str, name: str) -> bool:
    normalized = _normalize(name)
    pattern = r"(?<![a-z0-9_-])" + re.escape(normalized) + r"(?![a-z0-9_-])"
    return re.search(pattern, _normalize(heading)) is not None


def _find_section(sections: list[tuple[str, str]], name: str) -> tuple[str, str] | None:
    for title, body in sections:
        if _heading_has_name(title, name):
            return title, body
    return None


def _requirement_name(requirement: str) -> str | None:
    match = _REQUIREMENT.match(requirement)
    return match.group(1) if match else None


def _python_dependencies(pyproject: dict, problems: list[str]) -> dict[str, tuple[str, list[str]]]:
    dependencies: dict[str, tuple[str, list[str]]] = {}
    project = pyproject.get("project")
    if not isinstance(project, dict):
        problems.append("pyproject.toml: 缺少 [project]")
        return dependencies
    entries = project.get("dependencies", [])
    if not isinstance(entries, list):
        problems.append("pyproject.toml: [project] dependencies 应为列表")
        entries = []
    for entry in entries:
        if not isinstance(entry, str):
            problems.append(f"pyproject.toml: 无法解析依赖条目 {entry!r}")
            continue
        name = _requirement_name(entry)
        if name is None:
            problems.append(f"pyproject.toml: 无法解析依赖条目 {entry!r}")
            continue
        key = _normalize(name)
        if key not in dependencies:
            dependencies[key] = (name, [])
        dependencies[key][1].append("pyproject.toml [project] dependencies")

    optional = project.get("optional-dependencies", {})
    if not isinstance(optional, dict):
        problems.append("pyproject.toml: [project] optional-dependencies 应为表")
        optional = {}
    for extra, entries in optional.items():
        if not isinstance(entries, list):
            problems.append(f"pyproject.toml: 可选 extra {extra} 的依赖应为列表")
            continue
        for entry in entries:
            if not isinstance(entry, str):
                problems.append(f"pyproject.toml: 可选 extra {extra} 含无法解析的条目 {entry!r}")
                continue
            name = _requirement_name(entry)
            if name is None:
                problems.append(f"pyproject.toml: 可选 extra {extra} 含无法解析的条目 {entry!r}")
                continue
            key = _normalize(name)
            if key not in dependencies:
                dependencies[key] = (name, [])
            dependencies[key][1].append(f"pyproject.toml [project.optional-dependencies] {extra}")
    return dependencies


def _cargo_dependencies(
    root: pathlib.Path, cargo: dict, problems: list[str]
) -> dict[str, tuple[str, list[str]]]:
    dependencies: dict[str, tuple[str, list[str]]] = {}
    workspace = cargo.get("workspace")
    if not isinstance(workspace, dict):
        problems.append("Cargo.toml: 缺少 [workspace]")
        return dependencies

    declared = workspace.get("dependencies", {})
    if not isinstance(declared, dict):
        problems.append("Cargo.toml: [workspace.dependencies] 应为表")
        declared = {}
    for key, value in declared.items():
        name = key
        if isinstance(value, dict) and isinstance(value.get("package"), str):
            name = value["package"]
        normalized = _normalize(name)
        if normalized not in dependencies:
            dependencies[normalized] = (name, [])
        dependencies[normalized][1].append("Cargo.toml [workspace.dependencies]")

    members = workspace.get("members", [])
    if not isinstance(members, list):
        problems.append("Cargo.toml: [workspace] members 应为列表")
        members = []
    member_names: set[str] = set()
    member_manifests: list[tuple[str, pathlib.Path]] = []
    for member in members:
        manifest = root / str(member) / "Cargo.toml"
        data = _load_toml(manifest, problems)
        package = data.get("package", {}) if isinstance(data, dict) else {}
        if isinstance(package, dict) and isinstance(package.get("name"), str):
            member_names.add(package["name"])
            member_name = package["name"]
        else:
            problems.append(f"{manifest}: 缺少 [package] name")
            member_name = str(member)
        member_manifests.append((member_name, manifest))

    dependency_tables = ("dependencies", "dev-dependencies", "build-dependencies")

    def record_table(member_name: str, table: object, label: str) -> None:
        if not isinstance(table, dict):
            return
        for key, value in table.items():
            if isinstance(value, dict):
                if value.get("workspace") is True or value.get("path") is not None:
                    continue
                name = value.get("package", key)
            else:
                name = key
            if key in member_names or name in member_names:
                continue
            normalized = _normalize(str(name))
            if normalized not in dependencies:
                dependencies[normalized] = (str(name), [])
            source = f"crates/{member_name}/Cargo.toml [{label}]"
            dependencies[normalized][1].append(source)

    for member_name, manifest in member_manifests:
        data = _load_toml(manifest, problems)
        for table_name in dependency_tables:
            record_table(member_name, data.get(table_name, {}), table_name)
        targets = data.get("target", {})
        if isinstance(targets, dict):
            for target, target_tables in targets.items():
                if not isinstance(target_tables, dict):
                    continue
                for table_name in dependency_tables:
                    record_table(
                        member_name,
                        target_tables.get(table_name, {}),
                        f"target.{target}.{table_name}",
                    )
    return dependencies


def _check_license_files(root: pathlib.Path, problems: list[str]) -> None:
    pyproject = _load_toml(root / "pyproject.toml", problems)
    project = pyproject.get("project", {}) if isinstance(pyproject, dict) else {}
    if not isinstance(project, dict):
        project = {}
    license_value = project.get("license")
    if license_value != "Apache-2.0":
        problems.append(
            f"pyproject.toml: [project] license 应为 Apache-2.0，当前为 {license_value!r}"
        )
    if isinstance(license_value, str):
        lowered = license_value.lower()
        if any(token in lowered for token in ("noncommercial", "non-commercial", "licenseref")):
            problems.append(
                f"pyproject.toml: [project] license 不得保留非商业或自定义例外：{license_value}"
            )
    license_files = project.get("license-files")
    if license_files != ["LICENSE", "NOTICE"]:
        problems.append(
            'pyproject.toml: [project] license-files 应为 ["LICENSE", "NOTICE"]，'
            f"当前为 {license_files!r}"
        )
    classifiers = project.get("classifiers", [])
    if isinstance(classifiers, list):
        for classifier in classifiers:
            if (
                isinstance(classifier, str)
                and classifier.startswith("License ::")
                and classifier != "License :: OSI Approved :: Apache Software License"
            ):
                problems.append(f"pyproject.toml: 不接受非 Apache 许可分类器 {classifier!r}")

    cargo = _load_toml(root / "Cargo.toml", problems)
    workspace = cargo.get("workspace", {}) if isinstance(cargo, dict) else {}
    package = workspace.get("package", {}) if isinstance(workspace, dict) else {}
    cargo_license = package.get("license") if isinstance(package, dict) else None
    if cargo_license != "Apache-2.0":
        problems.append(
            f"Cargo.toml: [workspace.package] license 应为 Apache-2.0，当前为 {cargo_license!r}"
        )

    if (root / "LICENSE-ToolboxLS").exists():
        problems.append("LICENSE-ToolboxLS: 仍存在 ACM 非商业例外文件，应已移除")
    license_text = _read_text(root / "LICENSE", problems)
    if license_text:
        if "Apache License" not in license_text or "Version 2.0, January 2004" not in license_text:
            problems.append("LICENSE: 缺少 Apache License 2.0 全文")
        if "LICENSE-ToolboxLS" in license_text:
            problems.append("LICENSE: 仍引用 LICENSE-ToolboxLS 例外文件")

    notice_text = _read_text(root / "NOTICE", problems)
    if notice_text:
        intro = _intro(notice_text)
        if "Apache License 2.0" not in intro:
            problems.append("NOTICE: 导语未声明 e2m2e 按 Apache License 2.0 授权")
        for term in _BANNED_NOTICE_TERMS:
            if term in notice_text:
                problems.append(f"NOTICE: 仍含 ACM 非商业例外内容“{term}”")


def _check_notice(
    root: pathlib.Path,
    title: str,
    problems: list[str],
    dependencies: dict[str, tuple[str, list[str]]],
) -> None:
    notice_text = _read_text(root / "NOTICE", problems)
    if not notice_text:
        return
    sections = _notice_sections(notice_text)
    if not sections:
        problems.append(f"{title}: 没有解析到任何组件小节")
        return

    components: dict[str, tuple[str, list[str]]] = {
        _normalize(name): (name, ["内嵌组件"]) for name in EMBEDDED_COMPONENTS
    }
    for key, (name, sources) in dependencies.items():
        if key in components:
            components[key] = (name, [*components[key][1], *sources])
        else:
            components[key] = (name, list(dict.fromkeys(sources)))

    checked_sections: set[str] = set()
    for key, (name, sources) in components.items():
        found = _find_section(sections, name)
        if found is None:
            joined = "、".join(dict.fromkeys(sources))
            problems.append(
                f"NOTICE: 未声明组件“{name}”（来源：{joined}），"
                "请补充其许可证、版权或署名、来源与获取方式"
            )
            continue
        section_title, body = found
        if section_title not in checked_sections:
            checked_sections.add(section_title)
            if not _SOURCE_LINE.search(body):
                problems.append(f"NOTICE: 组件“{section_title}”缺“来源：”一行")
            if not _OBTAIN_LINE.search(body):
                problems.append(f"NOTICE: 组件“{section_title}”缺“获取方式：”一行")
            if "版权" not in body and "署名" not in body:
                problems.append(f"NOTICE: 组件“{section_title}”缺版权或署名说明")

        license_match = _LICENSE_LINE.search(body)
        if license_match is None:
            problems.append(f"NOTICE: 组件“{section_title}”缺“许可证：”一行")
        else:
            declared = license_match.group(1)
            expected = EXPECTED_LICENSES.get(name) or EXPECTED_LICENSES.get(key)
            if expected is not None and expected.lower() not in declared.lower():
                problems.append(
                    f"NOTICE: 组件“{section_title}”的许可证声明应为 {expected}，"
                    f"当前行为“{declared}”"
                )

        markers = SECTION_MARKERS.get(name) or SECTION_MARKERS.get(key)
        if markers:
            for marker in markers:
                if marker not in body:
                    problems.append(f"NOTICE: 组件“{section_title}”缺少必需说明“{marker}”")


def violations(root: pathlib.Path = ROOT) -> list[str]:
    """返回许可证声明与覆盖问题，空列表表示通过。"""
    problems: list[str] = []
    _check_license_files(root, problems)
    pyproject = _load_toml(root / "pyproject.toml", problems)
    cargo = _load_toml(root / "Cargo.toml", problems)
    dependencies = _python_dependencies(pyproject, problems)
    dependencies.update(_cargo_dependencies(root, cargo, problems))
    _check_notice(root, "NOTICE", problems, dependencies)
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="核对 LICENSE、NOTICE 与 pyproject.toml 的许可声明及依赖覆盖"
    )
    parser.add_argument("--root", type=pathlib.Path, default=ROOT, help="仓库根目录")
    args = parser.parse_args(argv)

    problems = violations(args.root)
    if problems:
        for problem in problems:
            print(problem, file=sys.stderr)
        print("许可证声明检查失败", file=sys.stderr)
        return 1
    print("许可证声明检查通过")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
