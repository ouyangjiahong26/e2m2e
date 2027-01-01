"""CI 与发版脚本的自测。

守护 ci/release/validate.py 的版本源与两份文本检查、ci/release/publish.py 的
PyPI 上传判定、Release 字段与创建更新路径，以及 .github 下三份约定：工作流的工具链版本与
rust-toolchain.toml 一致，规则集要求的每个检查在 ci.yml 里都有同名作业，
report-checks 为每个检查写提交状态。用例只读文本与临时目录，不访问网络，
不需要编译扩展。
"""

from __future__ import annotations

import importlib.util
import io
import json
import pathlib
from urllib.error import HTTPError

import pytest
import tomllib

pytestmark = pytest.mark.aux

_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_VERSION = "1.0.0"
_TAG = f"v{_VERSION}"
_MEMBERS = ("e2m2e-integrators", "e2m2e-propagation")


def _load(name: str, path: pathlib.Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _validate():
    return _load("release_validate", _REPO_ROOT / "ci" / "release" / "validate.py")


def _publish():
    return _load("release_publish", _REPO_ROOT / "ci" / "release" / "publish.py")


def _ci_text() -> str:
    return (_REPO_ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")


def _required_checks() -> list[str]:
    ruleset = json.loads(
        (_REPO_ROOT / ".github" / "rulesets" / "main.json").read_text(encoding="utf-8")
    )
    for rule in ruleset["rules"]:
        if rule["type"] == "required_status_checks":
            return [entry["context"] for entry in rule["parameters"]["required_status_checks"]]
    raise AssertionError("规则集没有 required_status_checks 规则")


def _write_tree(
    root: pathlib.Path,
    *,
    py: str = _VERSION,
    cargo: str = _VERSION,
    lock: str = _VERSION,
    uv: str = _VERSION,
    changelog: str | None = "### FIX\n- 一条改动\n",
    notes: str | None = "正文\n",
) -> None:
    (root / "pyproject.toml").write_text(
        f'[project]\nname = "e2m2e"\nversion = "{py}"\n', encoding="utf-8"
    )
    (root / "Cargo.toml").write_text(
        "[workspace]\n"
        'members = ["crates/e2m2e-integrators", "crates/e2m2e-propagation"]\n\n'
        "[workspace.package]\n"
        f'version = "{cargo}"\n',
        encoding="utf-8",
    )
    for member in _MEMBERS:
        crate = root / "crates" / member
        crate.mkdir(parents=True)
        (crate / "Cargo.toml").write_text(
            f'[package]\nname = "{member}"\nversion.workspace = true\n', encoding="utf-8"
        )
    body = "".join(f'[[package]]\nname = "{name}"\nversion = "{lock}"\n' for name in _MEMBERS)
    (root / "Cargo.lock").write_text("version = 4\n\n" + body, encoding="utf-8")
    (root / "uv.lock").write_text(
        "version = 1\n\n[[package]]\n"
        'name = "e2m2e"\n'
        f'version = "{uv}"\n'
        'source = { editable = "." }\n',
        encoding="utf-8",
    )
    if changelog is not None:
        (root / "CHANGELOG.md").write_text(
            f"# Changelog\n\n## [Unreleased]\n\n## [{_VERSION}] - 2026-12-14\n\n"
            + changelog
            + "\n## [5.12.0] - 2026-12-01\n\n### FIX\n- 旧改动\n",
            encoding="utf-8",
        )
    if notes is not None:
        releases = root / "docs" / "releases"
        releases.mkdir(parents=True)
        (releases / f"{_TAG}.md").write_text(notes, encoding="utf-8")


def test_repository_release_inputs_are_consistent():
    """仓库自身的 v1.0.0 版本源、CHANGELOG 小节与发版说明齐备。"""
    assert _validate().problems(_REPO_ROOT, _TAG) == []


def test_synthetic_tree_passes(tmp_path: pathlib.Path):
    _write_tree(tmp_path)
    assert _validate().problems(tmp_path, _TAG) == []


@pytest.mark.parametrize(
    ("field", "value", "expected"),
    [
        ("py", "5.12.0", "pyproject.toml: 版本 5.12.0"),
        ("cargo", "5.12.0", "Cargo.toml: 版本 5.12.0"),
        ("lock", "5.12.0", "Cargo.lock: e2m2e-integrators 版本 5.12.0"),
        ("uv", "5.12.0", "uv.lock: e2m2e 版本 5.12.0"),
    ],
)
def test_version_sources_must_match_tag(tmp_path: pathlib.Path, field, value, expected):
    _write_tree(tmp_path, **{field: value})
    problems = _validate().problems(tmp_path, _TAG)
    assert any(expected in problem for problem in problems)


def test_missing_changelog_section_is_reported(tmp_path: pathlib.Path):
    _write_tree(tmp_path, changelog=None)
    problems = _validate().problems(tmp_path, _TAG)
    assert any("CHANGELOG.md" in problem for problem in problems)


def test_empty_changelog_section_is_reported(tmp_path: pathlib.Path):
    _write_tree(tmp_path, changelog="")
    problems = _validate().problems(tmp_path, _TAG)
    assert any("小节正文为空" in problem for problem in problems)


def test_missing_release_notes_are_reported(tmp_path: pathlib.Path):
    _write_tree(tmp_path, notes=None)
    problems = _validate().problems(tmp_path, _TAG)
    assert any("docs" in problem and "读取失败" in problem for problem in problems)


def test_empty_release_notes_are_reported(tmp_path: pathlib.Path):
    _write_tree(tmp_path, notes="  \n")
    problems = _validate().problems(tmp_path, _TAG)
    assert any("发版说明为空" in problem for problem in problems)


def test_tag_must_be_a_version(tmp_path: pathlib.Path):
    _write_tree(tmp_path)
    assert _validate().problems(tmp_path, "5.12.1") == ["tag '5.12.1' 不是 vX.Y.Z 形式"]


def _wheel(name: str) -> pathlib.Path:
    return pathlib.Path("dist") / name


def test_pypi_index_files_are_read_per_version():
    publish = _publish()
    payload = {
        "releases": {
            "5.12.1": [{"filename": "e2m2e-5.12.1-linux.whl"}],
            "5.12.0": [],
        }
    }
    assert publish.parse_pypi_files(payload, "5.12.1") == {"e2m2e-5.12.1-linux.whl"}
    assert publish.parse_pypi_files(payload, "5.9.11") is None
    assert publish.parse_pypi_files(payload, "5.12.0") == set()


def test_plan_uploads_when_version_is_absent():
    publish = _publish()
    assert publish.plan_uploads([_wheel("e2m2e-5.12.1-linux.whl")], None) is True


def test_plan_skips_when_file_set_matches():
    publish = _publish()
    wheels = [_wheel("e2m2e-5.12.1-linux.whl"), _wheel("e2m2e-5.12.1-win.whl")]
    present = {"e2m2e-5.12.1-linux.whl", "e2m2e-5.12.1-win.whl"}
    assert publish.plan_uploads(wheels, present) is False


def test_plan_rejects_partial_upload():
    """PyPI 的版本号不可覆盖，缺平台的版本不能靠重传补齐。"""
    publish = _publish()
    wheels = [_wheel("e2m2e-5.12.1-linux.whl"), _wheel("e2m2e-5.12.1-win.whl")]
    with pytest.raises(publish.PublishError, match="文件集合与本次构建不一致"):
        publish.plan_uploads(wheels, {"e2m2e-5.12.1-linux.whl"})


def test_release_payload_keeps_notes_verbatim():
    publish = _publish()
    payload = publish.release_payload("v5.12.1", "**中文**\n")
    assert payload["tag_name"] == "v5.12.1"
    assert payload["name"] == "5.12.1"
    assert payload["body"] == "**中文**\n"
    assert payload["draft"] is False


def test_ci_toolchain_version_matches_rust_toolchain():
    channel = tomllib.loads((_REPO_ROOT / "rust-toolchain.toml").read_text(encoding="utf-8"))[
        "toolchain"
    ]["channel"]
    assert f'RUST_TOOLCHAIN: "{channel}"' in _ci_text()


def test_ci_defines_every_required_check_job():
    ci_text = _ci_text()
    for name in _required_checks():
        assert f"\n  {name}:\n" in ci_text, f"{name} 未在 ci.yml 中定义"
        assert f"post {name} " in ci_text, f"report-checks 没有为 {name} 写提交状态"


def test_required_checks_have_no_duplicates():
    checks = _required_checks()
    assert len(checks) == len(set(checks))


def test_plan_requires_wheels(tmp_path: pathlib.Path):
    publish = _publish()
    with pytest.raises(publish.PublishError, match="没有 wheel"):
        publish.wheel_paths(tmp_path)


def test_upsert_release_updates_by_release_id(monkeypatch):
    """更新已有 Release 时按编号发 PATCH，按 tag 的端点不存在。"""
    publish = _publish()
    calls: list[tuple[str, str, dict | None]] = []

    def fake_api(method, path, *, token, repo, payload=None):
        calls.append((method, path, payload))
        if method == "GET":
            return 200, {"id": 42, "body": "旧正文\n"}
        return 200, {"id": 42}

    monkeypatch.setattr(publish, "github_api", fake_api)
    assert publish.upsert_release("v1.0.0", "新正文\n", token="t", repo="o/r") == "更新"
    assert [(method, path) for method, path, _ in calls] == [
        ("GET", "/releases/tags/v1.0.0"),
        ("PATCH", "/releases/42"),
    ]
    assert calls[1][2]["body"] == "新正文\n"


def test_upsert_release_creates_when_absent(monkeypatch):
    """Release 不存在时创建，不发 PATCH。"""
    publish = _publish()
    calls: list[tuple[str, str]] = []

    def fake_api(method, path, *, token, repo, payload=None):
        calls.append((method, path))
        if method == "GET":
            return 404, None
        return 201, {"id": 7}

    monkeypatch.setattr(publish, "github_api", fake_api)
    assert publish.upsert_release("v1.0.0", "正文\n", token="t", repo="o/r") == "创建"
    assert calls == [("GET", "/releases/tags/v1.0.0"), ("POST", "/releases")]


def test_upsert_release_requires_a_release_id(monkeypatch):
    """读不到编号时更新必须报错，不能对不存在的端点发请求。"""
    publish = _publish()

    def fake_api(method, path, *, token, repo, payload=None):
        return 200, {"body": "旧正文\n"}

    monkeypatch.setattr(publish, "github_api", fake_api)
    with pytest.raises(publish.PublishError, match="没有 id"):
        publish.upsert_release("v1.0.0", "正文\n", token="t", repo="o/r")


def test_github_api_reports_404_on_write(monkeypatch):
    """写入请求的 404 是端点或权限问题，按错误抛出，GET 的 404 才表示不存在。"""
    publish = _publish()

    def raise_404(request, timeout=60):
        raise HTTPError(
            request.full_url, 404, "Not Found", {}, io.BytesIO(b'{"message": "Not Found"}')
        )

    monkeypatch.setattr(publish, "urlopen", raise_404)
    assert publish.github_api("GET", "/releases/tags/v1.0.0", token="t", repo="o/r") == (
        404,
        None,
    )
    with pytest.raises(publish.PublishError, match="返回 404"):
        publish.github_api("PATCH", "/releases/42", token="t", repo="o/r", payload={"body": "正文"})
