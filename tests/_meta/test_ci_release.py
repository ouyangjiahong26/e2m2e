"""CI 与发版脚本的自测（#1009）。

守护 ci/release/validate.py 的五处版本与两份文本检查、ci/release/publish.py
的上传计划、scripts/report_ci_checks.py 的提交状态折算，以及 .gitlab-ci.yml
与脚本之间的两份约定：缓存键里的工具链版本与 rust-toolchain.toml 一致，
report-checks 的必需作业清单在配置里都有同名作业。用例只读文本与临时目录，
不访问网络，不需要编译扩展。
"""

from __future__ import annotations

import importlib.util
import pathlib

import pytest
import tomllib

pytestmark = pytest.mark.aux

_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_VERSION = "5.13.0"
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


def _report():
    return _load("report_ci_checks", _REPO_ROOT / "scripts" / "report_ci_checks.py")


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
            f"# Changelog\n\n## [Unreleased]\n\n## [{_VERSION}] - 2026-12-12\n\n"
            + changelog
            + "\n## [5.12.0] - 2026-12-01\n\n### FIX\n- 旧改动\n",
            encoding="utf-8",
        )
    if notes is not None:
        releases = root / "docs" / "releases"
        releases.mkdir(parents=True)
        (releases / f"{_TAG}.md").write_text(notes, encoding="utf-8")


def test_repository_release_inputs_are_consistent():
    """仓库自身的 v5.13.0 版本源、CHANGELOG 小节与发版说明齐备。"""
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


def test_publish_plan_skips_uploaded_wheels():
    publish = _publish()
    wheels = [
        pathlib.Path("dist/e2m2e-5.12.1-linux.whl"),
        pathlib.Path("dist/e2m2e-5.12.1-win.whl"),
    ]
    available = publish.parse_package_files(
        [
            {
                "name": "e2m2e",
                "version": "5.12.1",
                "files": [{"file_name": "e2m2e-5.12.1-linux.whl"}],
            },
            {"name": "other", "version": "5.12.1", "files": [{"file_name": "x.whl"}]},
        ]
    )
    to_upload, skipped = publish.plan_uploads(wheels, available, "5.12.1")
    assert [path.name for path in skipped] == ["e2m2e-5.12.1-linux.whl"]
    assert [path.name for path in to_upload] == ["e2m2e-5.12.1-win.whl"]


def test_publish_release_payload_keeps_notes_verbatim():
    publish = _publish()
    payload = publish.release_payload("v5.12.1", "**中文**\n")
    assert payload["tag_name"] == "v5.12.1"
    assert payload["name"] == "5.12.1"
    assert payload["description"] == "**中文**\n"


def test_commit_statuses_cover_every_required_job():
    report = _report()
    jobs = [
        {"name": name, "status": "success", "web_url": f"https://x/{name}"}
        for name in report.CHECK_JOBS
    ]
    statuses = report.commit_statuses(jobs)
    assert [status["name"] for status in statuses] == list(report.CHECK_JOBS)
    assert {status["state"] for status in statuses} == {"success"}


def test_commit_statuses_report_missing_job_as_failed():
    report = _report()
    statuses = report.commit_statuses([])
    assert {status["state"] for status in statuses} == {"failed"}
    assert all("未出现" in status["description"] for status in statuses)


def test_ci_toolchain_version_matches_rust_toolchain():
    pipeline = (_REPO_ROOT / ".gitlab-ci.yml").read_text(encoding="utf-8")
    channel = tomllib.loads((_REPO_ROOT / "rust-toolchain.toml").read_text(encoding="utf-8"))[
        "toolchain"
    ]["channel"]
    assert f'RUST_VERSION: "{channel}"' in pipeline


def test_ci_defines_every_required_check_job():
    pipeline = (_REPO_ROOT / ".gitlab-ci.yml").read_text(encoding="utf-8")
    for name in _report().CHECK_JOBS:
        assert f"\n{name}:" in pipeline, f"{name} 未在 .gitlab-ci.yml 中定义"


def test_publish_uses_job_token_header(monkeypatch):
    """job token 只认 JOB-TOKEN 头，放进 PRIVATE-TOKEN 会被判为无效凭据。"""
    publish = _publish()
    monkeypatch.delenv("GITLAB_TOKEN", raising=False)
    monkeypatch.setenv("CI_JOB_TOKEN", "job-token")
    token, headers = publish.credentials()
    assert token == "job-token"
    assert headers == {"JOB-TOKEN": "job-token"}


def test_publish_prefers_personal_token(monkeypatch):
    """本地补发用 GITLAB_TOKEN，走 PRIVATE-TOKEN。"""
    publish = _publish()
    monkeypatch.setenv("GITLAB_TOKEN", "pat")
    monkeypatch.setenv("CI_JOB_TOKEN", "job-token")
    token, headers = publish.credentials()
    assert token == "pat"
    assert headers == {"PRIVATE-TOKEN": "pat"}


def test_commit_statuses_require_api_scope_token(monkeypatch):
    """写提交状态需要 api 范围令牌，read_api 与 job token 都不行。"""
    report = _report()
    monkeypatch.delenv("CI_STATUS_TOKEN", raising=False)
    with pytest.raises(report.StatusError, match="CI_STATUS_TOKEN"):
        report._token()
