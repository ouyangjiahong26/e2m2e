"""冒烟证据复核：字段齐全、阶段全部通过、校验和一致。

发布前的人工确认看的是证据目录，本脚本负责判定它是否可信。缺字段、wheel
校验和不符、任一阶段非零退出、校验和清单与文件不一致时非零退出并逐条给出
原因。--self-test 用固定样例跑正反两向，覆盖正常证据与每一类坏证据，不读
真实证据目录。

用法：
  python3 ci/release/check_smoke_evidence.py --evidence smoke-evidence
  python3 ci/release/check_smoke_evidence.py --self-test
"""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import re
import shutil
import sys
import tempfile
from datetime import datetime
from typing import Any

SCHEMA = "e2m2e.smoke_evidence/1"
_SHA = re.compile(r"^[0-9a-f]{40}$")
_DIGEST = re.compile(r"^[0-9a-f]{64}$")
_TAG = re.compile(r"^v\d+\.\d+\.\d+$")


def sha256_of(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _require_text(mapping: dict[str, Any], key: str, label: str, problems: list[str]) -> str:
    value = mapping.get(key)
    if not isinstance(value, str) or not value.strip():
        problems.append(f"{label} 缺少 {key}")
        return ""
    return value.strip()


def _read_sums(path: pathlib.Path, problems: list[str]) -> dict[str, str]:
    sums: dict[str, str] = {}
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        problems.append(f"SHA256SUMS: 读取失败：{exc}")
        return sums
    for number, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        parts = line.split("  ", 1)
        if len(parts) != 2 or not _DIGEST.match(parts[0]):
            problems.append(f"SHA256SUMS 第 {number} 行不是 校验和 与 路径 的形式")
            continue
        sums[parts[1].strip()] = parts[0]
    return sums


def validate(evidence: pathlib.Path) -> list[str]:
    """返回全部问题，空列表表示证据可用。"""
    problems: list[str] = []
    manifest_path = evidence / "manifest.json"
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except OSError as exc:
        return [f"manifest.json: 读取失败：{exc}"]
    except json.JSONDecodeError as exc:
        return [f"manifest.json: 不是合法 JSON：{exc}"]
    if not isinstance(manifest, dict):
        return ["manifest.json: 顶层不是对象"]

    if manifest.get("schema") != SCHEMA:
        problems.append(f"manifest.json: schema 不是 {SCHEMA}")

    tag = _require_text(manifest, "tag", "manifest.json", problems)
    if tag and not _TAG.match(tag):
        problems.append(f"manifest.json: tag {tag!r} 不是 vX.Y.Z 形式")
    sha = _require_text(manifest, "git_sha", "manifest.json", problems)
    if sha and not _SHA.match(sha):
        problems.append(f"manifest.json: git_sha {sha!r} 不是 40 位小写十六进制")
    created = _require_text(manifest, "created_at", "manifest.json", problems)
    if created:
        try:
            datetime.fromisoformat(created)
        except ValueError:
            problems.append(f"manifest.json: created_at {created!r} 不是 ISO 8601 时间")
    verdict = _require_text(manifest, "verdict", "manifest.json", problems)
    if verdict and verdict != "pass":
        problems.append(f"manifest.json: verdict 为 {verdict}，冒烟未通过")

    wheel = manifest.get("wheel")
    if not isinstance(wheel, dict):
        problems.append("manifest.json: 缺少 wheel 节")
    else:
        name = _require_text(wheel, "file_name", "wheel", problems)
        digest = _require_text(wheel, "sha256", "wheel", problems)
        size = wheel.get("size_bytes")
        if not isinstance(size, int) or isinstance(size, bool) or size <= 0:
            problems.append("wheel: size_bytes 不是正整数")
        wheel_path = evidence / "wheel" / name if name else None
        if wheel_path is not None:
            if not wheel_path.is_file():
                problems.append(f"wheel: 证据目录里没有 {name}")
            else:
                if digest and sha256_of(wheel_path) != digest:
                    problems.append(f"wheel: {name} 的校验和与 manifest 记录不符")
                if isinstance(size, int) and wheel_path.stat().st_size != size:
                    problems.append(f"wheel: {name} 的字节数与 manifest 记录不符")

    python_info = manifest.get("python")
    if not isinstance(python_info, dict):
        problems.append("manifest.json: 缺少 python 节")
    else:
        _require_text(python_info, "version", "python", problems)
        _require_text(python_info, "implementation", "python", problems)

    platform_info = manifest.get("platform")
    if not isinstance(platform_info, dict):
        problems.append("manifest.json: 缺少 platform 节")
    else:
        _require_text(platform_info, "sys_platform", "platform", problems)
        _require_text(platform_info, "machine", "platform", problems)

    stages = manifest.get("stages")
    if not isinstance(stages, list) or not stages:
        problems.append("manifest.json: stages 为空")
    else:
        for index, stage in enumerate(stages):
            label = f"stages[{index}]"
            if not isinstance(stage, dict):
                problems.append(f"{label}: 不是对象")
                continue
            for key in ("name", "command", "log"):
                _require_text(stage, key, label, problems)
            log = stage.get("log")
            if isinstance(log, str) and log and not (evidence / "stages" / log).is_file():
                problems.append(f"{label}: 缺少阶段日志 {log}")
            code = stage.get("exit_code")
            if not isinstance(code, int) or isinstance(code, bool):
                problems.append(f"{label}: exit_code 不是整数")
            elif code != 0:
                problems.append(f"{label}: exit_code 为 {code}，该阶段未通过")
            duration = stage.get("duration_s")
            if not isinstance(duration, (int, float)) or isinstance(duration, bool):
                problems.append(f"{label}: duration_s 不是数值")
            elif duration < 0:
                problems.append(f"{label}: duration_s 为负")

    smoke = manifest.get("smoke")
    if not isinstance(smoke, dict):
        problems.append("manifest.json: 缺少 smoke 节")
    else:
        count = smoke.get("tool_count")
        if not isinstance(count, int) or isinstance(count, bool) or count <= 0:
            problems.append("smoke: tool_count 不是正整数，工具面没有随 wheel 分发")
        _require_text(smoke, "status", "smoke", problems)
        if smoke.get("ok") is not True:
            problems.append("smoke: ok 不为 true")

    sums = _read_sums(evidence / "SHA256SUMS", problems)
    files = {
        path.relative_to(evidence).as_posix()
        for path in evidence.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    }
    for relative in sorted(files):
        recorded = sums.get(relative)
        if recorded is None:
            problems.append(f"SHA256SUMS: 缺少 {relative}")
        elif sha256_of(evidence / relative) != recorded:
            problems.append(f"SHA256SUMS: {relative} 的校验和不符")
    for relative in sorted(set(sums) - files):
        problems.append(f"SHA256SUMS: 列出了不存在的文件 {relative}")
    return problems


def _write_fixture(root: pathlib.Path) -> None:
    """写一份通过检查的最小证据目录，供自检的正样例与各种反例使用。"""
    (root / "stages").mkdir(parents=True, exist_ok=True)
    (root / "wheel").mkdir(exist_ok=True)
    wheel = root / "wheel" / "e2m2e-5.12.1-cp310-abi3-manylinux_2_35_x86_64.whl"
    wheel.write_bytes(b"wheel-bytes")
    (root / "stages" / "01-venv.log").write_text("ok\n", encoding="utf-8")
    manifest = {
        "schema": SCHEMA,
        "tag": "v5.12.1",
        "git_sha": "0" * 40,
        "created_at": "2026-12-12T00:00:00+00:00",
        "verdict": "pass",
        "wheel": {
            "file_name": wheel.name,
            "sha256": sha256_of(wheel),
            "size_bytes": wheel.stat().st_size,
        },
        "python": {"version": "3.13.2", "implementation": "cpython"},
        "platform": {"sys_platform": "linux", "machine": "x86_64"},
        "stages": [
            {
                "name": "venv",
                "command": "python -m venv venv",
                "log": "01-venv.log",
                "exit_code": 0,
                "duration_s": 1.5,
            }
        ],
        "smoke": {
            "tool_count": 42,
            "status": "CONVERGED",
            "ok": True,
            "message": "任务完成",
        },
    }
    (root / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    lines = []
    for path in sorted(root.rglob("*")):
        if path.is_file() and path.name != "SHA256SUMS":
            lines.append(f"{sha256_of(path)}  {path.relative_to(root).as_posix()}")
    (root / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _rewrite_sums(root: pathlib.Path) -> None:
    lines = []
    for path in sorted(root.rglob("*")):
        if path.is_file() and path.name != "SHA256SUMS":
            lines.append(f"{sha256_of(path)}  {path.relative_to(root).as_posix()}")
    (root / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _mutations() -> list[tuple[str, str]]:
    """返回自检的反例清单，每项是 (用例名, 期望出现的原因片段)。"""
    return [
        ("缺 git_sha", "git_sha"),
        ("缺 wheel 校验和", "sha256"),
        ("wheel 被改动", "校验和与 manifest 记录不符"),
        ("阶段失败", "该阶段未通过"),
        ("缺阶段日志", "缺少阶段日志"),
        ("verdict 为 fail", "冒烟未通过"),
        ("工具面为空", "tool_count"),
        ("校验和清单缺条目", "缺少 wheel/"),
        ("证据目录多出文件", "缺少 stray.txt"),
    ]


def _apply(name: str, root: pathlib.Path) -> None:
    manifest_path = root / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if name == "缺 git_sha":
        del manifest["git_sha"]
    elif name == "缺 wheel 校验和":
        del manifest["wheel"]["sha256"]
    elif name == "wheel 被改动":
        (root / "wheel" / manifest["wheel"]["file_name"]).write_bytes(b"tampered")
    elif name == "阶段失败":
        manifest["stages"][0]["exit_code"] = 1
    elif name == "缺阶段日志":
        (root / "stages" / manifest["stages"][0]["log"]).unlink()
    elif name == "verdict 为 fail":
        manifest["verdict"] = "fail"
    elif name == "工具面为空":
        manifest["smoke"]["tool_count"] = 0
    elif name == "校验和清单缺条目":
        lines = (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        kept = [line for line in lines if "wheel/" not in line]
        (root / "SHA256SUMS").write_text("\n".join(kept) + "\n", encoding="utf-8")
        return
    elif name == "证据目录多出文件":
        (root / "stray.txt").write_text("x\n", encoding="utf-8")
        return
    else:
        raise SystemExit(f"自检用例未定义：{name}")
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    _rewrite_sums(root)


def self_test() -> int:
    """正样例通过，每个反例只报出预期原因。"""
    failures: list[str] = []
    with tempfile.TemporaryDirectory(prefix="e2m2e-evidence-") as tmp:
        base = pathlib.Path(tmp) / "good"
        _write_fixture(base)
        problems = validate(base)
        if problems:
            failures.append(f"正样例未通过：{problems}")
        for name, expected in _mutations():
            case = pathlib.Path(tmp) / name.replace(" ", "_")
            shutil.copytree(base, case)
            _apply(name, case)
            problems = validate(case)
            if not problems:
                failures.append(f"{name}：未报出问题")
            elif not any(expected in problem for problem in problems):
                failures.append(f"{name}：未报出期望原因 {expected}，实际 {problems}")
    if failures:
        for failure in failures:
            print(failure, file=sys.stderr)
        print("冒烟证据自检失败", file=sys.stderr)
        return 1
    print("冒烟证据自检通过：1 个正样例与 9 个反例")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="复核发布前冒烟的证据目录")
    parser.add_argument("--evidence", type=pathlib.Path, default=None, help="证据目录")
    parser.add_argument("--self-test", action="store_true", help="跑正反样例，不读真实证据")
    args = parser.parse_args(argv)
    if args.self_test:
        return self_test()
    if args.evidence is None:
        parser.error("需要 --evidence 或 --self-test")
    problems = validate(args.evidence)
    if problems:
        for problem in problems:
            print(problem, file=sys.stderr)
        print("冒烟证据复核失败", file=sys.stderr)
        return 1
    print(f"冒烟证据复核通过：{args.evidence}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
