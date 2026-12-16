"""发布前冒烟：在项目目录之外的干净虚拟环境里安装 wheel 并调用 design_orbit。

生成物是带校验和的证据目录：

- manifest.json：一次运行的完整记录，含 tag、提交、wheel 校验和、各阶段结论
  与冒烟结果。
- wheel/<文件名>：被安装的 wheel，供事后核对校验和。
- stages/*.log：每一步的完整输出。
- SHA256SUMS：目录内各文件的校验和。

任一步失败时仍写证据，verdict 记为 fail，退出码非零，便于失败诊断。证据的
字段与校验和由 ci/release/check_smoke_evidence.py 复核，发布前的人工确认看
的就是这一份。

用法：
  python3 ci/release/smoke.py --tag v5.12.1 --wheel dist/e2m2e-5.12.1-*.whl
  python3 ci/release/smoke.py --tag v5.12.1 --wheel dist/*.whl --deps /tmp/wheel-deps.txt

依赖清单通常由 uv export --frozen --no-dev --no-emit-project --no-hashes 生成。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone

ROOT = pathlib.Path(__file__).resolve().parents[2]
SCHEMA = "e2m2e.smoke_evidence/1"
PROBE = ROOT / "ci" / "release" / "smoke_probe.py"


def sha256_of(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git_sha() -> str:
    """取本次运行的提交号，CI 里用环境变量，本地退回 git。"""
    sha = os.environ.get("CI_COMMIT_SHA", "").strip()
    if sha:
        return sha
    result = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=False
    )
    if result.returncode != 0:
        raise SystemExit("无法取得提交号：设置 CI_COMMIT_SHA 或在 git 仓库内运行")
    return result.stdout.strip()


def run_stage(
    name: str, command: list[str], log_path: pathlib.Path, env: dict[str, str] | None = None
) -> dict[str, object]:
    """执行一步并把完整输出写进日志，失败不抛出，由调用方汇总。"""
    started = time.monotonic()
    result = subprocess.run(command, capture_output=True, text=True, env=env, check=False)
    duration = round(time.monotonic() - started, 2)
    log_path.write_text(
        "\n".join(
            [
                f"$ {' '.join(command)}",
                "",
                "[stdout]",
                result.stdout,
                "[stderr]",
                result.stderr,
                "",
            ]
        ),
        encoding="utf-8",
    )
    return {
        "name": name,
        "command": " ".join(command),
        "log": str(log_path.name),
        "exit_code": result.returncode,
        "duration_s": duration,
    }


def write_sums(evidence: pathlib.Path) -> pathlib.Path:
    """按相对路径升序列出目录内各文件的校验和，跳过校验和文件自身。"""
    sums = evidence / "SHA256SUMS"
    lines = []
    for path in sorted(evidence.rglob("*")):
        if not path.is_file() or path == sums:
            continue
        lines.append(f"{sha256_of(path)}  {path.relative_to(evidence).as_posix()}")
    sums.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return sums


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="干净环境安装 wheel 并调用 design_orbit 的冒烟")
    parser.add_argument("--tag", required=True, help="发版 tag，例如 v5.12.1")
    parser.add_argument("--wheel", required=True, type=pathlib.Path, help="要安装的 wheel")
    parser.add_argument(
        "--out", type=pathlib.Path, default=ROOT / "smoke-evidence", help="证据目录"
    )
    parser.add_argument("--deps", type=pathlib.Path, default=None, help="依赖清单文件")
    parser.add_argument("--python", default=sys.executable, help="建虚拟环境用的解释器")
    args = parser.parse_args(argv)

    wheel = args.wheel.resolve()
    if not wheel.is_file():
        raise SystemExit(f"wheel 不存在：{wheel}")
    evidence = args.out.resolve()
    if evidence.exists():
        shutil.rmtree(evidence)
    stages_dir = evidence / "stages"
    stages_dir.mkdir(parents=True)
    wheel_dir = evidence / "wheel"
    wheel_dir.mkdir()
    shutil.copyfile(wheel, wheel_dir / wheel.name)

    venv = pathlib.Path(tempfile.mkdtemp(prefix="e2m2e-smoke-")) / "venv"
    venv_python = venv / "bin" / "python"
    stages: list[dict[str, object]] = []

    stages.append(
        run_stage("venv", [args.python, "-m", "venv", str(venv)], stages_dir / "01-venv.log")
    )
    if args.deps is not None:
        stages.append(
            run_stage(
                "deps",
                [str(venv_python), "-m", "pip", "install", "--quiet", "-r", str(args.deps)],
                stages_dir / "02-deps.log",
            )
        )
    stages.append(
        run_stage(
            "wheel",
            [
                str(venv_python),
                "-m",
                "pip",
                "install",
                "--quiet",
                "--no-deps",
                str(wheel),
            ],
            stages_dir / "03-wheel.log",
        )
    )

    probe_dir = pathlib.Path(tempfile.mkdtemp(prefix="e2m2e-probe-"))
    shutil.copyfile(PROBE, probe_dir / PROBE.name)
    env = dict(os.environ)
    env.setdefault("SPICE_KERNEL_DIR", str(ROOT / "kernels"))
    smoke = {"tool_count": 0, "status": "", "ok": False, "message": ""}
    probe_stage = run_stage(
        "probe",
        [str(venv_python), str(probe_dir / PROBE.name)],
        stages_dir / "04-probe.log",
        env=env,
    )
    stages.append(probe_stage)
    probe_log = (stages_dir / str(probe_stage["log"])).read_text(encoding="utf-8")
    for line in reversed(probe_log.splitlines()):
        text = line.strip()
        if text.startswith("{") and text.endswith("}"):
            try:
                parsed = json.loads(text)
            except json.JSONDecodeError:
                continue
            if isinstance(parsed, dict):
                smoke = {
                    "tool_count": int(parsed.get("tool_count") or 0),
                    "status": str(parsed.get("status") or ""),
                    "ok": bool(parsed.get("ok")),
                    "message": str(parsed.get("message") or ""),
                }
            break

    failed = [stage for stage in stages if stage["exit_code"] != 0]
    verdict = "fail" if failed or not smoke["ok"] else "pass"
    manifest = {
        "schema": SCHEMA,
        "tag": args.tag.strip(),
        "git_sha": git_sha(),
        "created_at": datetime.now(timezone.utc).isoformat(),
        "verdict": verdict,
        "wheel": {
            "file_name": wheel.name,
            "sha256": sha256_of(wheel),
            "size_bytes": wheel.stat().st_size,
        },
        "python": {
            "version": sys.version.split()[0],
            "implementation": sys.implementation.name,
        },
        "platform": {
            "sys_platform": sys.platform,
            "machine": os.uname().machine,
        },
        "stages": stages,
        "smoke": smoke,
    }
    (evidence / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    write_sums(evidence)
    print(f"冒烟结论 {verdict}，证据目录 {evidence}")
    if verdict != "pass":
        print("冒烟未通过，逐阶段日志见证据目录 stages/", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
