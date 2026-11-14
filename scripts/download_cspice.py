"""下载并解压 SPICE 编译包，输出 CSPICE_DIR 供 cspice-rs-sys 构建使用。

背景：仓库不启用 ``cspice-rs-sys`` 的 ``downloadcspice`` feature（其从 naif.jpl.nasa.gov 下载
CSPICE 源码就地编译，国内网络常不可达，构建时 TCP 超时），CSPICE 一律经本脚本从
公开资产项目 ``cislunarspace/e2m2e-assets`` 的 Jihulab 包仓库下载预编译 MICE 工具包
（generic 包 ``cspice`` 版本 ``v1`` 的文件 ``cspice-windows.zip`` /
``cspice-linux.zip`` / ``cspice-linux-aarch64.zip``），解压后把 ``mice_{platform}``
目录作为 ``CSPICE_DIR`` 输出。``cspice-rs-sys`` 的 build.rs 检测到
``CSPICE_DIR`` 即使用之；缺 ``CSPICE_DIR`` 且未启用 ``downloadcspice`` 时构建直接报错。

文件按操作系统 × 架构选择：x86_64 Linux 与 aarch64 Linux 各自独立的 zip
（``cspice-linux.zip`` / ``cspice-linux-aarch64.zip``），aarch64 库由专用流水线从
NAIF 源码包编译后发布到包仓库（NAIF 官方无 Linux ARM64 预编译包）。解压子目录
按文件区分（x86_64 沿用 MICE 包的 ``mice_linux``，aarch64 为 ``mice_linux_aarch64``），
避免同一缓存目录下两架构产物互相覆盖。Windows 仅 x86_64，维持原 ``mice_windows``。

用法：
    python scripts/download_cspice.py [--cache-dir DIR]
    python scripts/download_cspice.py --print-cspice-dir

不传参数：下载（若未缓存）+ 解压到缓存，在 stdout 打印 ``CSPICE_DIR=<dir>``。
shell 侧用 ``eval "$(python scripts/download_cspice.py)"`` 赋值。CI 侧写入文件后
source，或经 ``artifacts:reports:dotenv`` 传递。
``--print-cspice-dir``：仅打印已解压的 ``CSPICE_DIR`` 纯路径（供 shell ``$(...)`` 捕获）。

默认缓存目录：仓库根 ``.cspice/``（gitignore 已忽略）。

鉴权：资产项目公开，匿名即可下载。``JIHULAB_TOKEN``（个人访问令牌）与
``CI_JOB_TOKEN`` 存在时仍走鉴权通道，供资产项目转为私有时复用
（与 download_kernels.py 同）。
"""

from __future__ import annotations

import argparse
import ipaddress
import os
import pathlib
import platform
import shutil
import socket
import sys
import urllib.parse
import urllib.request
import zipfile

JIHULAB = "https://jihulab.com"
PROJECT_PATH = "cislunarspace/e2m2e-assets"
PACKAGE = "cspice"
VERSION = "v1"
# (操作系统, 架构) → (包内文件名, 解压后 CSPICE 子目录名)
ASSET_BY_PLATFORM = {
    ("windows", "x86_64"): ("cspice-windows.zip", "mice_windows"),
    ("linux", "x86_64"): ("cspice-linux.zip", "mice_linux"),
    ("linux", "aarch64"): ("cspice-linux-aarch64.zip", "mice_linux_aarch64"),
}
# 架构归一化：各平台对同一 ISA 的 machine 字符串不尽相同
_MACHINE_ALIASES = {"amd64": "x86_64", "arm64": "aarch64"}

ROOT = pathlib.Path(__file__).resolve().parents[1]


def assert_safe_url(url: str) -> str:
    """服务端请求边界：仅 http/https，且解析后全部地址为公网。

    拒绝 localhost、环回、私有与保留段。校验通过返回原 url，
    供调用点内联使用。
    """
    parts = urllib.parse.urlsplit(url)
    if parts.scheme not in ("http", "https"):
        raise ValueError(f"仅允许 http/https 协议：{url}")
    host = parts.hostname or ""
    for info in socket.getaddrinfo(host, None):
        ip = ipaddress.ip_address(info[4][0])
        if not ip.is_global:
            raise ValueError(f"禁止访问非公网地址：{host}（{ip}）")
    return url


class _SafeRedirectHandler(urllib.request.HTTPRedirectHandler):
    """重定向目标逐一校验（初始 URL 合法不代表跳转目标合法）。"""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        assert_safe_url(newurl)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


_safe_opener = urllib.request.build_opener(_SafeRedirectHandler)


def _project_ref() -> str:
    """项目全路径的 URL 编码形式，供嵌入 API 路径。"""
    return urllib.parse.quote(PROJECT_PATH, safe="")


def _auth_headers() -> dict[str, str]:
    """Jihulab 鉴权头（可选）：``JIHULAB_TOKEN`` 或 CI 内 ``CI_JOB_TOKEN``。"""
    pat = os.environ.get("JIHULAB_TOKEN")
    if pat:
        return {"PRIVATE-TOKEN": pat}
    job = os.environ.get("CI_JOB_TOKEN")
    if job:
        return {"Job-Token": job}
    return {}


def _platform() -> tuple[str, str]:
    """返回 (操作系统, 架构)，二者都归一化到 ASSET_BY_PLATFORM 的键。"""
    sys_platform = sys.platform
    if sys_platform.startswith("win"):
        os_name = "windows"
    elif sys_platform.startswith("linux"):
        os_name = "linux"
    else:
        raise SystemExit(f"不支持平台：{sys_platform}（当前仅支持 windows/linux）")
    machine = platform.machine().lower()
    machine = _MACHINE_ALIASES.get(machine, machine)
    return os_name, machine


def _asset(platform_key: tuple[str, str]) -> tuple[str, str]:
    try:
        return ASSET_BY_PLATFORM[platform_key]
    except KeyError:
        raise SystemExit(
            f"无 {platform_key[0]}/{platform_key[1]} 的 CSPICE 预编译包，"
            f"支持的平台：{sorted(ASSET_BY_PLATFORM)}"
        ) from None


def _asset_url(asset: str) -> str:
    quoted = urllib.parse.quote(asset)
    return (
        f"{JIHULAB}/api/v4/projects/{_project_ref()}/packages/generic/{PACKAGE}/{VERSION}/{quoted}"
    )


def _download(url: str, dest: pathlib.Path) -> None:
    print(f"下载 {url} 写入 {dest}", file=sys.stderr)
    req = urllib.request.Request(assert_safe_url(url), headers=_auth_headers())
    try:
        with _safe_opener.open(req) as resp, dest.open("wb") as fh:
            fh.write(resp.read())
    except BaseException:
        # 半成品文件留存会让缓存的跳过分支误判已下载，删掉再抛
        dest.unlink(missing_ok=True)
        raise


def _ensure_extracted(cache_dir: pathlib.Path) -> pathlib.Path:
    """下载（若未缓存）并解压 MICE 包，返回指向 ``mice_{platform}`` 的目录。"""
    asset, subdir = _asset(_platform())
    target = cache_dir / subdir
    if target.is_dir() and (target / "include" / "SpiceUsr.h").is_file():
        return target

    cache_dir.mkdir(parents=True, exist_ok=True)
    zip_path = cache_dir / asset
    if not zip_path.is_file():
        _download(_asset_url(asset), zip_path)
    print(f"解压 {zip_path} 到 {cache_dir}", file=sys.stderr)
    try:
        with zipfile.ZipFile(zip_path) as zf:
            zf.extractall(cache_dir)
    except zipfile.BadZipFile:
        # 坏 zip 留存会让下次运行跳过下载，删掉再报，重试即可恢复
        zip_path.unlink()
        raise SystemExit(f"{asset} 解压失败（zip 损坏），已删除该文件，请重试") from None
    if not target.is_dir():
        raise SystemExit(f"解压后未找到 {subdir}/（zip 结构异常）")
    # 平台修补：cspice-rs-sys 用 ``rustc-link-lib=static=cspice`` 链接，
    # Linux 下 cargo 找 ``libcspice.a``，但 MICE 包 lib/ 只带 ``cspice.a``
    # （官方 downloadcspice 分支会重命名，CSPICE_DIR 路径不会）。
    if _platform()[0] == "linux":
        src = target / "lib" / "cspice.a"
        dst = target / "lib" / "libcspice.a"
        if src.is_file() and not dst.is_file():
            shutil.copyfile(src, dst)
            print(f"已生成 {dst}（cspice-rs-sys 需要 libcspice.a）", file=sys.stderr)
    return target


def main() -> None:
    parser = argparse.ArgumentParser(
        description="下载并解压 SPICE 编译包，输出 CSPICE_DIR（供 cspice-rs-sys 构建）"
    )
    parser.add_argument("--cache-dir", type=pathlib.Path, default=ROOT / ".cspice")
    parser.add_argument(
        "--print-cspice-dir",
        action="store_true",
        help="仅打印已解压的 CSPICE_DIR（供 shell $(...) 捕获）",
    )
    args = parser.parse_args()

    cspice_dir = _ensure_extracted(args.cache_dir)
    if args.print_cspice_dir:
        print(cspice_dir)
        return
    # 输出 ``NAME=VALUE`` 变量文件格式：shell ``eval $(...)`` 与 CI 的
    # dotenv 报告（``artifacts:reports:dotenv``）都按此解析。
    print(f"CSPICE_DIR={cspice_dir}")


if __name__ == "__main__":
    main()
