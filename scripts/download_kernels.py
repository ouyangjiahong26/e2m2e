"""下载 SPICE 内核文件到 ``kernels/``，供星历动力学测试与运行使用。

与 :mod:`scripts.download_cspice` 对称：后者取 CSPICE 编译包（构建期），
本脚本取星历/姿态/闰秒等内核（运行期）。来源为公开资产项目
``cislunarspace/e2m2e-assets`` 的 generic 包 ``kernels``（版本 ``v2``），
国内网络可达（NAIF 官方源常不可达）。

仓库已提交体积小的内核（.tls/.tpc/.bpc/.tf），星历 ``.bsp``（百 MB 级、
由 git-lfs 跟踪）在无 LFS 的检出中仅为指针文件，本脚本识别并重下。脚本
按内置清单拉取包内全部内核文件，已存在的真实文件跳过（幂等），故重复
运行零下载。包为冻结资产，清单与包内容一一对应，补文件须新开包版本并
同步改 ``VERSION`` 与 ``FILES``。

用法：
    python scripts/download_kernels.py [--kernel-dir DIR]

默认内核目录：仓库根 ``kernels/``（与 ``tests/kernel_helpers.py`` 的
``SPICE_KERNEL_DIR`` 默认一致）。

鉴权：资产项目公开，匿名即可下载。资产项目转为私有后设 ``JIHULAB_TOKEN``
（极狐个人访问令牌）走 ``PRIVATE-TOKEN`` 通道。本仓 CI 在自建实例上运行，
``CI_JOB_TOKEN`` 对极狐无效，不使用（与 download_cspice.py 同）。
"""

from __future__ import annotations

import argparse
import ipaddress
import os
import pathlib
import socket
import sys
import urllib.parse
import urllib.request

JIHULAB = "https://jihulab.com"
PROJECT_PATH = "cislunarspace/e2m2e-assets"
PACKAGE = "kernels"
VERSION = "v2"
# 包内文件清单（file_name, size）。Jihulab 的包文件列表 API 不可用，
# 清单随冻结的 v2 资产集内置。
FILES: tuple[tuple[str, int], ...] = (
    ("de421.bsp", 16790528),
    ("de421.cmt", 1385),
    ("de430.bsp", 119741440),
    ("de440s.bsp", 32726016),
    ("earth_latest_high_prec.bpc", 5037056),
    # INPOP21a 的 spice 格式历表对：主文件加时间星历，供 GCRSEBCRSSystem 使用。
    ("inpop21a_TDB_m100_p100_spice.bsp", 22318080),
    ("inpop21a_TDB_m100_p100_spice_time.bsp", 5694464),
    ("naif0011.tls", 5086),
    ("naif0012.tls", 5255),
    ("pck00010.tpc", 130204),
    ("SPICEEarthPredictedKernel.bpc", 19179520),
    ("SPICELunaCurrentKernel.bpc", 1770496),
    ("SPICELunaFrameKernel.tf", 21437),
)

#: 仓库内 pck00010.tpc 经 LF 归一化后的字节数（包内 CRLF 原件见 FILES），
#: 跳过校验时与清单尺寸同为可接受值，其余尺寸删除重下。
PCK00010_REPO_SIZE = 126143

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
    """极狐鉴权头（可选）：仅 ``JIHULAB_TOKEN``。``CI_JOB_TOKEN`` 属于本仓 CI 实例，对极狐无效。"""
    pat = os.environ.get("JIHULAB_TOKEN")
    if pat:
        return {"PRIVATE-TOKEN": pat}
    return {}


def _file_url(name: str) -> str:
    quoted = urllib.parse.quote(name)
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
        # 半成品文件留存会让下次运行的跳过分支误判已下载，删掉再抛
        dest.unlink(missing_ok=True)
        raise


def _is_lfs_pointer(path: pathlib.Path) -> bool:
    """判断文件是否为未拉取的 git-lfs 指针（检出于无 LFS 的环境，如 CI）。

    指针文件仅数百字节且以 "version https://git-lfs" 开头；真实内核
    远大于 1 KiB。仓库自 #517 起 LFS 跟踪 .bsp，此类文件须重下。
    """
    if path.stat().st_size > 1024:
        return False
    with path.open("rb") as fh:
        return fh.read(64).startswith(b"version https://git-lfs")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=f"从 Jihulab 包仓库 kernels/{VERSION} 下载 SPICE 内核到 kernels/（幂等）"
    )
    parser.add_argument("--kernel-dir", type=pathlib.Path, default=ROOT / "kernels")
    args = parser.parse_args()

    kernel_dir = args.kernel_dir
    kernel_dir.mkdir(parents=True, exist_ok=True)

    fetched = 0
    skipped = 0
    for name, size in FILES:
        dest = kernel_dir / name
        # 已存在且非 LFS 指针的文件也按清单校验尺寸：下载中断留下的
        # 不完整文件（含 0 字节）不再被跳过分支永久留存，kernels/ 进
        # CI 缓存时也不会跨流水线传播。仓库内 pck00010.tpc 是 LF 归一化
        # 副本，与包内 CRLF 原件字节数不同，两者都可接受。
        if dest.is_file() and not _is_lfs_pointer(dest):
            actual = dest.stat().st_size
            if actual == size or (name == "pck00010.tpc" and actual == PCK00010_REPO_SIZE):
                skipped += 1
                continue
            dest.unlink()
        _download(_file_url(name), dest)
        actual = dest.stat().st_size
        if actual != size:
            dest.unlink()
            raise SystemExit(
                f"{name} 下载后大小 {actual} 与清单 {size} 不符，已删除该文件。"
                "清单与包仓库不一致时须更新 FILES，重试无效"
            )
        fetched += 1

    print(
        f"kernels/{VERSION}: 下载 {fetched} 个内核，跳过 {skipped} 个（已存在）写入 {kernel_dir}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
