"""SPICE 内核管理器：加载/卸载/簿记/缓存开关与内核搜索。

数据层 SPICE 实现的编排模块（ADR 0011 迁移，源：``core/spice.py``）。
``class SPICEManager`` 组合两个协作模块（#751 拆分）：

- ``registry.py``：纯数据表与纯函数（NAIF ID、SPK 内核对应 datum 的白名单、
  行星名别名表、搜索偏好），无 IO 无状态。
- ``queries.py``：``KernelQueryMixin`` 查询面（UTC 与 ET 换算、天体状态/位置、
  pxform、GM），实现 :class:`EphemerisProvider` 的对应方法。

本模块保留：闰秒自动加载、双侧 furnsh/unload 与 datum 簿记（ADR 0048
的锁、失败回滚与告警约定）、预插值缓存开关、星历内核搜索，以及
给出当前 GM 基准的 ``ephemeris_datum`` 属性。

SPICE 内核文件说明：

1. 闰秒内核（``.tls``）：提供 UTC 与 ET 换算所需的闰秒表。自动
   在被加载内核的同级目录、仓库内置 ``kernels/`` 目录、
   ``SPICE_KERNEL_DIR`` 环境变量指定的路径中按序搜索。
2. 星历内核（``.bsp``）：包含天体位置/速度数据（如 JPL DE440）。
   需要手动加载，可通过 :meth:`SPICEManager.find_ephemeris_kernel` 搜索或
   :meth:`SPICEManager.load_kernel` 加载。

依赖方向：数据层只依赖外部库（numpy/spiceypy/scipy）与包根共享内核叶
（exceptions/spice_ext，ADR 0039）。Rust 侧内核后端（native 池加自有
cspice 池）的桥接经 spice_ext 直达 Rust 扩展，不经过数值层门面。
"""

from __future__ import annotations

import inspect
import logging
import os
import re
import threading
from pathlib import Path
from typing import TYPE_CHECKING

from ._spice_loader import get_spiceypy
from .provider import EphemerisProvider
from .queries import KernelQueryMixin
from .registry import (
    _APPROXIMATED_KERNELS,
    _BODY_ID_ALIASES,
    _DATUM_KERNEL_PREFERENCE,
    _DEFAULT_EPHEMERIS_DATUM,
    _EPHEMERIS_KERNEL_PRIORITY,
    _datum_for_kernel,
    _spk_kernel_name,
)

if TYPE_CHECKING:
    from .ephem_cache import EphemCache

_logger = logging.getLogger(__name__)


def _naif_key(spice, body: str) -> str:
    """单个天体名转 NAIF 编号字符串。未注册的名字用大写名。"""
    from spiceypy.utils.exceptions import SpiceyError

    try:
        naif_id = spice.bods2c(body)
    except SpiceyError:
        return body.upper()
    return str(naif_id) if naif_id > 0 else body.upper()


def _naif_keys(bodies: list[str]) -> list[str]:
    """批量转换天体名。``spiceypy`` 缺失时全部改用大写名。

    每个天体独立转换：一个名字未注册只影响它自己，不让整批改用名字。
    其他异常（编程错误等）原样上抛。
    """
    try:
        spice = get_spiceypy()
    except ImportError:
        return [body.upper() for body in bodies]
    return [_naif_key(spice, body) for body in bodies]


#: ``kdata`` 文件名缓冲长度。Windows 长路径（含 ``\\?\`` 前缀）留足余量。
_KDATA_NAME_LEN = 1024


def _ephemeris_entries_in_pool(spice) -> list[tuple[str, str]] | None:
    """按 CSPICE 池的加载次序排出星历内核簿记，无星历内核时为空列表。

    池按实例计数并保留加载次序，同一文件的生效位置是它最近一条实例的位置，
    所以池状态就是“重叠覆盖段取后加载者”的事实来源。重复加载的文件按末次出现
    去重，与 :attr:`SPICEManager.ephemeris_datum` 取末位的规则一致。

    查询失败返回 None，调用方保持既有簿记并告警：诊断失败不应改写 GM 基准。
    """
    from spiceypy.utils.exceptions import SpiceyError

    try:
        total = spice.ktotal("ALL")
        entries: list[tuple[str, str]] = []
        for index in range(total):
            path = os.path.abspath(spice.kdata(index, "ALL", _KDATA_NAME_LEN, 16)[0])
            datum = _datum_for_kernel(path)
            if datum is None:
                continue
            entries[:] = [entry for entry in entries if entry[0] != path]
            entries.append((path, datum))
    except SpiceyError:
        # 只捕获 SPICE 层失败（如 kdata 的 NotFoundError）。属性缺失、签名
        # 不符这类代码缺陷照常上抛，不当作“查询池失败”忽略。
        _logger.warning("查询内核池失败，保留现有 GM 簿记", exc_info=True)
        return None
    return entries


# 闰秒内核（.tls 文件）的搜索路径列表。
# 按优先级依次搜索：先项目内置 kernels 目录，再环境变量 SPICE_KERNEL_DIR。
# 注意：data/kernels/ 距仓库根三级，仓库根用 parents[3]。
_REPO_ROOT = Path(__file__).resolve().parents[3]
_LEAPSECOND_SEARCH_PATHS: list[str] = [
    str(_REPO_ROOT / "kernels"),
    os.environ.get("SPICE_KERNEL_DIR", ""),
]


def _find_leapseconds_kernel(search_paths: list[str] | None = None) -> str | None:
    """在预定义的搜索路径中查找闰秒内核文件（.tls）。

    前一个含 ``.tls`` 的搜索路径优先，不跨路径比较。同一路径内有多份时，
    选 ``DELTET/DELTA_AT`` 覆盖最新生效日期的那份（naif0012 优先于
    naif0011），不依赖目录枚举顺序。日期相同或都解析不出时取路径字典序
    最后一份，保证结果确定。
    """
    paths = _LEAPSECOND_SEARCH_PATHS if search_paths is None else search_paths
    for search_dir in paths:
        if not search_dir or not os.path.isdir(search_dir):
            continue
        candidates = [
            os.path.join(root, f)
            for root, _dirs, files in os.walk(search_dir)
            for f in files
            if f.endswith(".tls")
        ]
        if candidates:
            return _select_latest_leapseconds(candidates)
    return None


_MONTHS = {
    "JAN": 1,
    "FEB": 2,
    "MAR": 3,
    "APR": 4,
    "MAY": 5,
    "JUN": 6,
    "JUL": 7,
    "AUG": 8,
    "SEP": 9,
    "OCT": 10,
    "NOV": 11,
    "DEC": 12,
}
_DELTA_AT_BLOCK = re.compile(r"DELTET/DELTA_AT\s*=\s*\((.*?)\)", re.DOTALL)
_LEAPSECOND_DATE = re.compile(r"@\s*(\d{4})-([A-Za-z]{3})-(\d{1,2})")


def _latest_leapsecond_date(path: str) -> tuple[int, int, int] | None:
    """解析 LSK 的 ``DELTET/DELTA_AT``，返回表中最后生效的日期。

    读不到文件或没有日期条目时返回 ``None``，由调用方排到可解析候选之后。
    """
    try:
        with open(path, encoding="utf-8", errors="ignore") as fh:
            content = fh.read()
    except OSError:
        return None
    block = _DELTA_AT_BLOCK.search(content)
    if block is None:
        return None
    dates = [
        (int(year), _MONTHS[month.upper()], int(day))
        for year, month, day in _LEAPSECOND_DATE.findall(block.group(1))
        if month.upper() in _MONTHS
    ]
    return max(dates) if dates else None


def _select_latest_leapseconds(candidates: list[str]) -> str:
    """在候选 ``.tls`` 中选闰秒表覆盖最新的一份，排序键保证结果确定。"""

    def rank(path: str) -> tuple[bool, tuple[int, int, int], str]:
        date = _latest_leapsecond_date(path)
        return (date is not None, date or (0, 0, 0), path)

    return max(candidates, key=rank)


def _same_kernel_path(left: str, right: str) -> bool:
    """两个内核路径字符串是否指向同一文件（按规范化的绝对路径比较）。"""
    return os.path.normcase(os.path.abspath(left)) == os.path.normcase(os.path.abspath(right))


def _leapseconds_in_python_pool(spice, path: str) -> bool | None:
    """Python 池里是否仍有指向 ``path`` 的闰秒内核实例。

    与 :func:`_ephemeris_entries_in_pool` 的扫描方式相同，按实例计数语义判断：同一
    文件加载多次时卸载一次只抹掉一条，池里可能仍有该表。查询失败返回 None，
    调用方保持既有簿记并告警。
    """
    from spiceypy.utils.exceptions import SpiceyError

    try:
        total = spice.ktotal("ALL")
        for index in range(total):
            loaded = spice.kdata(index, "ALL", _KDATA_NAME_LEN, 16)[0]
            if _same_kernel_path(loaded, path):
                return True
    except SpiceyError:
        _logger.warning("查询 Python 内核池失败，保留闰秒加载簿记", exc_info=True)
        return None
    return False


_STALE_BINARY_HINT = (
    "e2m2e._integrators 编译输出（.pyd/.so）落后于源码："
    "Rust 函数 {fn_name!r} 缺少关键字参数 {missing}。"
    "请重建 Rust 扩展：make dev（debug）或 make dev-release（release）"
)


def _call_rust_or_compat_error(
    fn,
    /,
    *args,
    fn_name: str,
    required_kwargs: tuple[str, ...],
    **kwargs,
):
    """调用 Rust pyfunction，把编译输出过期导致的签名漂移转成写明处理办法的错误。

    ``.pyd``/``.so`` 落后于源码时，PyO3 在参数绑定阶段抛 ``TypeError`` （如
    ``got an unexpected keyword argument 'sxform_pairs'``），错误信息毫无指向、
    栈顶远离调用点。本函数先用 :func:`inspect.signature` 主动比对所需
    keyword-only 参数，缺失即抛带请重建提示的 :class:`RuntimeError`，无法
    内省（无 ``__text_signature__``）时改为在调用点捕获 ``TypeError``：按
    PyO3 漂移报错的固定措辞（"unexpected keyword argument"）和参数名匹配
    识别漂移，只把漂移型错误改抛为上述 RuntimeError，余者原样上抛，避免
    掩盖真实 bug（如 dt 参数类型错误）。

    与 :meth:`SPICEManager.enable_ephem_cache` 外层的 ``except ImportError``
    （覆盖扩展未编译或符号缺失）互补，共同覆盖扩展存在但过期
    这一会以裸 ``TypeError`` 抛出的情形。这是针对该情形的补充检查，不能代替
    ABI 版本校验。
    """
    # 主路径：签名内省预检。
    try:
        available = inspect.signature(fn).parameters
        missing = [k for k in required_kwargs if k not in available]
    except (ValueError, TypeError):
        # PyO3 未暴露 __text_signature__ 等情形：改由下方调用处的 TypeError 捕获处理。
        missing = []
    if missing:
        raise RuntimeError(_STALE_BINARY_HINT.format(fn_name=fn_name, missing=missing))

    try:
        return fn(*args, **kwargs)
    except TypeError as exc:
        # 内省不可用时在这里识别签名漂移：匹配 PyO3 漂移报错的固定措辞
        # "unexpected keyword argument"，避免把合法类型错误（如 dt 参数类型
        # 不对时得到的 "must be real number, not str"）误判为编译输出过期。
        msg = str(exc)
        if "unexpected keyword argument" in msg and any(name in msg for name in required_kwargs):
            raise RuntimeError(
                _STALE_BINARY_HINT.format(fn_name=fn_name, missing=list(required_kwargs))
            ) from exc
        raise  # 与漂移无关的 TypeError：原样上抛，不掩盖


class SPICEManager(KernelQueryMixin, EphemerisProvider):
    """Wrapper around the NASA SPICE toolkit
    (ephemeris queries, time conversion, kernel management).

    SPICE 内核管理器：SPICE 星历数据提供者实现。

    统一管理内核加载与天体状态查询：自动加载闰秒内核、提供星历查询接口
    （位置/状态）、UTC 与 ET 之间的时间换算，以及天体引力参数查询。

    使用流程::

        mgr = SPICEManager()
        kernel = mgr.find_ephemeris_kernel("/path/to/kernels")
        mgr.load_kernel(kernel)
        et = mgr.utc_to_et("2025-06-21T11:00:00")
        state = mgr.get_body_state("MOON", et, "J2000", "EARTH")
        mgr.unload_kernel(kernel)

    Attributes:
        _leapseconds_python_loaded: Python spiceypy 池是否已加载闰秒内核。
        _leapseconds_native_loaded: Rust 时间池是否已加载闰秒内核。两池分别
            簿记，一侧成功、另一侧为空时不会被误判为已整体就绪。
        _leapseconds_native_instances: Rust 侧当前闰秒内核的实例数。Rust 池
            在尚有实例时保留该表，只在计数归零时复位 ``_leapseconds_native_loaded``。
        _leapseconds_path: 已加载闰秒内核的路径，只缺一侧时复用同一份表，
            保证两池的闰秒表一致。
    """

    _leapseconds_python_loaded: bool = False
    _leapseconds_native_loaded: bool = False
    _leapseconds_native_instances: int = 0
    _leapseconds_path: str | None = None
    _leapseconds_lock = threading.Lock()
    _bodies_registered: bool = False

    #: 已加载的星历内核 (绝对路径, datum)，按加载顺序。末项 datum 即当前 GM 基准。
    #: 类级共享。CSPICE 内核池是进程级全局的（ADR 0048），任一实例的
    #: load/unload 都会改变“重叠覆盖段取后加载者”规则下实际生效的内核，故簿记必须与池同域。
    #: 实例级簿记会在同进程另一 manager 加载内核时静默错配（de440s 位置 + DE421 GM）。
    #: 按绝对路径去重（同一文件重复加载只留一条）。改列表一律持 ``_bookkeeping_lock``。
    _loaded_ephemeris: list[tuple[str, str]] = []
    _bookkeeping_lock = threading.Lock()

    def __init__(self) -> None:
        """初始化 SPICE 管理器。"""
        # 预插值星历缓存（enable_ephem_cache 后生效，get_body_position/state
        # 优先走 cache，避免逐步跨 Python 与 C 的边界查 SPICE）。见 ephem_cache.py。
        self._ephem_cache: EphemCache | None = None
        # 已经改用过并告警过的 (body, 请求 datum, 实际 datum) 组合：每组合一次。
        # 实例级（非模块全局），避免跨测试/跨 manager 的状态耦合。
        self._gm_fallback_warned: set[tuple[str, str, str]] = set()
        # 本实例已就“按 DE440 近似”或“未收录”告警过的星历内核名。
        self._kernel_datum_warned: set[str] = set()

    def _ensure_leapseconds(self, search_dir: str | None = None):
        """确保闰秒内核已加载到实际启用的内核池（线程安全）。

        Python spiceypy 池与 Rust 时间池分别簿记：Rust 桥不可用时只加载
        Python 池，之后桥恢复可用，或调用方卸载了闰秒内核，下一次调用都会
        把缺的一侧补齐，而不是被进程级一次标志短路。

        Args:
            search_dir: 额外的搜索目录（如被加载内核的同级目录），优先级
                高于 ``_LEAPSECOND_SEARCH_PATHS``。传 None 或空串时仅搜索
                默认路径。找不到时发告警但不 raise（保留用户自行 furnsh 的
                可能），两个标志保持原值以便后续重试。
        """
        # 由 Rust 实现的批量 ET 到 UTC 换算（frame_convert.batch_et_to_utc_py）在
        # Rust 侧的时间池查闰秒表（ADR 0056，不跨 cspice FFI），与 Python 池
        # 不共享（见 load_kernel 注释）。缺 LSK 报 MISSINGTIMEINFO，两侧都要补。
        from e2m2e.spice_ext import spice_furnsh

        native_ready = spice_furnsh is None or SPICEManager._leapseconds_native_loaded
        if SPICEManager._leapseconds_python_loaded and native_ready:
            return
        with SPICEManager._leapseconds_lock:
            native_ready = spice_furnsh is None or SPICEManager._leapseconds_native_loaded
            if SPICEManager._leapseconds_python_loaded and native_ready:
                return
            need_python = not SPICEManager._leapseconds_python_loaded
            need_native = spice_furnsh is not None and not SPICEManager._leapseconds_native_loaded
            # 已有池加载过的表优先复用，避免只缺一侧时换用另一份 LSK 造成
            # 两池的闰秒表不一致。记录的文件已不可用时重新搜索，并把新表补进两池。
            tracked = SPICEManager._leapseconds_path
            path = tracked if tracked is not None and os.path.isfile(tracked) else None
            if path is None:
                # search_dir 优先级最高，置列表首位。空串改用默认搜索路径。
                search_paths = (
                    [search_dir, *_LEAPSECOND_SEARCH_PATHS]
                    if search_dir
                    else _LEAPSECOND_SEARCH_PATHS
                )
                path = _find_leapseconds_kernel(search_paths)
                if path is not None and tracked is not None:
                    # 旧表文件已不可用：新表同时补进两池，旧实例因表不同不再计入。
                    need_python = True
                    need_native = spice_furnsh is not None
                    SPICEManager._leapseconds_native_instances = 0
            if path:
                if need_python:
                    get_spiceypy().furnsh(path)
                    SPICEManager._leapseconds_python_loaded = True
                    SPICEManager._leapseconds_path = path
                if need_native:
                    spice_furnsh(path)
                    SPICEManager._leapseconds_native_loaded = True
                    SPICEManager._leapseconds_native_instances += 1
                    SPICEManager._leapseconds_path = path
            else:
                _logger.warning(
                    "未找到闰秒内核（.tls）：UTC 与 ET 的相互换算将失败"
                    "（SPICE NOLEAPSECONDS）。请设置 SPICE_KERNEL_DIR 环境变量，"
                    "或将 naif0012.tls 放入内核目录。"
                )

    def _warn_approximated_kernel(self, name: str | None, datum: str) -> None:
        """对“GM 按其它基准近似”的内核按内核名告警一次（落实 ADR 0048 的约定）。"""
        if name is None or name not in _APPROXIMATED_KERNELS:
            return
        if name in self._kernel_datum_warned:
            return
        self._kernel_datum_warned.add(name)
        _logger.warning(
            "星历内核 %s.bsp 无自有权威 GM 表，GM 按 %s 基准近似：位置取该内核、"
            "GM 取 %s，二者非同代。需按该内核的基准复算时请先补齐权威 GM 与白名单"
            "（见 ADR 0048）。",
            name,
            datum,
            datum,
        )

    def _warn_unregistered_kernel(self, name: str) -> None:
        """对匹配 DE 命名但未收录的内核告警一次：不改变当前 GM 基准。"""
        if name in self._kernel_datum_warned:
            return
        self._kernel_datum_warned.add(name)
        _logger.warning(
            "星历内核 %s.bsp 未收录于 GM 基准白名单：不改变当前 GM 基准（停留 %s），"
            "位置取该内核，但 GM 基准可能与该内核非同代。需按该内核的基准复算时请补白名单与"
            "权威 GM（见 ADR 0048）。",
            name,
            self.ephemeris_datum,
        )

    def load_kernel(self, path: str) -> None:
        """加载一个 SPICE 内核文件（.bsp / .bpc / .tf 等）。

        加载前会自动确保闰秒内核已就绪。星历（SPK）内核加载后即成为当前
        GM 基准（:attr:`ephemeris_datum`），配对规则见 registry 模块的
        ``_KERNEL_DATUM_BY_SPK``。

        装卸按实例计数：同一路径重复加载时，Python 池与 Rust 后端各多一条
        （与 CSPICE ``unload`` 抹掉最近一次 ``furnsh`` 的语义一致），
        :meth:`unload_kernel` 一次只撤销一条，最后一次卸载才让两侧都查不到
        该内核。重复加载会把该内核在池内与 GM 簿记中都移到末位，与 SPICE
        后加载者生效的优先级规则一致。

        并发约定：Python ``furnsh``（spiceypy）、Rust ``furnsh``（spice_ext）
        与 ``_loaded_ephemeris`` 更新在同一个 ``_bookkeeping_lock`` 临界区
        内，故簿记顺序与内核池的实际生效顺序一致。并发加载不同内核时，簿记
        末位不会晚于池里实际生效的末位，否则会出现“位置按新内核、GM 按旧簿记”
        的静默错配。本锁只界定这三步的相对顺序，既不串行化 CSPICE 池的其它
        操作，也不承担池内部状态的线程安全（池是进程级全局的，见 ADR 0048）。

        失败回滚：Python ``furnsh`` 成功后若 Rust ``furnsh`` 抛错，则撤销
        Python 侧（``unload``）且不登记簿记，然后按原异常上抛（不换异常类型）。
        撤销本身失败时只告警，仍上抛原异常。

        Raises:
            FileNotFoundError: 当指定路径的文件不存在时。
            Exception: ``furnsh`` 失败时按原异常上抛（先撤销已生效的一侧，
                撤销失败只告警，不掩盖原异常）。
        """
        if not os.path.exists(path):
            raise FileNotFoundError(f"Kernel file not found: {path}")
        # 把被加载内核的同级目录纳入闰秒搜索（最高优先级），覆盖已安装发行版或
        # 非仓库目录下用户把 naif0012.tls 与 .bsp 放一起的常见用法。
        self._ensure_leapseconds(search_dir=os.path.dirname(path))
        # 首次加载时在本（Python spiceypy）实例注册行星名到质心/本体 ID 的别名
        # （类级一次性标志，对称于 Rust 侧 furnsh 时 register_bodies 的 Once）。
        # boddef 对同一 (name, id) 幂等，重复调用无害。
        if not SPICEManager._bodies_registered:
            for name, naif_id in _BODY_ID_ALIASES:
                get_spiceypy().boddef(name, naif_id)
            SPICEManager._bodies_registered = True
        # 查询由 Rust 实现时走纯 Rust 后端（native 星历、帧与时间池，ADR 0051、
        # ADR 0056），与 Python 的 spiceypy 池互不共享。Rust 侧另有一份 cspice
        # 池只用于内核注册与校验。扩展可用时双 furnsh，让由 Rust 实现的力
        # （ThirdBody/Indirect/...）也能查到。桥接经共享内核叶 spice_ext 直达
        # Rust 扩展（ADR 0039）。两侧都按实例计数，重复加载各多一条。
        from e2m2e.spice_ext import spice_furnsh

        # 纯计算放在锁外。下面的临界区只包含“双 furnsh + 簿记”三步。
        kernel_name = _spk_kernel_name(path)
        datum = _datum_for_kernel(path)
        abspath = os.path.abspath(path)
        # 星历内核簿记与两侧 furnsh 同临界区：簿记末位必须等于池里实际生效的
        # 末位，否则并发加载不同内核会出现位置/ GM 基准错配（ADR 0048）。
        # 列表类级共享（与进程级 CSPICE 池同域），就地改类列表，避免实例属性遮蔽类列表。
        with SPICEManager._bookkeeping_lock:
            get_spiceypy().furnsh(path)
            if spice_furnsh is not None:
                try:
                    spice_furnsh(path)
                except Exception:
                    # Rust 侧失败时 Python 侧已 furnsh：两池将不一致，故撤销
                    # Python 侧再上抛原异常，且不登记簿记（该内核并未在池中生效）。
                    # CSPICE 对同一文件按实例计数（实测：重复 furnsh 后 ktotal 增一，
                    # unload 移除最后一条），故这次 unload 恰为本次 furnsh 的逆操作：
                    # 重载路径下此前已加载的实例（及其优先级次序）原样保留。
                    try:
                        get_spiceypy().unload(path)
                    except Exception:
                        _logger.warning(
                            "内核 %s 的 Python 侧回滚失败：Rust 池未加载而 Python 池已加载，"
                            "两池可能不一致（簿记未登记）。",
                            path,
                            exc_info=True,
                        )
                    raise
                # 显式加载的若是当前闰秒内核，Rust 池多一条实例，簿记供
                # unload_kernel 判断“池内是否仍有该表”时使用。
                tracked = SPICEManager._leapseconds_path
                if tracked is not None and _same_kernel_path(tracked, path):
                    with SPICEManager._leapseconds_lock:
                        SPICEManager._leapseconds_native_instances += 1
            if datum is not None:
                loaded = SPICEManager._loaded_ephemeris
                loaded[:] = [entry for entry in loaded if entry[0] != abspath]
                loaded.append((abspath, datum))
        # 告警读 ephemeris_datum（同一把非可重入锁），必须在临界区之外。
        if datum is None:
            if kernel_name is not None:
                self._warn_unregistered_kernel(kernel_name)
        else:
            self._warn_approximated_kernel(kernel_name, datum)

    def unload_kernel(self, path: str) -> None:
        """卸载一个已加载的 SPICE 内核文件，释放相关资源。

        按实例计数卸载，与 :meth:`load_kernel` 对称：同一路径加载几次就要卸载
        几次，卸载一次只撤销一条，最后一次卸载才让两侧都查不到该内核。卸载
        星历内核后当前 GM 基准按池内实际生效的末位内核取值：该内核仍有实例时
        取它剩余实例的位置（可能前移到更早那条实例，交错重载时即落到其它内核
        之后），实例清零后回落到仍加载的最后一个星历内核，无星历内核时回到
        默认 DE440。

        并发约定：与 :meth:`load_kernel` 对称。Python ``unload``、
        Rust ``unload`` 与簿记条目移除在同一个 ``_bookkeeping_lock``
        临界区内，故簿记顺序与池的生效顺序一致。本锁不串行化也不承担 CSPICE
        池内部状态的线程安全（ADR 0048）。

        闰秒内核：卸载的若是当前簿记的闰秒内核，按两池实际状态更新簿记，
        池内已无该表时复位标志，下一次 :meth:`load_kernel` 会重新补上，不让
        进程停留在只有 Python 池有表、Rust 时间池为空的状态。同表仍有其它
        实例时保持标志，避免每轮装卸净增一条永不释放的实例。

        失败回滚：Python ``unload`` 成功后若 Rust ``unload`` 抛错，则用
        Python ``furnsh`` 把 Python 侧恢复（成员回到两池）、把该内核的簿记条目
        移到末位（恢复即重新加载，Python 池内它重新成为“后加载者”），然后按
        原异常上抛。恢复失败只告警，仍上抛原异常。Rust 池因 unload 失败保持原
        次序，两池次序此时无法兼顾，以 Python 池与簿记一致为准（ADR 0048
        Revision (c)）。

        Raises:
            Exception: ``unload`` 失败时按原异常上抛（先恢复已生效的一侧，
                恢复失败只告警，不掩盖原异常）。
        """
        # Rust 侧只卸载确经 spice_furnsh 加载过的文件，未加载时静默跳过
        # （保持重复 unload 幂等）。
        from e2m2e.spice_ext import spice_unload

        abspath = os.path.abspath(path)
        datum = _datum_for_kernel(path)
        with SPICEManager._bookkeeping_lock:
            get_spiceypy().unload(path)
            if spice_unload is not None:
                try:
                    spice_unload(path)
                except Exception:
                    # Rust 侧失败时 Python 侧已 unload：恢复 Python 侧（成员回到两池），
                    # 内核仍在池中，故簿记条目保留，原异常上抛。
                    try:
                        get_spiceypy().furnsh(path)
                    except Exception:
                        _logger.warning(
                            "内核 %s 的 Python 侧恢复失败：Rust 池仍加载而 Python 池已卸载，"
                            "两池可能不一致（簿记保留）。",
                            path,
                            exc_info=True,
                        )
                    else:
                        # 恢复即“重新加载”：Python 池里该内核回到末位（重叠段后加载者
                        # 生效），故把簿记条目也移到末位，使 GM 基准跟随 Python 池实际
                        # 生效的末位。Rust 池因 unload 失败保持原次序，两池次序此时本就
                        # 无法兼顾，以 Python 池与簿记一致为准（ADR 0048 Revision (c)）。
                        if datum is not None:
                            loaded = SPICEManager._loaded_ephemeris
                            if any(entry[0] == abspath for entry in loaded):
                                loaded[:] = [entry for entry in loaded if entry[0] != abspath]
                                loaded.append((abspath, datum))
                    raise
            # 按池的实际状态重建星历簿记：卸载一次只去掉一条实例，同一内核
            # 重复加载后仍生效，且它的生效位置可能前移到更早的那条实例，
            # GM 基准必须随池的实际状态取值（ADR 0048 决策 1）。重建不另立计数器，
            # 调用方绕过 manager 直接 furnsh 也不会让簿记与池不一致。
            entries = _ephemeris_entries_in_pool(get_spiceypy())
            if entries is not None:
                SPICEManager._loaded_ephemeris[:] = entries
            # 闰秒内核：装卸按实例计数，一次卸载可能只抹掉一条。Python 侧按
            # 池内实际条目判断，Rust 侧按剩余实例数判断，只有该表确实不在池内
            # 时才复位标志。下一次 load_kernel 会补齐缺的一侧。
            tracked = SPICEManager._leapseconds_path
            if tracked is not None and _same_kernel_path(tracked, path):
                with SPICEManager._leapseconds_lock:
                    python_left = _leapseconds_in_python_pool(get_spiceypy(), tracked)
                    if python_left is not None:
                        SPICEManager._leapseconds_python_loaded = python_left
                    if spice_unload is not None:
                        SPICEManager._leapseconds_native_instances = max(
                            0, SPICEManager._leapseconds_native_instances - 1
                        )
                        if SPICEManager._leapseconds_native_instances == 0:
                            SPICEManager._leapseconds_native_loaded = False
                    if (
                        not SPICEManager._leapseconds_python_loaded
                        and not SPICEManager._leapseconds_native_loaded
                    ):
                        SPICEManager._leapseconds_path = None

    @property
    def ephemeris_datum(self) -> str:
        """当前 GM 基准：最后一个已加载星历内核的 datum，无则 DE440（ADR 0048）。

        簿记由类共享（ADR 0048）：CSPICE 内核池进程级全局，任一实例加载/卸载
        的星历内核都改变“重叠覆盖段取后加载者”规则下实际生效的内核，故这里读的是进程内
        真实生效的末位内核，位置与 GM 自然取自同一基准，不需调用方手工配对。
        """
        with SPICEManager._bookkeeping_lock:
            entries = SPICEManager._loaded_ephemeris
            if entries:
                return entries[-1][1]
            return _DEFAULT_EPHEMERIS_DATUM

    def enable_ephem_cache(
        self,
        bodies: list[str],
        et_start: float,
        et_end: float,
        *,
        dt: float = 3600.0,
        frame: str = "J2000",
        observer: str = "EARTH",
        frame_pairs: list[tuple[str, str]] | None = None,
        sxform_pairs: list[tuple[str, str]] | None = None,
    ) -> None:
        """构建并启用预插值星历缓存（Python 层 + Rust 积分层）。

        Python 侧 ``EphemCache`` 拦 ``get_body_position/state``。Rust 侧
        （``_integrators.enable_ephem_cache``）给 ``compiled_stm``/多重打靶
        积分内循环的三次样条查表。两套缓存独立构建但同源（同网格采样），
        保证 Rust 积分不逐次调 cspice（消除 DAFFRNOTFOUND 与每步 FFI 开销）。

        反向传播约定：反向段（``direction="backward"`` 预报、递减 t_patch 的
        多重/分段打靶）要求缓存窗口 ``[et_start, et_end]`` 覆盖反向段到达的最早
        时刻。Rust 积分内循环的窗口外查询是确定性硬失败
        （``CacheMissError::OutOfRange``，信封短码 ``EPHEM_CACHE_MISS``，见
        ``e2m2e-spice`` ``ephem_cache.rs``），不静默外推。Python 层
        ``get_body_state/position`` 在缓存未覆盖时改用直接 SPICE 查询，成败
        取决于内核覆盖。

        Args:
            bodies: 需缓存的天体名列表（EARTH/MOON/SUN/行星）。
            et_start/et_end: 缓存覆盖的 ET 秒范围，调用方负责让窗口覆盖全部
                查询时刻（含反向段）。
            dt: 预采样网格步长（秒），默认 3600。
            frame: Python 层缓存采样坐标系（J2000）。
            observer: Python 层缓存采样的传播原点（EARTH）。
            frame_pairs: Rust 层帧旋转对（(from, to)）。GravityField 需
                由 body-fixed 到 J2000 的变换（如 ("ITRF93","J2000")、
                ("MOON_PA","J2000")）。缺省注册 (frame, "J2000")。
            sxform_pairs: Rust 层 6×6 状态变换对（(from, to)）。Lense-Thirring
                需由 body-fixed 到 J2000 的变换（如 ("ITRF93","J2000")）。可为空列表。
        """
        from .ephem_cache import build_ephem_cache

        self._ephem_cache = build_ephem_cache(
            self,
            bodies,
            et_start,
            et_end,
            dt=dt,
            frame=frame,
            observer=observer,
        )
        # 同步启用 Rust 侧缓存。Rust 力模型（compiled.rs）查天体状态时相对两个
        # 天体：第三体/间接项用传播原点（EARTH），GravityField 用
        # SSB（需把原点也换算到 SSB 平移）。故每个 body 同时注册
        # (body, observer) 与 (body, "SOLAR SYSTEM BARYCENTER")。帧对注册
        # 传入的 frame_pairs（缺省 (frame, "J2000")）。
        #
        # 关键：缓存键是精确字符串（ephem_cache.rs L233），而第三体力的
        # to_rust_spec 把天体转成 NAIF-ID 字符串（如 "MOON" 转为 "301"）。故每个
        # body 同时注册名字与 NAIF-ID 两种键，保证 ThirdBody 查询（用 ID）
        # 与 GravityField 查询（用名字）都命中。Rust 采样同样走 cspice，
        # 之后积分查表。
        from e2m2e.spice_ext import enable_ephem_cache as _rust_enable
        from e2m2e.spice_ext import require_rust_extension

        require_rust_extension("enable_ephem_cache")
        # 把天体名转成 NAIF-ID 字符串。与 third_body_gravity.py 的 _name_or_id
        # 一样只对 SPICE 未注册的名字改用名字，区别是这里统一转大写。
        id_keys = _naif_keys(bodies)

        frame_pairs = frame_pairs or [(frame, "J2000")]
        sxform_pairs = sxform_pairs or []
        _call_rust_or_compat_error(
            _rust_enable,
            [
                (k, observer.upper())
                for b, kid in zip(bodies, id_keys, strict=True)
                for k in (b.upper(), kid)
            ]
            + [
                (k, "SOLAR SYSTEM BARYCENTER")
                for b, kid in zip(bodies, id_keys, strict=True)
                if b.upper() != "SOLAR SYSTEM BARYCENTER"
                for k in (b.upper(), kid)
            ],
            frame_pairs,
            et_start,
            et_end,
            fn_name="enable_ephem_cache",
            required_kwargs=("dt", "sxform_pairs"),
            dt=dt,
            sxform_pairs=sxform_pairs,
        )

    def disable_ephem_cache(self) -> None:
        """关闭预插值星历缓存（Python 层 + Rust 层），改用逐步 SPICE 查询。"""
        self._ephem_cache = None
        from e2m2e.spice_ext import disable_ephem_cache as _rust_disable
        from e2m2e.spice_ext import require_rust_extension

        require_rust_extension("disable_ephem_cache")
        _rust_disable()

    @classmethod
    def datum_kernel_names(cls, datum: str) -> tuple[str, ...]:
        """GM 基准的星历内核候选名。未知基准返回空元组（ADR 0048 单一来源）。"""
        return _DATUM_KERNEL_PREFERENCE.get(datum.upper(), ())

    def find_ephemeris_kernel(self, search_dir: str, preferred: str | None = None) -> str:
        """在指定目录中按优先级搜索星历内核文件（.bsp）。

        默认优先级：de440.bsp > de440s.bsp > de435.bsp > de438.bsp。
        ``preferred`` 指定 GM 基准（如 ``"DE421"``）时，该基准的候选内核
        （同一 datum 的多个内核等价）置于候选首位。显式请求的内核全部缺失时
        直接报错，不静默降级到其它 DE 系列，因为降级会让“请求 DE421 基准”变成
        “悄悄用 DE440 基准”，比失败更糟。

        Raises:
            FileNotFoundError: 目录不存在、显式 preferred 的内核全缺失，或其中无匹配的内核文件。
        """
        if not os.path.isdir(search_dir):
            raise FileNotFoundError(
                f"Ephemeris kernel search directory does not exist: {search_dir}"
            )
        candidates = list(_EPHEMERIS_KERNEL_PRIORITY)
        if preferred is not None:
            names = self.datum_kernel_names(preferred)
            if not names:
                raise ValueError(f"未知的星历基准（无偏好内核）: {preferred}")
            present = [name for name in names if os.path.isfile(os.path.join(search_dir, name))]
            if not present:
                wanted = " 或 ".join(names)
                raise FileNotFoundError(
                    f"请求 {preferred.upper()} 基准但内核全缺失（{wanted}）：{search_dir}"
                    "（内核随仓库 git-lfs 入库，缺失时跑 make kernels 从 kernels/v2 包获取）"
                )
            # 该基准的全部可用内核置于候选首位（声明顺序即偏好顺序）。
            candidates = present + candidates
        for candidate in candidates:
            path = os.path.join(search_dir, candidate)
            if os.path.isfile(path):
                return os.path.abspath(path)
        raise FileNotFoundError(f"No ephemeris kernel found in {search_dir}")
