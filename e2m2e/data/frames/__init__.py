"""时空参考系数据：EOP、闰秒表与 GMAT 夹具。

只留数据（EOP 文件、闰秒表、GMAT 夹具）。转换算法在
``algorithm/coordinate/`` （强化现有 Axes/Origin/CoordinateSystem 抽象，不新增
Frame 抽象，见 ADR 0015）。

- ``eop.py``：EOP 文件解析（源 ``core/coordinate/gmat_eop.py``）。
- ``leap_seconds.py``：闰秒表（源 ``core/coordinate/gmat_eop.py`` 闰秒部分）。
"""

from .eop import ARCSEC_TO_RAD, JD_MJD_OFFSET, CoordinateDataError, EopFile, EopRecord, EopSample
from .gmat_fixture import committed_gmat_fixture_dir, gmat_data_dir, gmat_fixture_path
from .leap_seconds import SECONDS_PER_DAY, LeapSecondRecord, TaiUtcTable

__all__ = [
    "ARCSEC_TO_RAD",
    "JD_MJD_OFFSET",
    "CoordinateDataError",
    "committed_gmat_fixture_dir",
    "gmat_data_dir",
    "gmat_fixture_path",
    "EopFile",
    "EopRecord",
    "EopSample",
    "SECONDS_PER_DAY",
    "LeapSecondRecord",
    "TaiUtcTable",
]
