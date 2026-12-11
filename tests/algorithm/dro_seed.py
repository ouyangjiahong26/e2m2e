"""标准 DRO 种子：整个测试套件的单一来源。

x0=0.79188556619742 处修正收敛的周期轨道真值，配套面内速度与周期初猜。
design 工作项的种子登记表与各目录的夹具都从这里取，不再各自复制字面量。

这三个值与包内 ``e2m2e.data.templates.seed`` 的 ``_DRO_SEED_X0``、
``_DRO_SEED_VY0``、``_DRO_SEED_PERIOD`` 相同。包内那份由
``tests/data/templates/test_templates.py`` 固定 x0。这里保留测试侧独立
的一份，包内种子改动时测试不会静默跟随。
"""

from __future__ import annotations

DRO_X0 = 0.79188556619742
DRO_VY0 = 0.536819842572739
DRO_PERIOD = 3.472535773770595
