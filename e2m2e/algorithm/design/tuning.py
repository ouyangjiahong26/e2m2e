"""星历修正的实验调参常量。

收敛容差、速度加权、每圈节点数、打靶节点采样策略与固定时间打靶族
集合。取值依据与实测记录见各常量的注释块。策略性默认值（默认摄动
开关、内核清单）留在 ``design_orbit.py``。
"""

from __future__ import annotations

#: 星历修正的默认收敛容差（km，6 维状态 max 范数：位置 km + 速度 km/s）。
#:
#: 取 2e-2（20 m）。地月尺度（特征长度 3.84e5 km）下 10 m 已属高精度，
#: 1 km 也可以接受。更紧的容差超出星历模型与 CR3BP 初猜的物理可收敛底线
#: （紧凑近月 dro 因月球引力梯度强，底线约 ~5.7e-5 km），会导致求解器
#: 停在 ~1.2e-2 km，始终报不收敛。容差 2e-2 给求解器留裕度
#: （实测单圈收敛残差 1.7e-2、3 圈段 1.5e-2，均 < 2e-2 明确收敛），
#: 迭代数大减，保形不受影响。
CORRECTION_TOL_KM = 2e-2

#: 星历修正的速度连续目标（km/s）。取 0.01 m/s，打靶节点 速度跳变小于此值即
#: 视为光滑轨道（非需脉冲拼接的断弧）。依据：dro 等中性稳定轨道，速度连续的修正解
#: 才落在拟周期轨道上，自由外推才有界（实测 amp=60000 dro 坏历元，速度残差
#: 从 ~25 m/s 压到 <0.01 m/s 后，30 天传播从发散 200000 km 收敛到有界 ~80000 km）。
VELOCITY_TOL_KMS = 1e-5

#: 多重打靶速度残差加权 = 位置容差 / 速度容差。Rust 打靶残差向量把位置（km）与
#: 速度（km/s）混在一起取 ||F||^2，地月空间下位置项（几百 km）单边主导，速度项被
#: 忽略，求解器停在位置连续而速度跳变数十 m/s 的局部极小。乘以 vel_weight 后
#: 两者在容差尺度可比，LM 才真正压低速度跳变（见 Rust ``build_residual`` 注释）。
CORRECTION_VEL_WEIGHT = CORRECTION_TOL_KM / VELOCITY_TOL_KMS

#: 每圈 patch 节点数（均匀采样的基准值，direct_prograde_orbit/Halo/nrho 按族覆盖）
_POINTS_PER_REV = 8

#: direct_prograde_orbit 的每圈 patch 节点数。该族属不稳定族，
#: segmented 修正要求弧段足够
#: 短：默认振幅 20000 km 的主族单圈成员周期约 3.33 天，64 个等时间节点
#: 把自由传播弧压到约 1.25 小时。节点数沿用不稳定族的细网格取值，下调
#: 须重做星历修正收敛实测。
_DPO_POINTS_PER_REV = 64

#: direct_prograde_orbit 轨道设计的默认圈数与上限圈数（#841）。segmented 修正把所有节点
#: 都作为自由变量组装正规方程，单次迭代代价随节点数立方增长。主族单圈
#: 成员的周期随振幅从约 1.8 小时（1737 km）变到约 8 天（27500 km），
#: 固定时长换算出的圈数相差两个量级，默认时长因此按圈数折算而不是取
#: 一年。实测 20000 km 振幅（周期 3.33 天）下两圈单段拼接 23 秒收敛，
#: 四圈四十分钟仍未达容差。一年 duration 对应 110 圈、7040 个节点，
#: 实测一小时未完成。超过上限的请求在参数层确定性拒绝，不进入打靶。
_DPO_DEFAULT_REVS = 2
_DPO_MAX_REVS = 2

#: 打靶节点采样策略（按轨道族覆盖，不暴露到请求模型）：
#: - uniform：等时间（nrho 与其余族的默认值）
#: - perilune_clustered：近月点加密（Halo 长弧实测更稳）
#: - drop_near_perilune：删近月点附近节点（工具函数，供对照，不作默认值：
#:   phase=0.5 约 1 个月弧加 3 圈/段的合并层容易停滞，不固定历元时会出现前缀空洞）
_PATCH_SAMPLING_UNIFORM = "uniform"
_PATCH_SAMPLING_PERILUNE_CLUSTERED = "perilune_clustered"
_PATCH_SAMPLING_DROP_NEAR_PERILUNE = "drop_near_perilune"

#: 星历修正用固定时间打靶（var_time=False）的轨道族：halo、nrho、
#: direct_prograde_orbit 与 lyapunov（不稳定，
#: 分段打靶全程固定时刻，与杨洪伟 2015 相同）、拟周期/无周期闭合族
#: （Lissajous / 三角平动点 L4/L5）与 Axial。
#:
#: 拟周期族用固定时间的机理：CR3BP 初猜无周期闭合（Lissajous
#: 面内/面外频率不可约。L4/L5 短/长周期模态耦合），自由时间模式下时间
#: 自由度与沿流状态自由度近似线性相关（时间平移 delta t approx 沿轨道移动 delta t·f），
#: 雅可比列病态，LM 退化为线性收敛，停在 0.5–174 km（实测 L2/L4/L5 迭代到
#: 80 次上限不收敛）。固定时间下节点时刻保持 CR3BP 名义周期均匀采样，
#: 位置/速度修正直接吸收星历偏差，Gauss-Newton 二次收敛（实测 4–6 迭代，
#: 秒级到几十秒）。
#:
#: Axial 同属此病态：它从 Lyapunov 族 1:1 共振分岔（Gómez Type B）产生，
#: 分岔邻域面内周期 = 面外周期，时间平移与面外相位平移近似简并，自由
#: 时间打靶雅可比列病态，实测 L2/L1 默认参数下 LM 停滞
#: （STAGNATION_DETECTED，15/17 次迭代后位置残差停在 1.5e-01 / 1.1e+01 km）。
#: 固定时间后两种修正方法均在约 10 s 内收敛到容差内。
#:
#: resonant_orbit（共振轨道）同属此病态：近圆轨道时间平移 approx 沿轨相位旋转，自由
#: 时间打靶雅可比近似简并，实测 3:1 resonant_orbit 在 var_time 打靶下 10 次迭代后
#: 停滞在位置残差 4.0 km（STAGNATED，554 s）。固定时间 5 次迭代收敛到
#: 2.7e-4 km（18 s）。
#: Lyapunov 平面轨道同属此病态：面内周期轨道时间平移与沿轨相位旋转简并，
#: 自由时间打靶雅可比病态，固定时间打靶收敛稳健。
#: Vertical 同属此病态：低振幅端面内与面外周期几乎重合，时间平移与面外
#: 相位平移近似简并，按 Axial 同构的固定 vz0 修正与星历修正一律用固定
#: 时间打靶。
#: 周期倍化族 figure_eight 与 ring 同属此病态：成员为不稳定周期轨道，自由
#: 时间打靶在 80 次上限内不收敛，固定时间下实测 5 到 14 次迭代收敛。
_FIXED_TIME_ORBIT_TYPES = frozenset(
    {
        "halo",
        "nrho",
        "direct_prograde_orbit",
        "lyapunov",
        "lissajous",
        "l4",
        "l5",
        "axial",
        "vertical",
        "resonant_orbit",
        "figure_eight",
        "ring",
    }
)

#: two_level 多重打靶的默认最大迭代数，用于未按族覆盖的轨道族。
TWO_LEVEL_MAX_ITER = 80

#: 按族覆盖的 two_level 最大迭代数。Halo/nrho 等不稳定族由请求校验层
#: 固定为 segmented 修正，不进入 two_level 路径，无需在此覆盖。dro 在
#: 200000 km、默认一年 duration 下实测 109 次收敛（位置残差 1.795e-2 km），
#: 80 次上限把慢收敛尾部截断，误报不收敛。150000 km 只需 53 次，
#: 300000/400000 km 在停滞判据处提前停止，不受上限影响。留出约 40%
#: 余量取 150。
TWO_LEVEL_MAX_ITER_BY_ORBIT_TYPE = {"dro": 150}

#: dro 星历有界性告警阈值：整段外推中月距最大值超过设计振幅的倍数。
#: 星历修正残差只约束修正弧段，不约束修正后首状态的长期行为。实测
#: 150000 km 默认设计一年外推后地心距 1.644e7 km，而修正残差仍在容差内。
#: 200000 km 在 109 次迭代后一年月距保持在 313100 km 以内。3 倍给正常
#: dro 的远月点留出余量，只拦明显逃逸。
DRO_EPHEMERIS_ESCAPE_FACTOR = 3.0
