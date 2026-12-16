# 研究级能力

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。通用不变环面、邻域相对运动与编队、轨道分类的完整研究级能力保留在算法层，只能经 `e2m2e.algorithm` 进程内 import。调用方自备种子轨道，并自己判断收敛与残差。拟 DRO 的单条设计与单分支延拓已通过 `design_orbit` 的 `quasi_dro_design` 与 `quasi_dro_continuation` 任务暴露。面向常规任务的名义轨道加相对位置节点设计已经通过 `design_orbit` 的 `relative_motion_design` 任务暴露，算法层继续保留更细的传播、编队、调相、安全分析与 CRLB。

## 前置

- `make dev` 或 `make dev-release` 完成。
- 种子：不变环面与编队要一条已收敛的周期轨道，分类要一条轨迹加周期。
- 本文档中的研究级入口与拟 DRO 任务属于纯 CR3BP 计算，经进程内调用，不走 worker 子进程。使用前须完成 `make dev`。

## 不变环面

```python
from e2m2e.algorithm.dynamics import CR3BPDynamics
from e2m2e.algorithm.family import design_dro
from e2m2e.algorithm.family.orbits.walk import earth_moon_system
from e2m2e.algorithm.torus import (
    conjugacy_residual,
    construct_invariant_torus,
    continue_invariant_torus,
    invariance_residual,
    torus_long_time_distance,
)

dynamics = CR3BPDynamics(earth_moon_system())
orbit = design_dro(90800.0, dynamics=dynamics)

torus = construct_invariant_torus(orbit, 1e-4, n_points=17, dynamics=dynamics)
print(torus.status.name, torus.newton_iterations, torus.rotation_number)
print(torus.second_period_days, torus.amplitude)

print(invariance_residual(torus.curve_states, torus.rotation_number, torus.strobe_period, dynamics))
print(conjugacy_residual(torus.curve_states, torus.rotation_number, torus.strobe_period, dynamics))
print(torus_long_time_distance(torus.curve_states, torus.strobe_period, dynamics, n_periods=20))

family = continue_invariant_torus(torus, orbit, max_members=3, dynamics=dynamics)
print(family.status.name, [member.amplitude for member in family.members])
```

三项诊断的含义：

- `invariance_residual`：频闪像落回旋转后曲线的偏离。
- `conjugacy_residual`：落点相位与旋转数的偏离。
- `torus_long_time_distance`：从截面一点出发传播多个频闪周期，到环面的最大六维距离。

前两项是构造验收量，第三项区分环面不变性误差与种子轨道的双曲放大。

### 拟 DRO 设计入口

单条拟 DRO 与单分支延拓使用 `design_orbit` 的 `quasi_dro_design`、`quasi_dro_continuation` 任务。`w_xy` 与 `w_z` 使用切片平均定义，`w_z=0` 为二维平面分支，`w_xy=0` 为二维法向分支，两者均正为三维混合分支。单条设计的频闪周期必须等于种子 DRO 的周期，改变频闪周期通过改变种子轨道完成。

```python
from e2m2e.api import DesignOrbitRequest, design_orbit

response = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "quasi_dro_design",
            "seed": {"source": "builtin_dro", "amplitude_km": 46000.0},
            "w_xy": 1e-3,
            "w_z": 0.0,
            "n_xy": 17,
            "n_z": 1,
            "sample_periods": 1,
            "samples_per_period": 100,
        }
    )
)
torus = response.members[0].orbit
print(torus.branch.value, torus.mean_amplitudes, torus.invariance_residual)
```

`seed` 可以是 `builtin_dro`、已设计轨道结果或轨道库记录。响应成员携带环面截面、采样轨迹、状态三元组、不变性残差、共轭性残差、旋转数、两个第二周期、平均振幅、最大偏离与月心距范围。

```python
continued = design_orbit(
    DesignOrbitRequest.model_validate(
        {
            "kind": "quasi_dro_continuation",
            "seed": {"source": "builtin_dro", "amplitude_km": 46000.0},
            "direction": [1.0, 0.0],
            "start_amplitudes": [2e-4, 0.0],
            "target_amplitudes": [1e-3, 0.0],
            "max_members": 6,
            "n_xy": 17,
            "n_z": 1,
        }
    )
)
print(continued.stop_reason.value, len(continued.members))
```

延拓在目标比例与方向不一致、参数边界、共振带、延拓失败或迭代失败时保留已收敛成员，并用 `stop_reason` 区分原因。拟 DRO 任务不写入轨道库。

### 二维法向拟 DRO

这一节记录早期的研究级二维法向入口。该入口的 `w_z` 是最大法向偏离，公开拟 DRO 设计入口的 `w_z` 是切片平均振幅，两者不是同一度量。新代码应使用上一节的拟 DRO 设计入口。

以 2:1 DRO（月心近侧穿越 0.192 LU，周期约 3.397136 TU）为种子，
构造二维法向分支。`w_z` 是该研究入口的最大法向偏离，入口把环面
相对种子的最大法向偏离固定为 `w_z`。调用方相位 `phase_z` 与
现有曲线相位的映射为 `phi = pi/2 - phase_z`。现有 `phases` 的相位 0
沿内部 gauge 方向取法向偏离峰值，物理 z 符号由中心特征向量的相位
决定。对本仓 2:1 DRO 种子，`phase_z=1.5 pi` 落在物理 +z 峰值。

```python
import math

from e2m2e.algorithm.family.orbits.dro import _correct_dro
from e2m2e.algorithm.torus import (
    construct_normal_quasi_dro,
    sample_normal_quasi_dro,
)

standard = _correct_dro(dynamics, 0.79188556619742, None)
orbit = _correct_dro(dynamics, (1.0 - dynamics.system.mu) - 0.192, standard)
torus = construct_normal_quasi_dro(orbit, 0.029, n_points=161, dynamics=dynamics)
print(torus.status.name, torus.amplitude, torus.invariance_residual)

trajectory = sample_normal_quasi_dro(
    torus, orbit, phase_z=1.5 * math.pi, n_periods=10, dynamics=dynamics
)
print(
    trajectory.normal_amplitude_km,
    trajectory.lunar_distance_min_km,
    trajectory.lunar_distance_max_km,
)
```

示例用仓内测试构造种子时所用的私有 `_correct_dro` 构造 2:1 DRO，属研究级
内部入口，没有公开稳定性约定。调用方应使用自己的 2:1 DRO 种子轨道。

网格密度须随目标振幅放大。同一 2:1 DRO 种子在 33 点目标 0.029 未收敛，
通用固定阶梯构造的末迭代在 0.02647，新入口的自适应同伦停在约
0.025575。153 点与 161 点可以到达 0.029，161 点是默认验收网格。161
点单次构造属研究级调用，耗时以小时计，不进入默认测试。标定脚本
`scripts/calibrate_quasi_dro.py` 并列记录 33 点的如实失败与 153、161
点的结果。调用方的 11184 km 与 73200 至 109000 km 属结果性数值，
只记录并人工对照。`torus.amplitude` 是截面最大法向偏离，
`trajectory.normal_amplitude` 是 10 周期轨迹的瞬时 max |z|，两者定义
不同。0.029 LU 约 11148 km，11184 km 约 0.0291 LU。本仓 161 点 0.029
环面的 10 周期 max |z| 为 15979 km，月心距 69203 至 118468 km。

## 邻域相对运动与编队

任务级多脉冲相对运动设计见[轨道设计](/guide/orbit-design.html)的“设计相对运动轨道”一节。下面展示需要自备环面族的编队研究入口：

```python
from e2m2e.algorithm.proximity import design_bounded_formation, relative_distance_tier

span = float(family.members[-1].amplitude) - float(family.members[0].amplitude)
design = design_bounded_formation(
    family, orbit, n_satellites=3, target_distance=0.6 * span, dynamics=dynamics
)
print(design.status.name, design.scale_length, design.achieved_span)
for pair in design.pairs:
    print(pair.first, pair.second, pair.min_distance, pair.max_distance,
          pair.ratio_to_bound, pair.tier, relative_distance_tier(float(pair.distance_ratio)))
```

`scale_length` 是远距离判据的尺度，取种子 DRO 的月心距。逐星字段给承载成员振幅、相位、插入脉冲、管半径、到环面距离与节点残差。星对字段给距离包络、解析界与距离档位。

## 轨道分类

```python
from e2m2e.algorithm.family import design_halo
from e2m2e.algorithm.orbit_taxonomy import classify_orbit, label_legend

legend = label_legend()
halo = design_halo(2, 3000.0, dynamics=dynamics)
dro = design_dro(30000.0, dynamics=dynamics)
for orbit in (halo, dro):
    result = classify_orbit(orbit.states, period=float(orbit.period), mu=dynamics.system.mu)
    print(result.status.name, result.canonical_labels, result.unclassified_reason)
```

- `canonical_labels` 是规范标签元组，可直接作为 `TAXONOMY_BY_CANONICAL` 的键。
- `labels` 是结构化标签，逐字段给 family、libration_point、hemisphere 与 resonance。
- `legend` 来自 `label_legend()`，给规范标签的类别与判别字段。
- `diagnostics` 是判据用到的中间量，含周期比、绕月与绕地卷绕数、最大月心距与影响球半径。

未归类是合法输出，不是错误。`unclassified_reason` 非空时看判据中间量。

## 失败处理

- 振幅非正、网格点数不是不小于 9 的奇数、种子缺周期：抛 `TorusError`。
- 构造不收敛：返回状态三元组。振幅超出网格频带时构造停在残差下限，换更大的奇数网格或降振幅。
- 三维构造的时间随网格点数迅速上升，33 乘 33 网格的单次构造以小时计。
- `design_bounded_formation` 要求环面族已收敛，族不可用时返回失败状态。
- 分类的最小形态要求周期成立：单点输入必须给 `period`，多点输入缺 `times` 时同样必须给 `period`。

下一步：[排错](/guide/troubleshooting.html)。
