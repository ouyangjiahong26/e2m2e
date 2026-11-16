# 研究级能力

三块能力不在工具面里，只能经 `e2m2e.algorithm` 进程内 import：不变环面、邻域相对运动与编队、轨道分类。调用方自备种子轨道，并自己判断收敛与残差。

## 前置

- `make dev` 或 `make dev-release` 完成。
- 一块种子：不变环面与编队要一条已收敛的周期轨道，分类要一条轨迹加周期。
- 三块能力都是纯 CR3BP 计算，不读 SPICE 内核，也不走 worker 子进程。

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

## 邻域相对运动与编队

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
- 构造不收敛：返回状态三元组。振幅超出网格频带时构造停在残差地板，换更大的奇数网格或降振幅。
- 三维构造的时间随网格点数迅速上升，33 乘 33 网格的单次构造以小时计。
- `design_bounded_formation` 要求环面族已收敛，族不可用时返回失败状态。
- 分类的最小形态要求周期成立：单点输入必须给 `period`，多点输入缺 `times` 时同样必须给 `period`。

下一步：[排错](/guide/troubleshooting.html)。
