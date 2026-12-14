# 空间分区

`spatiography` 回答一条状态落在哪个区域。六类工具从解析尺度覆盖到宿命图，属于纯 CR3BP 与解析计算。使用前仍须按安装指南准备 SPICE 内核环境。

## 先查尺度和平动点

```python
from e2m2e.api import Facade

spatiography = Facade().spatiography
scales = spatiography.spatiography_scales(
    elements=["hill_radius_moon", "soi_laplace_moon"]
)
print(scales.scales)
```

`elements` 空表表示全部。返回 Hill 半径、Laplace 半径、影响球、Battin 边界等解析尺度，同时给 L1 到 L5 位置、临界 Jacobi 值 C1 到 C5 与共振名义中心阶梯。

## 单点分类

```python
zones = spatiography.spatiography_classify(
    states=[[80000.0, 0.0, 0.0, 0.0, 0.0, 0.0]],
    frame="synodic_barycentric_km",
)
print(zones.zone_ids, [zones.legend[str(z)] for z in zones.zone_ids[0]])
```

- `frame` 必须显式声明，区分物理 km 与无量纲两种单位。
- 逐状态给区域 id，重叠带多值且升序。
- `legend` 是 id 到名称的映射。

## 区间分类

```python
interval = spatiography.spatiography_interval_classify(
    state=[80000.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    half_widths=[1000.0, 1000.0, 1000.0, 0.0, 0.0, 0.0],
    frame="synodic_barycentric_km",
)
print(interval.zone_ids_possible, interval.zone_ids_certain)
```

给标称状态加对角盒做区间分类，返回 `zone_ids_possible` 与 `zone_ids_certain` 双标签。半宽全零时与 `spatiography_classify` 逐位一致。

## 边界与共振产品

```python
boundaries = spatiography.spatiography_boundaries(kind="synodic_planar", resolution=360)
print(boundaries.state_frame, len(boundaries.elements))

atlas = spatiography.spatiography_resonance_atlas(products=["vzlk_portrait"])
print(sorted(atlas.vzlk))
```

`spatiography_boundaries` 输出可绘制的边界元素，`state_frame` 标注数据系。`spatiography_resonance_atlas` 给 Gallardo 半宽包络、拱线驻定 loci 与 vZLK 相图，`vzlk` 带临界倾角与时间尺度。

## 宿命图

```python
chart = spatiography.spatiography_dynamical_map(
    zone="secular_cislunar", n_a=2, n_e=2, span_years=1.0
)
print(chart.span_years, len(chart.fate_legend), len(chart.fate_ids))
```

按六个制图域在 (a/a_moon, e) 网格上传播点质量模型，输出 MEGNO 场与八类宿命场。示例取最小网格，全量制图用仓库 `scripts/` 下的手工诊断脚本。

## 常见用法

- 判断设计结果离哪个区域近：先转成会合系，再 `spatiography_classify`。
- 检查一条轨道是否跨区：用 `spatiography_interval_classify` 给位置不确定度。
- 画分区底图：用 `spatiography_boundaries` 的元素，不要手写边界公式。

## 失败处理

- `frame` 缺省值不存在，必须显式声明。
- 区间分类半宽为负时请求校验拒绝，报 `INVALID_PARAMS`。
- 状态维度或 `times` 不匹配时按工具级错误报出。

下一步：[坐标转换](/guide/coordinates.html)。
