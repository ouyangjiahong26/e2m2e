# 参考

参考层由源码 docstring 与 Pydantic 字段描述在构建时生成，构建机不导入项目本体。每页一个模块，页内按类与函数分节，签名是源码里的真实签名，字段说明来自 `Field(description=...)`。页面不可手工编辑，改动源码后重新构建即更新。

## 先看公开入口

公开接口按能力域分成三个命名空间，调用方从包根的这三个命名空间导入：

- `e2m2e.orbit`：轨道设计、轨道预报、轨迹优化、轨道保持
- `e2m2e.coordinate`：时间、参考系转换
- `e2m2e.catalog`：轨道库

任务入口是命名空间里的顶层函数：

- [design_orbit](/reference/api/e2m2e/orbit/design_orbit.html)：单轨设计、族延拓、参数扫描、转移设计与相对运动设计
- [orbit_propagation](/reference/api/e2m2e/orbit/orbit_propagation.html)：轨道预报
- [control_orbit](/reference/api/e2m2e/orbit/control_orbit.html)：轨道保持

需要构造的能力是独立接口类：

| 类 | 内容 |
| --- | --- |
| [TimeFrameSystem](/reference/api/e2m2e/coordinate/time_frame_system.html) | 时空系统：时间与参考坐标系统的耦合转换 |
| [Catalog](/reference/api/e2m2e/catalog/catalog.html) | 记录查询、读取、删除、标注、导出与术语清单 |

## 请求与响应模型

字段的单位、取值区间与缺省值都在模型页，模型与它所属的能力在同一个命名空间里：

- 轨道域 [models 总览](/reference/api/e2m2e/orbit/models/index.html)
- [设计](/reference/api/e2m2e/orbit/models/design.html)
- [族生成](/reference/api/e2m2e/orbit/models/family.html)
- [参数扫描](/reference/api/e2m2e/orbit/models/sweep.html)
- [保持](/reference/api/e2m2e/orbit/models/control.html)
- [传播](/reference/api/e2m2e/orbit/models/propagation.html)
- [转移](/reference/api/e2m2e/orbit/models/transfer.html)
- [值域](/reference/api/e2m2e/orbit/models/ranges.html)
- 时空域 [models 总览](/reference/api/e2m2e/coordinate/models/index.html)、[时空系统](/reference/api/e2m2e/coordinate/models/time_frame.html)
- 轨道库域 [models 总览](/reference/api/e2m2e/catalog/models/index.html)、[轨道库](/reference/api/e2m2e/catalog/models/catalog.html)

## 算法层

任务工具直接使用的算法能力在[算法层入口](/reference/api/e2m2e/algorithm/index.html)下分组：

- 动力学与力模型：[dynamics](/reference/api/e2m2e/algorithm/dynamics/index.html)、[forces](/reference/api/e2m2e/algorithm/forces/index.html)
- 轨道族：[family](/reference/api/e2m2e/algorithm/family/index.html)
- 转移：[transfer](/reference/api/e2m2e/algorithm/transfer/index.html)
- 坐标：[coordinate](/reference/api/e2m2e/algorithm/coordinate/index.html)

研究级能力不在公开接口内，只经 `e2m2e.algorithm` 进程内调用，见[研究级能力](/guide/research.html)：

- 不变环面与编队：[torus](/reference/api/e2m2e/algorithm/torus/index.html)、[proximity](/reference/api/e2m2e/algorithm/proximity/index.html)
- 分类：[orbit_taxonomy](/reference/api/e2m2e/algorithm/orbit_taxonomy/index.html)

## 怎么读一页

1. 页面顶部的模块 docstring 说明这一模块负责什么。
2. 类小节先给继承与类说明，再列字段，最后列公开方法。
3. 字段行给出类型、缺省值与说明。说明里的区间与单位是校验器的权威来源。
4. 函数小节给出完整签名与文档字符串。

## 值域

- 请求字段区间：见[概念与约定](/guide/concepts.html)的请求值域一节。
