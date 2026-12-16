# 参考

参考层由源码 docstring 与 Pydantic 字段描述在构建时生成，构建机不导入项目本体。每页一个模块，页内按类与函数分节，签名是源码里的真实签名，字段说明来自 `Field(description=...)`。页面不可手工编辑，改动源码后重新构建即更新。

## 先看公开入口

任务入口是 `e2m2e.api` 下的顶层函数：

- [design_orbit](/reference/api/e2m2e/api/design_orbit.html)：单轨设计、族延拓、参数扫描、转移设计与相对运动设计
- [orbit_propagation](/reference/api/e2m2e/api/orbit_propagation.html)：轨道预报
- [control_orbit](/reference/api/e2m2e/api/control_orbit.html)：轨道保持
- [valid_ranges](/reference/api/e2m2e/api/valid_ranges.html)：请求侧条件值域清单

需要构造的能力是独立接口类：

| 类 | 内容 |
| --- | --- |
| [TimeFrameSystem](/reference/api/e2m2e/api/time_frame_system.html) | 时空系统：时间与参考坐标系统的耦合转换 |
| [Catalog](/reference/api/e2m2e/api/catalog.html) | 记录查询、读取、删除、标注、导出与术语清单 |

## 请求与响应模型

字段的单位、取值区间与缺省值都在模型页：

- [models 总览](/reference/api/e2m2e/api/models/index.html)
- [设计](/reference/api/e2m2e/api/models/design.html)
- [族生成](/reference/api/e2m2e/api/models/family.html)
- [保持](/reference/api/e2m2e/api/models/control.html)
- [传播](/reference/api/e2m2e/api/models/propagation.html)
- [转移](/reference/api/e2m2e/api/models/transfer.html)
- [时空系统](/reference/api/e2m2e/api/models/time_frame.html)
- [轨道库](/reference/api/e2m2e/api/models/catalog.html)
- [值域](/reference/api/e2m2e/api/models/ranges.html)

## 算法层

任务工具直接使用的算法能力在[算法层入口](/reference/api/e2m2e/algorithm/index.html)下分组：

- 动力学与力模型：[dynamics](/reference/api/e2m2e/algorithm/dynamics/index.html)、[forces](/reference/api/e2m2e/algorithm/forces/index.html)
- 轨道族：[family](/reference/api/e2m2e/algorithm/family/index.html)
- 转移：[transfer](/reference/api/e2m2e/algorithm/transfer/index.html)
- 坐标：[coordinate](/reference/api/e2m2e/algorithm/coordinate/index.html)

研究级能力不在工具面内，只经 `e2m2e.algorithm` 进程内调用，见[研究级能力](/guide/research.html)：

- 不变环面与编队：[torus](/reference/api/e2m2e/algorithm/torus/index.html)、[proximity](/reference/api/e2m2e/algorithm/proximity/index.html)
- 分类：[orbit_taxonomy](/reference/api/e2m2e/algorithm/orbit_taxonomy/index.html)

## 怎么读一页

1. 页面顶部的模块 docstring 说明这一模块负责什么。
2. 类小节先给继承与类说明，再列字段，最后列公开方法。
3. 字段行给出类型、缺省值与说明。说明里的区间与单位是校验器的权威来源。
4. 函数小节给出完整签名与文档字符串。

## 值域与工具的机器可读清单

- 请求字段区间：`valid_ranges()`，见[概念与约定](/guide/concepts.html)。
- 工具清单：`tool_inventory(default_tool_providers())`，含请求模型与 `long_running` 标记。
