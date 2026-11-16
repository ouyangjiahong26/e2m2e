# 参考

参考层由源码 docstring 与 Pydantic 字段描述在构建时生成，构建机不导入项目本体。每页一个模块，页内按类与函数分节，签名是源码里的真实签名，字段说明来自 `Field(description=...)`。页面不可手工编辑，改动源码后重新构建即更新。

## 先看三个暴露类

| 类 | 内容 |
| --- | --- |
| [Facade](/reference/api/e2m2e/api/facade.html) | 一档任务入口：设计、保持、转移、传播、坐标转换、值域清单 |
| [Catalog](/reference/api/e2m2e/api/catalog.html) | 轨道族生成与库操作 |
| [Spatiography](/reference/api/e2m2e/api/spatiography.html) | 分区、边界、共振产品与宿命图 |

## 请求与响应模型

字段的单位、取值区间与缺省值都在模型页：

- [models 总览](/reference/api/e2m2e/api/models/index.html)
- [设计](/reference/api/e2m2e/api/models/design.html)
- [族生成](/reference/api/e2m2e/api/models/family.html)
- [保持](/reference/api/e2m2e/api/models/control.html)
- [传播](/reference/api/e2m2e/api/models/propagation.html)
- [转移](/reference/api/e2m2e/api/models/transfer.html)
- [坐标转换](/reference/api/e2m2e/api/models/spacetime.html)
- [分区](/reference/api/e2m2e/api/models/spatiography.html)
- [轨道库](/reference/api/e2m2e/api/models/catalog.html)
- [值域](/reference/api/e2m2e/api/models/ranges.html)

## 算法层

对外承诺的三块算法能力在[算法层入口](/reference/api/e2m2e/algorithm/index.html)下分组：

- 动力学与力模型：[dynamics](/reference/api/e2m2e/algorithm/dynamics/index.html)、[forces](/reference/api/e2m2e/algorithm/forces/index.html)
- 轨道族：[family](/reference/api/e2m2e/algorithm/family/index.html)
- 转移：[transfer](/reference/api/e2m2e/algorithm/transfer/index.html)
- 坐标：[coordinate](/reference/api/e2m2e/algorithm/coordinate/index.html)
- 不变环面与编队：[torus](/reference/api/e2m2e/algorithm/torus/index.html)、[proximity](/reference/api/e2m2e/algorithm/proximity/index.html)
- 分类：[orbit_taxonomy](/reference/api/e2m2e/algorithm/orbit_taxonomy/index.html)

## 怎么读一页

1. 页面顶部的模块 docstring 说明这一模块负责什么。
2. 类小节先给继承与类说明，再列字段，最后列公开方法。
3. 字段行给出类型、缺省值与说明。说明里的区间与单位是校验器的权威来源。
4. 函数小节给出完整签名与文档字符串。

## 值域与工具的机器可读清单

- 请求字段区间：`Facade().valid_ranges()`，见[概念与约定](/guide/concepts.html)。
- 工具清单：`tool_inventory(Facade())`，含请求模型与 `long_running` 标记。
