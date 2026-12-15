# 指南

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。只要任务发生在地月空间，所需算法和能力都可以在 e2m2e 中找到并按任务组合，并以稳定、高保真的方式实现。

指南按任务组织。第一次用从安装开始，已经装好就直接跳到所在阶段。

## 第一次用

1. [安装与内核](/guide/install.html)：安装 wheel、下载 SPICE 内核、配置环境变量，装完有三步自检。
2. [五分钟设计出第一条轨道](/guide/quickstart.html)：设计一条地月 L2 Halo，读懂状态三元组。
3. [概念与约定](/guide/concepts.html)：单位定义、状态码、统一信封与请求值域。

## 做具体任务

| 任务 | 页面 |
| --- | --- |
| 设计 Halo、NRHO、DRO、李萨如或生成一整族 | [轨道设计](/guide/orbit-design.html) |
| 用指定力模型外推一条状态 | [星历传播](/guide/propagation.html) |
| 做站保蒙特卡洛与 Delta v 统计 | [轨道保持](/guide/station-keeping.html) |
| 设计脉冲、月借力、弱稳定边界、圆锥曲线拼接或连续小推力转移 | [转移设计](/guide/transfer.html) |
| 把结果数据入库、查询、标注、导出 | [轨道库](/guide/catalog.html) |
| 在 J2000、会合系、EPPR、GCRS 与 EBCRS 之间转状态 | [坐标转换](/guide/coordinates.html) |

## 集成与深入

- [调用方式](/guide/interfaces.html)：Python、CLI、MCP 与 sidecar 的选择与长任务取消。
- [研究级能力](/guide/research.html)：不变环面、邻域编队与轨道分类。
- [排错](/guide/troubleshooting.html)：错误码、常见失败与报 issue 要带的信息。
- [参考层](/reference/)：签名、字段、单位与取值。
