---
home: true
title: 首页
heroText: e2m2e
tagline: 地月空间工具集
actions:
  - text: 五分钟设计出第一条轨道
    link: /guide/quickstart.html
    type: primary
  - text: 安装
    link: /guide/install.html
features:
  - title: 任务轨道设计
    details: Halo、NRHO、DRO、Lyapunov、L4/L5 李萨如等周期与拟周期族的星历修正，返回可直接使用的地月系状态与标称星历。
  - title: 转移设计
    details: 霍曼、月借力、弱稳定边界、圆锥曲线拼接与连续小推力路径，覆盖地月与地心转移。
  - title: 轨道库
    details: 设计结果一轨一记录入库，按族、平动点与标签查询。
  - title: 进程内 Python 接口
    details: 从 e2m2e.orbit、e2m2e.coordinate 与 e2m2e.catalog 导入任务入口与接口类，请求与响应模型随接口提供。
---

e2m2e 是一个地月空间工具集，承载地月空间各类任务所需的算法。只要任务发生在地月空间，所需算法和能力都可以在 e2m2e 中找到并按任务组合，并以稳定、高保真的方式实现。

## 从哪开始

第一次使用按这个顺序走，每一步都能独立完成：

1. [安装与内核](/guide/install.html)：安装 wheel、下载 SPICE 内核、配置环境变量。
2. [第一条轨道](/guide/quickstart.html)：设计一条地月 L2 Halo，读懂返回值。
3. [概念与约定](/guide/concepts.html)：单位定义、状态三元组与错误码。
4. [按任务查](/guide/orbit-design.html)：要设计、预报、保持还是转移，直接跳到对应页。

## 常用入口

<VPCard
  title="轨道设计"
  desc="按 orbit_type 选族，给振幅与历元，拿到修正后的初值与星历"
  link="/guide/orbit-design.html"
/>
<VPCard
  title="转移设计"
  desc="五种转移类型，覆盖脉冲、借力、低能与连续小推力路径"
  link="/guide/transfer.html"
/>
<VPCard
  title="参考"
  desc="design_orbit、TimeFrameSystem、Catalog 与算法层的签名、字段与取值"
  link="/reference/"
/>

## 版本与反馈

本站随仓库 `master` 构建，版本号与 `pyproject.toml` 一致。问题与需求走
[GitHub issue](https://github.com/ouyangjiahong26/e2m2e/issues)。
