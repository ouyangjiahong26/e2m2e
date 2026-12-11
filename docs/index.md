---
home: true
title: 首页
heroText: e2m2e
tagline: 地月空间轨道设计与分析工具集
actions:
  - text: 五分钟设计出第一条轨道
    link: /guide/quickstart.html
    type: primary
  - text: 安装
    link: /guide/install.html
features:
  - title: 任务轨道设计
    details: Halo、NRHO、DRO、Lyapunov、L4/L5 李萨如等周期与拟周期族的星历修正，返回可直接使用的地月系状态与标称星历。
  - title: 转移与架构搜索
    details: 霍曼、月借力、弱稳定边界、打靶拼接与低推力预设计，支持多段借力链的网格搜索。
  - title: 轨道库与分区
    details: 设计结果一轨一记录入库，按族、平动点与标签查询。地月空间分区、区间分类与共振分析结果。
  - title: 四种调用方式
    details: 进程内 Python、CLI、MCP 服务端与 GUI sidecar 共用同一份工具面，参数模型与描述同源。
---

## 从哪开始

第一次使用按这个顺序走，每一步都能独立完成：

1. [安装与内核](/guide/install.html)：安装 wheel、下载 SPICE 内核、配置环境变量。
2. [第一条轨道](/guide/quickstart.html)：设计一条地月 L2 Halo，读懂返回值。
3. [概念与约定](/guide/concepts.html)：单位定义、状态三元组、统一信封与错误码。
4. [按任务查](/guide/orbit-design.html)：要设计、预报、保持还是转移，直接跳到对应页。

## 常用入口

<VPCard
  title="轨道设计"
  desc="按 orbit_type 选族，给振幅与历元，拿到修正后的初值与星历"
  link="/guide/orbit-design.html"
/>
<VPCard
  title="转移设计"
  desc="五类转移与多段借力架构搜索，先判断任务阶段再选工具"
  link="/guide/transfer.html"
/>
<VPCard
  title="参考"
  desc="Facade、Catalog、Spatiography 与算法层的签名、字段与取值"
  link="/reference/"
/>

## 版本与反馈

本站随仓库 `master` 构建，版本号与 `pyproject.toml` 一致。问题与需求走
[GitLab issue](https://gitlab.cislunarspace.cn/cislunarspace/e2m2e/-/issues)。
