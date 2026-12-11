# qiao normal-form 数值比对

本项目不把 qiao normal-form 计算流程的中间结果作为 e2m2e 的回归基准，仓库也不附带任何 qiao 的 `.mat` / `.npz` 数据文件。这两条不因离线诊断入口而改变。

## 为什么不作回归基准

qiao 的动力学替代、quasi-Floquet 和中心流形计算流程是独立研究代码，其结果依赖另一套 MATLAB 运行环境、生成步骤和大体量中间数据。把这些结果数据纳入 e2m2e 的回归流程，会让验证依赖外部实现及其工作目录，而不能说明 e2m2e 是否按物理定义正确。

e2m2e 的 normal-form 主流程服务于 CR3BP 平动点附近的有界 Lissajous 轨迹生成。其正确性由 Hamilton 结构、辛性、同调方程残差、坐标往返和轨迹有界性等定义级性质验证。SPICE 星历仍是项目支持的标准运行能力。本决策只排除以 qiao 中间结果为 oracle 的数值比对工作。

## 离线诊断入口

开发者做系统性差异诊断时使用 `scripts/diagnose_qiao_normal_form.py`（ADR 0066）。脚本读入自备的 qiao 计算流程导出，用同一初值运行 e2m2e 的计算流程，打印逐点差异表与频率、作用量对照，只打印不判定。它不进 pytest 集合，不被 CI 或 Makefile 调用，不作任何测试的 oracle，也不进发布约定。导出格式与键名约定见脚本 docstring。

## 过往请求

- [#426](https://github.com/cislunarspace/CODE-core/issues/426)：normal_form 与 qiao 参考数据的数值回归
- [#848](https://jihulab.com/cislunarspace/e2m2e/-/issues/848)：把数值比对登记为 `scripts/` 离线诊断入口
