# 平板、N 板与 box-wing 光压

e2m2e 不把平板、N 板与 box-wing 光压纳入生产 `ForceModel`。生产光压继续只有
cannonball 与 ECOM，`CompiledForce` 继续只有 `SRP` 与 `EcomSrp`。本记录拒绝的是
生产接入，研究脚本与模型卡保留，供后续任务姿态与逐面光学数据齐备时复议。

## 为什么不在范围内

缺少具体任务的姿态时间线、帆板转角与逐面 `alpha`、`rho`、`delta`。没有这些输入，
box-wing 无法构造，给一套默认姿态会把模型误差伪装成物理模型。仓库现有 cannonball
只要求面积与 Cr，ECOM 只要求 DYB 系数，调用方不需要提供姿态。

公开力契约要新增姿态依赖。`ForceModel` 没有姿态与面元输入，Python 力元组、配置
序列化、Rust 编译力、ABI、平面 HJB 路径与站保误差模型都要改。改动面超过一个研究
票，且会让所有现有传播配置多出一条必须解释的接口。

box-wing 自身不含自遮挡与互反射。凸本体可以用投影面积精确核对，但帆板与本体、
帆板与帆板互相遮挡时凸性不成立。Zapevalin 2026 对 Galileo FOC 的结果是 box-wing
平均高估光压力约 9.1%，其中自遮挡约 8.9%，互反射约 0.3%。这与 cannonball 的模型
差异同量级，换成 box-wing 不能宣称精度提高，贸然替代会给出虚假精度。

站保误差模型不兼容。`SrpErrorModel` 只按标量乘子缩放等效面质比，蒙特卡洛的
`_forces_py` 只识别 `srp` 与 `ecom_srp`。直接加入 box-wing 会静默绕过误差传播，
光压误差变成零，或者让新增力类型被静默跳过。

## 已评估的内容

研究脚本 `scripts/research_box_wing_srp.py` 的模块 docstring 是模型卡，写明了符号
约定、平板力公式、球面与平板等效 Cr、N 板叠加、自遮挡与互反射边界、两类代表
航天器几何、数值实验、误差与未建模项、退化到 cannonball 的路径与复议触发条件。
公式与数值表不在本记录重复。

评估覆盖三点。第一，平板公式的符号与系数按 `e_S` 指向太阳、`e_N` 为受照面外法向
固定，并用纯吸收、纯镜面、纯漫反射三个极限锁定方向。球面积分给出
`Cr = 1 + 4 delta / 9`，与平板法向入射的 `1 + rho + 2 delta / 3` 不同，仓库默认
`Cr = 1.5` 只能当经验参数。第二，1000 kg、20 m^2 投影面积的 box-wing 相对
`Cr = 1.5` 的 cannonball，逐点加速度差为 box-wing 加速度的 21.6% 到 400%，月心
NRHO 型轨道一周期与十周期位置差约 51 到 231 km 与 435 到 2009 km。高面质比
100 m^2、200 kg 平板的十周期差可达 2737 到 24772 km。第三，按任务姿态分布拟合
单个 Cr 后仍有很大残差，1 度帆板转角误差只带来约 2.5 km 每周期与 21.5 km 十周期
的差，模型形式比姿态精度更关键。

测试 `tests/numerical/forces/physics/test_box_wing_srp.py` 只用解析公式、几何守恒
与受照半球数值积分验收，覆盖三个极限、法向入射 Cr、球面 Cr、凸长方体投影面积、
帆板正反面受照判定、光学系数校验以及帆板转角连续性与退化。

## 复核路径

满足以下任一条时复议生产纳入。出现具体地月任务，给出姿态时间线、帆板转角与
逐面光学系数，且十周期或定轨精度要求超过 cannonball 的能力。站保或定轨预算显示
cannonball 误差超过阈值，例如 NRHO 十周期位置差在 10 km 量级或等效速度增量超过
预算。需要光压力矩或角动量管理，逐板压心比现有 `srp_offset_m` 更有物理依据。
调用方明确要求公开的姿态与面元接口。仓库新增三维 HJB 或姿态耦合传播，接口可以
共享。

若维护者决定生产化，先做固定姿态切片。新增 `BoxWingSolarRadiationPressure`，只
接受常量惯性四元数与常量帆板转角，不支持时间序列与自遮挡。力元组新增
`srp_box_wing` 分支，Rust 新增对应编译力变体并把 ABI 从 41 升到 42。平面 HJB
显式拒绝该力类型。Python 侧补模型、配置序列化、导出与接口行为测试，站保误差
模型与蒙特卡洛必须显式处理新力类型。时间序列姿态、自遮挡与互反射作为后续增量。

复跑研究脚本的命令为
`PYTHONPATH=$PWD .venv/bin/python scripts/research_box_wing_srp.py`，不需要 Rust
扩展与 SPICE 内核。

## 过往请求

- [#979](https://gitlab.cislunarspace.cn/cislunarspace/e2m2e/-/issues/979)：评估平板、
  N 板与 box-wing 光压模型的地月适用性，结论为本轮不纳入生产。
- [#969](https://gitlab.cislunarspace.cn/cislunarspace/e2m2e/-/issues/969)：地月空间
  光压建模研究的上层任务。
- [#958](https://gitlab.cislunarspace.cn/cislunarspace/e2m2e/-/issues/958)：ECOM 姿态
  与帆板轴研究，提供研究脚本先例。
- [#978](https://gitlab.cislunarspace.cn/cislunarspace/e2m2e/-/issues/978)：热再辐射
  与地球反照等非直接太阳光压项，与 box-wing 边界相邻但不在本记录范围。
