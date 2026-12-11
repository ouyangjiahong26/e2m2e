"""算法层：领域知识构造问题的编排。

第 3 层，依赖方向：data/ + _integrators（Rust）。不 import api/、不 import
tools/（ADR 0012）。

Python 算法层 = 一切需要领域知识构造问题的编排，不做数值迭代（迭代在 Rust
solver/）：①构造问题（选轨道族、定约束、选流形方向）②调 Rust 迭代器 ③解释结果。

子模块：
- ``design/``：任务轨道设计（三段编排依次为 family、星历修正和 propagation，修正用 Rust 打靶）。
- ``family/``：轨道族生成（种子/初猜/族行走/注册表）。
- ``station_keeping/``：轨道保持（controller + 三控制律 + 误差模型 + 蒙特卡洛）。
- ``transfer/``：转移设计（transfer_orbit 编排器 + 数学模块）。
- ``dynamics/``：System + Dynamics。
- ``forces/``：力模型类（ForceModel/PhysicalModel 子类/推力）。
- ``propagation.py``：轨道预报薄壳。
- ``coordinate/``：坐标转换算法。
- ``manifold/``：不变流形 + 庞加莱截面。
- ``torus/``：频闪映射意义下的不变环面构造、诊断与延拓
  （一维闭曲线 #842，三维环面曲面 #884，ADR 0063/0069）。
- ``proximity/``：相对运动。
- ``spatiography/``：地月空间分区（Laplace 半径、影响球族、共振梯、五区分类，ADR 0041）。
- ``elements.py``：二体密切根数批量换算与长期漂移拟合（设计侧 ELFO 与分类学类别分支共享）。
- ``stability.py``：稳定性与分岔的内部谱运算（乘子配对、nu、沿族临界点定位，#846）。
- ``normal_form/``：标准形（可选依赖）。

算法层的模块在逐个实现或迁入，未实现的能力由占位函数抛 ``NotImplementedError``。

仓库全貌与沿一条任务链的逐层说明见 README 的仓库怎么读一节。
"""

__all__: list[str] = []
