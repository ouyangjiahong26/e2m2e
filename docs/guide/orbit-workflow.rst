任务轨道全流程
==============

本页正文待补，下面先给出范围。

``design_orbit`` 产出标称轨道，``orbit_propagation`` 在独立力模型下外推任务
弧段，``control_orbit`` 做保持仿真与统计。三者的交接走轨道库记录接缝
（``input_record_id``），不靠手工搬状态。
