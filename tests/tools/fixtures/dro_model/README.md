# 共享模型包的回归夹具

本目录是 ``scripts/research/dro_model`` 端到端测试的输入，取自真实研究产物的小子集。
测试见 ``tests/tools/test_dro_model_artifacts.py``。

来源：local-server 上 ``~/codes/e2m2e-research/artifacts``。

| 目录 | 来源 | 处理 |
| --- | --- | --- |
| ``floquet_start`` | ``floquet_start_s46m`` | 原样复制 npz 与 manifest，manifest 仍是 ``e2m2e.floquet_start/3`` |
| ``six_parameter`` | ``six_parameter_s46m`` | 原样复制 npz 与 manifest，manifest 仍是 ``e2m2e.six_parameter/1`` |
| ``reference_orbit`` | ``issue1002/s46b/reference`` | 锚定节点前后各 20 个节点，共 41 个节点、161 个采样、40 段 STM，manifest 由 ``dro_model.manifest`` 重写 |
| ``long_term_b`` | ``issue1002/s46b/long_term_b`` | 前 10 个节点与 37 个 0.5 天采样，manifest 由 ``dro_model.manifest`` 重写 |

前两个目录保留旧 schema，用来核对共享包读取 ``#1003`` 之前的产物。后两个目录的数组
来自真实产物，manifest 用统一 schema 重写，用来核对新格式的读写与校验和。子集只沿时间轴
截取，数值未改动。

子集按下面的方式生成，参考轨道与长期 B 的 manifest 记录 ``source.product`` 与截取范围：

- 参考轨道的锚定节点取 ``node_et`` 最接近 ET -0.5 天的下标。节点是全量节点的一部分，
  取锚定节点前后各 20 个。采样是全量采样的一部分，从 ``4 * start`` 起取 ``4 * 40 + 1`` 个。
  STM 与段缺陷取对应的 40 段。
- 长期 B 取前 10 个节点、对应的 9 段连续性与 37 个采样，标量字段原样保留。
