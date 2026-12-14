# 转移网格搜索三种并行后端基准报告

> 本记录保留 #880 删除转移网格搜索实现前的测量结果。对应实现、测试与
> `scripts/benchmark_transfer_search.py` 已删除，下列数据不再由当前仓库复跑。

> 数据日期：2026-08-07。本文件是 ADR 0017 基准数据的人工记录，格式与脚本 stdout 不同。
> 不带 `--no-report` 运行脚本会用当次测量覆盖本路径。决策与边界见 ADR 0017。

## 配置

- 机器 CPU 核数：48
- 并行度：n_workers=4，三种后端统一
- 每种后端跑 3 次，取墙钟时间的中位数
- 系统：CR3BP 地月，积分器 DOP853，rtol=atol=1e-9
- 复现：`.venv/bin/python scripts/benchmark_transfer_search.py --reps 3 --workers 4 --no-report`

## 数据

| 规模 (dep×alpha) | 评估数 | processes(s) | threads(s) | rust(s) | rust 相对 processes 的加速比 |
|---|---|---|---|---|---|
| 小 (2×3) | 6 | 0.028 | 0.029 | 0.005 | 5.50 倍 |
| 中 (8×10) | 80 | 0.112 | 0.202 | 0.015 | 7.52 倍 |
| 大 (16×20) | 320 | 0.438 | 0.913 | 0.042 | 10.35 倍 |

## 结论

rust 的加速比随网格规模增大。processes 的跨进程 pickle 与逐点 Python 循环开销按点数线性增长，rust 的 rayon par_iter 没有这部分开销。threads 在中等与大型网格上比 processes 更慢，原因是逐点 Python 循环持有 GIL。
