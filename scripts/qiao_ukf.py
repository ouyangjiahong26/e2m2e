"""qiao UKF 核心的 Python 研究实现与参照数据检查。

来源与约定：

- qiao ``experiments/runner/rust/src/od/ukf.rs`` 的 Sigma 点、权重、预测步与
  更新步。更新步的角度分量在观测域按中心 Sigma 点分支展开，修正 qiao Rust
  实现只卷绕新息、未折算 z_sigma 的跨分支偏差。
- qiao ``experiments/runner/rust/src/od/run_ukf.rs`` 的 ``q_discrete``。
- od-ukf 论文 ``sec3_method_ukf.tex`` 的 alpha=0.5、beta=2、kappa=0、Joseph
  形式、角度卷绕与连续白噪声加速度过程噪声。

状态维固定 6（rho 无量纲状态），观测维固定 2（雷达测距测速或光学赤经赤纬），
Sigma 点 13 个。本文件是研究脚本，不进入 e2m2e 包、Facade、MCP 或 CLI，只从
e2m2e.algorithm.orbit_characterization.constants 复用与 qiao 一致的 TU 与 LU 值，不依赖
qiao 的运行环境。

参照数据的范围：

qiao 的 ``od_ukf_golden.txt`` 提供真值网格、观测序列、初值与 EPH/PARAM 两个
闭环滤波历程。EPH/PARAM 的历元行由 qiao 的传播器与测站几何共同生成，本脚本
不重实现这两部分，因此不能逐历元重放闭环状态与协方差。可恢复的部分由
:func:`load_golden` 解析，命令行打印 META 参数、观测时间表、离散过程噪声与
真值插值复算的误差列和发散判据，只供人工对照，不作断言基准。逐历元状态和
协方差的完整数值比对需要调用方另提供传播回调与观测回调。

用法：

    .venv/bin/python scripts/qiao_ukf.py /path/to/od_ukf_golden.txt

测试通过环境变量 ``QIAO_UKF_GOLDEN`` 指向该文件后启用参照数据检查，未设置时
跳过。
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import numpy.typing as npt

# qiao GlobalParam 的时间与长度单位，复用 orbit-characterization 包中与 qiao 一致的锚点。
from e2m2e.algorithm.orbit_characterization.constants import LU_KM, TU_S

#: 状态维数，与 qiao 的 rho 无量纲状态一致。
STATE_DIM = 6
#: 观测维数，雷达测距测速与光学赤经赤纬都是 2 维。
OBSERVATION_DIM = 2
#: Sigma 点数，2n + 1。
SIGMA_COUNT = 2 * STATE_DIM + 1

#: qiao RunUkfParams 的发散阈值，单位 LU。
QIAO_RHO_DIV_LU = 0.15
#: 一天的秒数。
SECONDS_PER_DAY = 86_400.0

State = npt.NDArray[np.float64]
Covariance = npt.NDArray[np.float64]
SigmaSet = npt.NDArray[np.float64]
Observation = npt.NDArray[np.float64]
ObservationCovariance = npt.NDArray[np.float64]
Weights = npt.NDArray[np.float64]
PropagateFn = Callable[[SigmaSet, float, float], SigmaSet]
ObserveFn = Callable[[State], Observation]


@dataclass(frozen=True)
class UkfParams:
    """UKF 参数，默认取论文与 qiao 的配置。"""

    alpha: float = 0.5
    beta: float = 2.0
    kappa: float = 0.0


DEFAULT_PARAMS = UkfParams()


def _lambda(params: UkfParams) -> float:
    """返回 Sigma 点缩放量 lambda = alpha^2 (n + kappa) - n。"""
    return params.alpha * params.alpha * (STATE_DIM + params.kappa) - STATE_DIM


def _as_state(value: npt.ArrayLike) -> State:
    """转换为形状 (6,) 的浮点状态。"""
    array = np.asarray(value, dtype=np.float64)
    if array.shape != (STATE_DIM,):
        raise ValueError(f"状态形状应为 ({STATE_DIM},)，实际为 {array.shape}")
    return array


def _as_covariance(value: npt.ArrayLike, name: str) -> Covariance:
    """转换为形状 (6, 6) 的浮点协方差。"""
    array = np.asarray(value, dtype=np.float64)
    if array.shape != (STATE_DIM, STATE_DIM):
        raise ValueError(f"{name} 形状应为 ({STATE_DIM}, {STATE_DIM})，实际为 {array.shape}")
    return array


def _as_observation(value: npt.ArrayLike, name: str) -> Observation:
    """转换为形状 (2,) 的浮点观测。"""
    array = np.asarray(value, dtype=np.float64)
    if array.shape != (OBSERVATION_DIM,):
        raise ValueError(f"{name} 形状应为 ({OBSERVATION_DIM},)，实际为 {array.shape}")
    return array


def _as_observation_covariance(value: npt.ArrayLike) -> ObservationCovariance:
    """转换为形状 (2, 2) 的观测噪声协方差。"""
    array = np.asarray(value, dtype=np.float64)
    shape = (OBSERVATION_DIM, OBSERVATION_DIM)
    if array.shape != shape:
        raise ValueError(f"R 形状应为 {shape}，实际为 {array.shape}")
    return array


def weight_calculate(params: UkfParams = DEFAULT_PARAMS) -> tuple[Weights, Weights]:
    """返回均值权 Wm 与协方差权 Wc，各 13 个分量。

    ``lambda = alpha^2 (n + kappa) - n``。中心点均值权为
    ``lambda / (n + lambda)``，协方差权再加 ``1 - alpha^2 + beta``。其余
    分量的两种权值都等于 ``1 / (2 (n + lambda))``。
    """
    n = STATE_DIM
    lam = _lambda(params)
    denominator = n + lam
    wm = np.full(SIGMA_COUNT, 1.0 / (2.0 * denominator), dtype=np.float64)
    wc = np.full(SIGMA_COUNT, 1.0 / (2.0 * denominator), dtype=np.float64)
    wm[0] = lam / denominator
    wc[0] = wm[0] + 1.0 - params.alpha * params.alpha + params.beta
    return wm, wc


def _symmetric_sqrt_eig(matrix: Covariance) -> Covariance:
    """用对称特征分解构造矩阵平方根，负特征值钳到 0。"""
    eigenvalues, eigenvectors = np.linalg.eigh(matrix)
    clipped = np.sqrt(np.clip(eigenvalues, 0.0, None))
    return eigenvectors @ np.diag(clipped)


def generate_sigma_points(
    x: npt.ArrayLike,
    p: npt.ArrayLike,
    params: UkfParams = DEFAULT_PARAMS,
) -> SigmaSet:
    """生成 13 个 Sigma 点，形状 (13, 6)。

    对 ``(n + lambda) P`` 强制对称后做下三角 Cholesky 分解，用分解矩阵的
    各列生成正负扰动点对。分解失败时改用对称特征分解，负特征值钳到 0 后
    重构平方根。返回的行序为均值点、6 个正扰动点、6 个负扰动点。
    """
    state = _as_state(x)
    cov = _as_covariance(p, "P")
    n = STATE_DIM
    scaled = (n + _lambda(params)) * cov
    scaled = 0.5 * (scaled + scaled.T)
    try:
        root = np.linalg.cholesky(scaled)
    except np.linalg.LinAlgError:
        root = _symmetric_sqrt_eig(scaled)
    sigma = np.empty((SIGMA_COUNT, n), dtype=np.float64)
    sigma[0] = state
    sigma[1 : n + 1] = state + root.T
    sigma[n + 1 :] = state - root.T
    return sigma


def ukf_predict(
    x: npt.ArrayLike,
    p: npt.ArrayLike,
    t1: float,
    t2: float,
    q: npt.ArrayLike,
    propagate: PropagateFn,
    params: UkfParams = DEFAULT_PARAMS,
) -> tuple[State, Covariance]:
    """预测步，一次传播全部 Sigma 点后加权重组。

    ``propagate`` 接收形状 (13, 6) 的 Sigma 点集与起止时刻，返回同形状的
    传播结果。``q`` 为区间 [t1, t2] 的离散等效过程噪声协方差。返回预测
    均值与叠加 Q 并对称化后的预测协方差。
    """
    state = _as_state(x)
    cov = _as_covariance(p, "P")
    process = _as_covariance(q, "Q")
    sigma = generate_sigma_points(state, cov, params)
    wm, wc = weight_calculate(params)
    propagated = np.asarray(propagate(sigma, float(t1), float(t2)), dtype=np.float64)
    expected = (SIGMA_COUNT, STATE_DIM)
    if propagated.shape != expected:
        raise ValueError(f"传播结果形状应为 {expected}，实际为 {propagated.shape}")
    mean = wm @ propagated
    deviation = propagated - mean
    predicted_cov = np.einsum("i,ij,ik->jk", wc, deviation, deviation) + process
    predicted_cov = 0.5 * (predicted_cov + predicted_cov.T)
    return mean, predicted_cov


def _wrap_angle(value: float) -> float:
    """把角度卷绕到 [-pi, pi]。"""
    return math.atan2(math.sin(value), math.cos(value))


def ukf_update(
    x_pred: npt.ArrayLike,
    p_pred: npt.ArrayLike,
    z_obs: npt.ArrayLike,
    r: npt.ArrayLike,
    angle_wrap: Sequence[bool],
    observe: ObserveFn,
    params: UkfParams = DEFAULT_PARAMS,
) -> tuple[State, Covariance, Observation, ObservationCovariance]:
    """更新步，Joseph 形式，角度分量按中心 Sigma 点分支展开后卷绕。

    ``observe`` 把单个状态映射为 2 维观测预测量。``angle_wrap`` 的两个布尔
    量分别控制两个观测分量是否按角度处理。角度分量先以中心 Sigma 点的观测
    为参考折算到同一分支，再计算加权均值、新息协方差与互协方差，最后把新息
    卷绕到 [-pi, pi]。

    这是对 qiao Rust 实现的修正。qiao 只卷绕新息，未折算观测域 Sigma 点，
    当 Sigma 点落在正负 pi 两侧时 ``dz`` 会带有约 2 pi 的偏差，新息协方差
    可能失真。适用条件是中心 Sigma 点的观测与其余 Sigma 点观测的角差远小于
    pi，先验散布与观测噪声都不跨多个分支。返回更新后状态、更新后协方差、
    新息与新息协方差 S。
    """
    state = _as_state(x_pred)
    cov = _as_covariance(p_pred, "P_pred")
    observation = _as_observation(z_obs, "z")
    noise = _as_observation_covariance(r)
    wrap = tuple(bool(flag) for flag in angle_wrap)
    if len(wrap) != OBSERVATION_DIM:
        raise ValueError(f"angle_wrap 长度应为 {OBSERVATION_DIM}，实际为 {len(wrap)}")

    sigma = generate_sigma_points(state, cov, params)
    wm, wc = weight_calculate(params)
    z_sigma = np.empty((SIGMA_COUNT, OBSERVATION_DIM), dtype=np.float64)
    for index, point in enumerate(sigma):
        z_sigma[index] = _as_observation(observe(point), "观测预测")

    # 角度分量按中心 Sigma 点展开，避免跨分支的 Sigma 点给 dz 带上 2 pi 偏差。
    for component, do_wrap in enumerate(wrap):
        if do_wrap:
            reference = float(z_sigma[0, component])
            for index in range(1, SIGMA_COUNT):
                offset = _wrap_angle(float(z_sigma[index, component]) - reference)
                z_sigma[index, component] = reference + offset

    z_pred = wm @ z_sigma
    innovation = observation - z_pred
    for component, do_wrap in enumerate(wrap):
        if do_wrap:
            innovation[component] = _wrap_angle(float(innovation[component]))

    dz = z_sigma - z_pred
    dx = sigma - state
    pzz = np.einsum("i,ia,ib->ab", wc, dz, dz) + noise
    pxz = np.einsum("i,ir,ia->ra", wc, dx, dz)

    det = pzz[0, 0] * pzz[1, 1] - pzz[0, 1] * pzz[1, 0]
    if det == 0.0 or not np.isfinite(det):
        raise ValueError("新息协方差奇异，无法计算滤波增益")
    pzz_inv = np.array([[pzz[1, 1], -pzz[0, 1]], [-pzz[1, 0], pzz[0, 0]]], dtype=np.float64) / det
    gain = pxz @ pzz_inv

    updated_state = state + gain @ innovation
    try:
        cov_inv = np.linalg.inv(cov)
    except np.linalg.LinAlgError as exc:
        raise ValueError("预测协方差奇异，无法做 Joseph 更新") from exc
    i_kh = np.eye(STATE_DIM) - gain @ pxz.T @ cov_inv
    updated_cov = i_kh @ cov @ i_kh.T + gain @ noise @ gain.T
    updated_cov = 0.5 * (updated_cov + updated_cov.T)
    return updated_state, updated_cov, innovation, pzz


def q_discrete_normalized(sa: float, dt: float) -> Covariance:
    """由无量纲加速度标准差与归一化时间间隔构造离散过程噪声。

    块结构为 ``sa^2`` 乘位置块 ``dt^3 / 3``、位置速度耦合块 ``dt^2 / 2`` 与
    速度块 ``dt``，三个块都是 3 阶单位阵的倍数。
    """
    s2 = float(sa) * float(sa)
    dt = float(dt)
    identity = np.eye(3)
    q = np.zeros((STATE_DIM, STATE_DIM), dtype=np.float64)
    q[:3, :3] = s2 * dt**3 / 3.0 * identity
    q[:3, 3:] = s2 * dt**2 / 2.0 * identity
    q[3:, :3] = s2 * dt**2 / 2.0 * identity
    q[3:, 3:] = s2 * dt * identity
    return q


def q_discrete_white_noise(
    sa_km_s2: float,
    dt: float,
    tu_s: float = TU_S,
    lu_km: float = LU_KM,
) -> Covariance:
    """连续白噪声加速度的离散等效过程噪声。

    ``sa_km_s2`` 为未建模加速度标准差，单位 km/s^2。``dt`` 为归一化时间
    间隔。``tu_s`` 与 ``lu_km`` 把 ``sa_km_s2`` 换算为无量纲值
    ``sa_km_s2 tu^2 / lu``。默认取 qiao 的 GlobalParam。
    """
    sa = float(sa_km_s2) * float(tu_s) ** 2 / float(lu_km)
    return q_discrete_normalized(sa, dt)


@dataclass(frozen=True)
class GoldenObservation:
    """参照数据中的一条观测。"""

    index: int
    t: float
    station: int
    z: Observation
    r_sigma: Observation


@dataclass(frozen=True)
class GoldenRun:
    """参照数据中一个滤波方案的历史。"""

    tag: str
    t: npt.NDArray[np.float64]
    x: npt.NDArray[np.float64]
    err_km: npt.NDArray[np.float64]
    prior_err_km: npt.NDArray[np.float64]
    innov_mahal: npt.NDArray[np.float64]
    p_trace: npt.NDArray[np.float64]
    pred_t: npt.NDArray[np.float64]
    pred_err_km: npt.NDArray[np.float64]
    diverged: bool
    diverge_day: float
    elapsed_s: float


@dataclass(frozen=True)
class GoldenUkf:
    """qiao UKF 参照数据文件的解析结果。"""

    seed: int
    pred_days: float
    sa_eph_km_s2: float
    sa_param_km_s2: float
    params: UkfParams
    truth_t: npt.NDArray[np.float64]
    truth_x: npt.NDArray[np.float64]
    observations: tuple[GoldenObservation, ...]
    x0: State
    runs: tuple[GoldenRun, ...]


def _parse_float(token: str) -> float:
    """解析一个浮点字段并给出出错 token。"""
    try:
        return float(token)
    except ValueError as exc:
        raise ValueError(f"数值解析失败: {token}") from exc


def _parse_int(token: str) -> int:
    """解析一个整数字段，允许写成浮点形式。"""
    return int(_parse_float(token))


def _meta_value(line: str, key: str) -> float:
    """从 META 行中取 ``key=value`` 的数值。"""
    prefix = f"{key}="
    for token in line.split():
        if token.startswith(prefix):
            return _parse_float(token[len(prefix) :])
    raise ValueError(f"META 缺少 {key}")


def _read_rows(
    lines: list[str],
    start: int,
    count: int,
    width: int,
    section: str,
) -> npt.NDArray[np.float64]:
    """读取定长数据段，返回 (count, width) 数组。"""
    if count < 0 or start + count > len(lines):
        raise ValueError(f"{section} 段行数越界，需要 {count} 行")
    rows: list[list[float]] = []
    for offset in range(count):
        fields = lines[start + offset].split()
        if len(fields) != width:
            raise ValueError(f"{section} 行应有 {width} 列，实际为 {len(fields)} 列")
        rows.append([_parse_float(token) for token in fields])
    return np.asarray(rows, dtype=np.float64).reshape(count, width)


def load_golden(path: str | Path) -> GoldenUkf:
    """读取 qiao ``od_ukf_golden.txt``。

    支持 META、TRUTH、OBS、X0、EPH、PARAM 及其 _PRED 与 _DIV 段。注释行与
    空行跳过。缺少 TRUTH 或 X0 时抛 ``ValueError``。
    """
    text = Path(path).read_text(encoding="utf-8")
    lines = [
        line.strip()
        for line in text.splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]

    seed = 0
    pred_days = 0.0
    sa_eph = 0.0
    sa_param = 0.0
    alpha = 0.5
    beta = 2.0
    kappa = 0.0
    truth_t: npt.NDArray[np.float64] | None = None
    truth_x: npt.NDArray[np.float64] | None = None
    observations: list[GoldenObservation] = []
    x0: State | None = None
    runs: list[GoldenRun] = []

    index = 0
    while index < len(lines):
        fields = lines[index].split()
        head = fields[0]
        if head == "META":
            seed = int(_meta_value(lines[index], "seed"))
            pred_days = _meta_value(lines[index], "pred_days")
            sa_eph = _meta_value(lines[index], "sa_eph")
            sa_param = _meta_value(lines[index], "sa_param")
            alpha = _meta_value(lines[index], "alpha")
            beta = _meta_value(lines[index], "beta")
            kappa = _meta_value(lines[index], "kappa")
            index += 1
        elif head == "TRUTH":
            count = _parse_int(fields[1])
            rows = _read_rows(lines, index + 1, count, 7, "TRUTH")
            truth_t = rows[:, 0]
            truth_x = rows[:, 1:]
            index += 1 + count
        elif head == "OBS":
            count = _parse_int(fields[1])
            rows = _read_rows(lines, index + 1, count, 7, "OBS")
            for row in rows:
                observations.append(
                    GoldenObservation(
                        index=int(row[0]),
                        t=float(row[1]),
                        station=int(row[2]),
                        z=row[3:5].copy(),
                        r_sigma=row[5:7].copy(),
                    )
                )
            index += 1 + count
        elif head == "X0":
            values = np.asarray([_parse_float(token) for token in fields[1:]], dtype=np.float64)
            if values.shape != (STATE_DIM,):
                raise ValueError(f"X0 应有 {STATE_DIM} 个分量，实际为 {values.size} 个")
            x0 = values
            index += 1
        elif head in ("EPH", "PARAM"):
            count = _parse_int(fields[1])
            rows = _read_rows(lines, index + 1, count, 11, head)
            index += 1 + count

            pred_head = lines[index].split()
            expected_pred = f"{head}_PRED"
            if pred_head[0] != expected_pred:
                raise ValueError(f"缺少 {expected_pred} 段，实际为 {pred_head[0]}")
            pred_count = _parse_int(pred_head[1])
            pred_rows = _read_rows(lines, index + 1, pred_count, 2, expected_pred)
            index += 1 + pred_count

            div_head = lines[index].split()
            expected_div = f"{head}_DIV"
            if div_head[0] != expected_div:
                raise ValueError(f"缺少 {expected_div} 段，实际为 {div_head[0]}")
            if len(div_head) != 4:
                raise ValueError(f"{expected_div} 应有 3 个数值字段")
            index += 1

            runs.append(
                GoldenRun(
                    tag=head,
                    t=rows[:, 0],
                    x=rows[:, 1:7],
                    err_km=rows[:, 7],
                    prior_err_km=rows[:, 8],
                    innov_mahal=rows[:, 9],
                    p_trace=rows[:, 10],
                    pred_t=pred_rows[:, 0],
                    pred_err_km=pred_rows[:, 1],
                    diverged=_parse_int(div_head[1]) != 0,
                    diverge_day=_parse_float(div_head[2]),
                    elapsed_s=_parse_float(div_head[3]),
                )
            )
        else:
            raise ValueError(f"未知段头: {head}")

    if truth_t is None or truth_x is None:
        raise ValueError("参照数据缺少 TRUTH 段")
    if x0 is None:
        raise ValueError("参照数据缺少 X0 段")
    return GoldenUkf(
        seed=seed,
        pred_days=pred_days,
        sa_eph_km_s2=sa_eph,
        sa_param_km_s2=sa_param,
        params=UkfParams(alpha=alpha, beta=beta, kappa=kappa),
        truth_t=truth_t,
        truth_x=truth_x,
        observations=tuple(observations),
        x0=x0,
        runs=tuple(runs),
    )


def observation_intervals(golden: GoldenUkf) -> npt.NDArray[np.float64]:
    """返回相邻观测的归一化时间间隔，长度比观测数少 1。"""
    times = np.asarray([item.t for item in golden.observations], dtype=np.float64)
    return np.diff(times)


def interpolate_truth(golden: GoldenUkf, times: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """按 qiao 的 pchip 方式把真值网格插值到给定时刻，返回 (m, 6)。

    qiao 的 ``TruthTrajectory.state_at`` 对 6 列分别做 pchip。scipy 的
    ``PchipInterpolator`` 在内部节点采用同一 Fritsch-Carlson 斜率，端点
    公式不同，参照数据的观测时刻都落在网格内部。
    """
    from scipy.interpolate import PchipInterpolator

    interpolator = PchipInterpolator(golden.truth_t, golden.truth_x, axis=0)
    return np.asarray(interpolator(np.asarray(times, dtype=np.float64)), dtype=np.float64)


def run_position_error_km(
    golden: GoldenUkf,
    run: GoldenRun,
) -> npt.NDArray[np.float64]:
    """用真值插值复算 run 各有限历元的位置误差，单位 km。"""
    finite = np.isfinite(run.t)
    truth = interpolate_truth(golden, run.t[finite])
    difference = run.x[finite, :3] - truth[:, :3]
    return np.linalg.norm(difference, axis=1) * LU_KM


def first_divergence_index(
    run: GoldenRun,
    rho_div_lu: float = QIAO_RHO_DIV_LU,
) -> int | None:
    """返回首个位置误差超过发散阈值的历史下标，未超过时返回 None。"""
    threshold = rho_div_lu * LU_KM
    over = np.nonzero(np.isfinite(run.err_km) & (run.err_km > threshold))[0]
    if over.size == 0:
        return None
    return int(over[0])


def main(argv: Sequence[str] | None = None) -> int:
    """打印参照数据中可恢复的量与不重放的范围，不判定通过或失败。

    EPH/PARAM 的 err_km、diverged 与 diverge_day 属 ADR 0055 的 ⑦ 类
    结果性数据，这里只打印供人工对照，不给阈值，也不作为任何测试的断言
    基准。
    """
    parser = argparse.ArgumentParser(description="检查 qiao UKF 参照数据的可恢复量")
    parser.add_argument("golden", type=Path, help="od_ukf_golden.txt 路径")
    args = parser.parse_args(argv)

    golden = load_golden(args.golden)
    wm, wc = weight_calculate(golden.params)
    intervals = observation_intervals(golden)
    print(
        f"真值 {golden.truth_t.size} 点，观测 {len(golden.observations)} 条，"
        f"X0 前三维 [{golden.x0[0]:.6e} {golden.x0[1]:.6e} {golden.x0[2]:.6e}]"
    )
    print(
        f"UKF 参数 alpha={golden.params.alpha} beta={golden.params.beta} "
        f"kappa={golden.params.kappa}"
    )
    print(f"权重 Wm[0]={wm[0]:.17g} Wc[0]={wc[0]:.17g} Wm[1]={wm[1]:.17g}")
    print(f"观测间隔 {np.array2string(intervals, precision=6)}")
    for run in golden.runs:
        finite = np.isfinite(run.t)
        recomputed = run_position_error_km(golden, run)
        difference = (
            float(np.max(np.abs(recomputed - run.err_km[finite]))) if finite.any() else math.nan
        )
        divergence = first_divergence_index(run)
        print(
            f"{run.tag}: {int(finite.sum())} 个有限历元，误差列复算最大差 "
            f"{difference:.3e} km，首个超阈值下标 {divergence}，"
            f"参照数据发散标志 {run.diverged}"
        )
    print("EPH/PARAM 历元行与 qiao 的传播器和测站几何耦合，本脚本不重放闭环状态与协方差。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
