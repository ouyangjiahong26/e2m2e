//! 微分代数（DACE 截断 Taylor 多项式）原语的 PyO3 绑定（issue #784）。
//!
//! 分层自下而上依次是 dace-rs（数值实现）、e2m2e-da（生命周期与 panic 边界约定）、
//! 本模块（PyO3 绑定）、Python。原语面刻意最小：上下文管理、多项式
//! 算术与初等函数、系数读写、求值与编译求值、范数/包围、映射求逆。
//! 领域编排留在 algorithm 层，不进 Facade 工具面。
//!
//! 例外是 ``da_ads_split``：上游 0.2.0 的 ADS（自动域分裂）驱动器薄封装
//! （issue #787）。调用方给变量盒、映射回调与分裂配置，递归分裂全部在
//! Rust 内完成。分裂判据与驱动本体在上游 ``dace_rs::ads``，本模块只做参数
//! 校验、GIL 边界与回调异常原样传递，不重实现判据。

use e2m2e_da::ads::{
    split as ads_split, AdsConfig as AdsConfigCore, AdsLeaf as AdsLeafCore,
    AdsResult as AdsResultCore, ToleranceKind,
};
use e2m2e_da::{
    catch_da_panic, cos, exp, log, sin, sqrt, tan, CompiledDa as CompiledDaCore, Da as DaCore,
    DaVector, DaceError, Interval, NormType,
};
use parking_lot::Mutex;
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

/// 把 [`DaceError`] 翻译为 Python ``RuntimeError``（运算期错误统一出口）。
fn da_err(e: DaceError) -> PyErr {
    PyRuntimeError::new_err(format!("DA 运算失败: {e}"))
}

/// 执行可能 panic 的 DA 运算并包装为 pyclass。
fn da_binop(op: impl FnOnce() -> DaCore) -> PyResult<Da> {
    catch_da_panic(op).map(Da::from_core).map_err(da_err)
}

/// 二元运算的双操作数：Python 侧 ``Da + Da`` 与 ``Da + float`` 双向可用。
enum DaOperand {
    Num(f64),
    Poly(DaCore),
}

impl<'py> pyo3::FromPyObject<'py> for DaOperand {
    fn extract_bound(ob: &pyo3::Bound<'py, pyo3::PyAny>) -> PyResult<Self> {
        if let Ok(f) = ob.extract::<f64>() {
            Ok(Self::Num(f))
        } else {
            Ok(Self::Poly(ob.extract::<PyRef<'_, Da>>()?.inner.clone()))
        }
    }
}

/// 截断 Taylor 多项式（上游 ``dace_rs::Da``）。
///
/// 禁止裸构造：只能经 ``Da.constant`` / ``Da.variable`` 工厂创建，且必须
/// 先 ``da_init_py`` 初始化上下文。不要跨 ``da_init_py`` 代次混用对象
/// （新旧代次对象混算报 code 1003，见 e2m2e-da crate 文档）。
#[derive(Clone)]
#[pyclass(name = "Da")]
pub struct Da {
    inner: DaCore,
}

impl Da {
    fn from_core(inner: DaCore) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl Da {
    /// 常数多项式（需已初始化 DA 上下文）。
    #[staticmethod]
    pub fn constant(c: f64) -> PyResult<Da> {
        da_binop(|| DaCore::constant(c))
    }

    /// 第 ``idx`` 个独立变量（1-based，超界返回零多项式并告警）。
    #[staticmethod]
    pub fn variable(idx: u32) -> PyResult<Da> {
        da_binop(|| DaCore::variable(idx))
    }

    fn __add__(&self, other: DaOperand) -> PyResult<Da> {
        da_binop(|| match other {
            DaOperand::Num(f) => self.inner.clone() + f,
            DaOperand::Poly(p) => self.inner.clone() + p,
        })
    }

    fn __radd__(&self, lhs: DaOperand) -> PyResult<Da> {
        da_binop(|| match lhs {
            DaOperand::Num(f) => f + self.inner.clone(),
            DaOperand::Poly(p) => p + self.inner.clone(),
        })
    }

    fn __sub__(&self, other: DaOperand) -> PyResult<Da> {
        da_binop(|| match other {
            DaOperand::Num(f) => self.inner.clone() - f,
            DaOperand::Poly(p) => self.inner.clone() - p,
        })
    }

    fn __rsub__(&self, lhs: DaOperand) -> PyResult<Da> {
        da_binop(|| match lhs {
            DaOperand::Num(f) => f - self.inner.clone(),
            DaOperand::Poly(p) => p - self.inner.clone(),
        })
    }

    fn __mul__(&self, other: DaOperand) -> PyResult<Da> {
        da_binop(|| match other {
            DaOperand::Num(f) => self.inner.clone() * f,
            DaOperand::Poly(p) => self.inner.clone() * p,
        })
    }

    fn __rmul__(&self, lhs: DaOperand) -> PyResult<Da> {
        da_binop(|| match lhs {
            DaOperand::Num(f) => f * self.inner.clone(),
            DaOperand::Poly(p) => p * self.inner.clone(),
        })
    }

    fn __truediv__(&self, other: DaOperand) -> PyResult<Da> {
        da_binop(|| match other {
            DaOperand::Num(f) => self.inner.clone() / f,
            DaOperand::Poly(p) => self.inner.clone() / p,
        })
    }

    fn __rtruediv__(&self, lhs: DaOperand) -> PyResult<Da> {
        da_binop(|| match lhs {
            DaOperand::Num(f) => f / self.inner.clone(),
            DaOperand::Poly(p) => p / self.inner.clone(),
        })
    }

    fn __neg__(&self) -> PyResult<Da> {
        da_binop(|| -self.inner.clone())
    }

    /// 正弦（常数部分经初等函数复合展开到截断阶）。
    pub fn sin(&self) -> PyResult<Da> {
        da_binop(|| sin(&self.inner))
    }

    /// 余弦。
    pub fn cos(&self) -> PyResult<Da> {
        da_binop(|| cos(&self.inner))
    }

    /// 正切（常数部分余弦为零时报 649）。
    pub fn tan(&self) -> PyResult<Da> {
        da_binop(|| tan(&self.inner))
    }

    /// 指数。
    pub fn exp(&self) -> PyResult<Da> {
        da_binop(|| exp(&self.inner))
    }

    /// 自然对数（常数部分非正时报 647）。
    pub fn log(&self) -> PyResult<Da> {
        da_binop(|| log(&self.inner))
    }

    /// 平方根（负常数部分报 645）。
    pub fn sqrt(&self) -> PyResult<Da> {
        da_binop(|| sqrt(&self.inner))
    }

    /// 整数幂。
    pub fn powi(&self, np: i32) -> PyResult<Da> {
        da_binop(|| self.inner.powi(np))
    }

    /// 实数幂（非整数幂的负常数部分报 643）。
    pub fn powf(&self, p: f64) -> PyResult<Da> {
        da_binop(|| self.inner.powf(p))
    }

    /// 常数部分（无该单项式时为 0.0）。
    pub fn cons(&self) -> f64 {
        self.inner.cons()
    }

    /// 线性系数，每变量一个。
    pub fn linear(&self) -> Vec<f64> {
        self.inner.linear()
    }

    /// 指数向量 ``jj`` 对应单项式的系数（缺项返回 0.0）。
    pub fn coefficient(&self, jj: Vec<u32>) -> f64 {
        self.inner.get_coefficient(&jj)
    }

    /// 设置指数向量 ``jj`` 对应单项式的系数（``|c| <= epsilon`` 时删除该项）。
    pub fn set_coefficient(&mut self, jj: Vec<u32>, c: f64) -> PyResult<()> {
        catch_da_panic(|| self.inner.set_coefficient(&jj, c)).map_err(da_err)
    }

    /// 全部存储单项式 ``([指数向量], 系数)`` 列表。
    pub fn monomials(&self) -> Vec<(Vec<u32>, f64)> {
        self.inner.iter_monomials().map(|m| (m.jj, m.c)).collect()
    }

    /// 存储的非零单项式个数。
    pub fn term_count(&self) -> usize {
        self.inner.size()
    }

    /// 在给定点求值（返回标量）。
    pub fn eval(&self, args: Vec<f64>) -> PyResult<f64> {
        catch_da_panic(|| self.inner.eval(&args)).map_err(da_err)
    }

    /// 系数最大绝对值（无穷范数）。
    pub fn norm_inf(&self) -> f64 {
        self.inner.norm(NormType::Infinity)
    }

    /// 系数绝对值之和（1 范数）。
    pub fn norm_one(&self) -> f64 {
        self.inner.norm(NormType::One)
    }

    /// 系数的 p 向量范数（要求 ``p >= 2``，p = 2 为欧氏范数）。
    pub fn norm_power(&self, p: u32) -> PyResult<f64> {
        if p < 2 {
            return Err(PyValueError::new_err("norm_power 需要指数 p >= 2"));
        }
        Ok(self.inner.norm(NormType::Power(p)))
    }

    /// 域 ``[-1,1]^nv`` 上的保守包围 ``(lo, hi)``。
    pub fn bound(&self) -> (f64, f64) {
        let iv = self.inner.bound();
        (iv.lo, iv.hi)
    }

    /// 编译为可复用 Horner 求值树。
    pub fn compile(&self) -> CompiledDa {
        CompiledDa::from_core(self.inner.compile())
    }

    fn __repr__(&self) -> String {
        format!(
            "Da(cons={}, terms={})",
            self.inner.cons(),
            self.inner.size()
        )
    }
}

/// 共享 Horner 求值树（上游 ``dace_rs::CompiledDa``），可对多个分量
/// 一次性重复求值。
#[pyclass(name = "CompiledDa", frozen)]
pub struct CompiledDa {
    /// 分量个数。
    #[pyo3(get)]
    pub dim: u32,
    /// 树的最大阶。
    #[pyo3(get)]
    pub ord: u32,
    /// 使用的变量数。
    #[pyo3(get)]
    pub vars: u32,
    /// 树的节点数（含根）。
    #[pyo3(get)]
    pub terms: u32,
    inner: CompiledDaCore,
}

impl CompiledDa {
    fn from_core(core: CompiledDaCore) -> Self {
        Self {
            dim: core.dim,
            ord: core.ord,
            vars: core.vars,
            terms: core.terms,
            inner: core,
        }
    }
}

#[pymethods]
impl CompiledDa {
    /// 把多个同上下文 ``Da`` 编译为一棵共享求值树（混上下文报 1003）。
    #[staticmethod]
    pub fn from_das(py: Python<'_>, das: Vec<pyo3::Py<Da>>) -> PyResult<Self> {
        let cores: Vec<DaCore> = das.iter().map(|d| d.borrow(py).inner.clone()).collect();
        let core = catch_da_panic(|| CompiledDaCore::from_das(&cores)).map_err(da_err)?;
        Ok(Self::from_core(core))
    }

    /// 在给定点求值，返回每个分量的值。
    pub fn eval(&self, args: Vec<f64>) -> PyResult<Vec<f64>> {
        catch_da_panic(|| self.inner.eval(&args)).map_err(da_err)
    }
}

/// 初始化 DA 上下文（阶数 ``order``、变量数 ``nvars``），可重复调用。
///
/// 低于 1 的参数被上游 clamp 到 1 并告警。编码表超出 32 位索引空间时
/// 返回 ``ValueError``（失败后旧上下文仍有效）。
#[pyfunction]
pub fn da_init_py(order: u32, nvars: u32) -> PyResult<()> {
    e2m2e_da::init(order, nvars).map_err(|e| PyValueError::new_err(format!("DA 初始化失败: {e}")))
}

/// DA 上下文是否已在当前进程初始化。
#[pyfunction]
pub fn da_initialized_py() -> bool {
    e2m2e_da::initialized()
}

/// 当前线程的截断阶（未初始化报 RuntimeError）。
#[pyfunction]
pub fn da_truncation_order_py() -> PyResult<u32> {
    catch_da_panic(e2m2e_da::truncation_order).map_err(da_err)
}

/// 设置当前线程的截断阶（clamp 到 ``[1, 阶数]``），返回旧值。
#[pyfunction]
pub fn da_set_truncation_order_py(order: u32) -> PyResult<u32> {
    catch_da_panic(|| e2m2e_da::set_truncation_order(order)).map_err(da_err)
}

/// 多项式映射求逆：求 ``das`` 的复合逆（要求维数 <= 变量数、线性部分非奇异）。
///
/// 内部按递增截断阶迭代，返回前恢复原截断阶。奇异报 642、维数超限报
/// 165、未初始化报 1003，均映射为 ``RuntimeError``。
#[pyfunction]
pub fn da_vector_invert_py(py: Python<'_>, das: Vec<pyo3::Py<Da>>) -> PyResult<Vec<Da>> {
    let cores: Vec<DaCore> = das.iter().map(|d| d.borrow(py).inner.clone()).collect();
    let inverted = catch_da_panic(|| cores.invert()).map_err(da_err)?;
    Ok(inverted.into_iter().map(Da::from_core).collect())
}

/// ADS 分裂的一片叶子：子盒几何、子盒上的重展开多项式、逐分量包围与达标标记。
///
/// 由 [`da_ads_split`] 返回，禁止裸构造。``values`` 是映射在该子盒单位变量
/// 上的重展开多项式（``x_i = c_i + h_i * variable(i+1)``）。``bounds`` 逐
/// 输出分量给出子盒上的保守包围 ``(lo, hi)``，处理方式与 ``Da.bound`` 相同。
#[derive(Clone)]
#[pyclass(name = "AdsLeaf", frozen)]
pub struct AdsLeaf {
    /// 子盒中心，每变量一项。
    #[pyo3(get)]
    pub center: Vec<f64>,
    /// 子盒半宽，每变量一项。
    #[pyo3(get)]
    pub half_width: Vec<f64>,
    /// 映射在该子盒上的重展开多项式。
    #[pyo3(get)]
    pub values: Vec<Da>,
    /// 逐输出分量的保守包围 ``(lo, hi)``。
    #[pyo3(get)]
    pub bounds: Vec<(f64, f64)>,
    /// 目标分量是否全部满足容差（预算或方向上限触顶的叶子为 False，显式可见）。
    #[pyo3(get)]
    pub met: bool,
}

impl AdsLeaf {
    fn from_core(core: AdsLeafCore) -> Self {
        Self {
            center: core.center,
            half_width: core.half_width,
            values: core.values.into_iter().map(Da::from_core).collect(),
            bounds: core.bounds.into_iter().map(|iv| (iv.lo, iv.hi)).collect(),
            met: core.met,
        }
    }
}

/// 一次 ADS 分裂的结果：确定性叶序的叶子列表、每变量二分次数与达标叶数。
#[pyclass(name = "AdsResult", frozen)]
pub struct AdsResult {
    /// 叶子列表，下半盒优先的深度优先确定性顺序。
    #[pyo3(get)]
    pub leaves: Vec<AdsLeaf>,
    /// 每个变量被二分的次数。
    #[pyo3(get)]
    pub splits_per_var: Vec<u32>,
    /// 目标分量全部满足容差的叶子数。
    #[pyo3(get)]
    pub met_leaves: usize,
}

impl AdsResult {
    fn from_core(core: AdsResultCore) -> Self {
        Self {
            leaves: core.leaves.into_iter().map(AdsLeaf::from_core).collect(),
            splits_per_var: core.splits_per_var,
            met_leaves: core.met_leaves,
        }
    }
}

/// 在 GIL 内调用 Python 映射回调并取回多项式向量。
///
/// 回调异常（非 callable、返回类型错等）原样上抛，由调用方暂存、待驱动器
/// 返回后重抛。异常类别不在此翻译。
fn call_map(py: Python<'_>, cb: &Py<PyAny>, inputs: &[DaCore]) -> PyResult<Vec<DaCore>> {
    let py_inputs: Vec<Py<Da>> = inputs
        .iter()
        .map(|d| Py::new(py, Da::from_core(d.clone())))
        .collect::<PyResult<Vec<Py<Da>>>>()?;
    let out = cb.call(py, (py_inputs,), None)?;
    let das: Vec<Py<Da>> = out.extract(py)?;
    Ok(das.iter().map(|d| d.borrow(py).inner.clone()).collect())
}

/// 自动域分裂（ADS）：把 ``func`` 在 ``domain`` 上递归二分并逐子盒重展开，
/// 直到目标分量的多项式包围宽度满足容差（dace-rs 0.2.0 的 ``ads::split``
/// 驱动器薄封装，issue #787）。
///
/// # 参数
///
/// - ``func``：映射回调。收到已代换到当前子盒的 ``Da`` 列表
///   （``x_i = c_i + h_i * variable(i+1)``），必须由这些输入构造输出并返回
///   ``Da`` 列表。返回空列表报 ``RuntimeError``（code 650）。
/// - ``domain``：每变量一个 ``(lo, hi)`` 区间，须非空且 ``lo <= hi``。
/// - ``tolerances``：逐目标分量的容差，正有限，必填。
/// - ``tolerance_kind``：``absolute``（缺省）判据 ``hi - lo <= tol``。
///   ``relative`` 判据 ``hi - lo <= tol * max(|lo|, |hi|)``。
/// - ``targets``：容差作用的输出分量下标。``None`` 或空列表为全部分量，
///   非空给定时长度须与 ``tolerances`` 一致（空列表的逐分量对齐由上游
///   按实际输出数校验）。
/// - ``max_splits_per_var``：每方向二分上限（缺省 32），``0`` 禁止分裂。
/// - ``max_leaves``：总叶子预算（缺省 1024），含未达标叶子。
///
/// 缺省值与上游 ``AdsConfig::default()`` 一致（1e-8 绝对容差只是上游缺省的
/// 起点，本封装仍要求显式给 ``tolerances``）。
///
/// # 回调约定与并发
///
/// 回调收到的 ``Da`` 是子盒单位变量上的多项式，不是原始域变量。输出须由
/// 这些输入构造，驱动器据其包围宽度决定继续分裂或收叶。驱动期间释放 GIL
/// （``allow_threads``），每次子盒重展开回调时重新获取。回调抛出的 Python
/// 异常原样传递（暂存并在分裂结束后重抛，类别不吞），出错时驱动器内部以
/// 输入克隆作哑结果走完递归，最终结果随后丢弃。
///
/// # 返回保证
///
/// 叶子顺序确定性：下半盒优先的深度优先遍历，方向平局取最小变量下标，
/// 相同输入给相同结果。预算或方向上限触顶的叶子 ``met=False`` 显式可见，
/// 不谎报达标。上游运算期错误（code 650 等）经 panic 边界映射为
/// ``RuntimeError``，处理方式与 ``da_vector_invert_py`` 相同。
// Python 可见参数 7 个（py token 由 pyo3 注入），沿用仓库既有 allow。
#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(signature = (func, domain, tolerances, tolerance_kind = "absolute", targets = None, max_splits_per_var = 32, max_leaves = 1024))]
pub fn da_ads_split(
    py: Python<'_>,
    func: Py<PyAny>,
    domain: Vec<(f64, f64)>,
    tolerances: Vec<f64>,
    tolerance_kind: &str,
    targets: Option<Vec<usize>>,
    max_splits_per_var: u32,
    max_leaves: usize,
) -> PyResult<AdsResult> {
    if domain.is_empty() {
        return Err(PyValueError::new_err(
            "da_ads_split: domain 至少需要一个 (lo, hi) 区间",
        ));
    }
    for (i, &(lo, hi)) in domain.iter().enumerate() {
        if lo.is_nan() || hi.is_nan() || lo > hi {
            return Err(PyValueError::new_err(format!(
                "da_ads_split: 第 {i} 个区间无效（lo > hi 或 NaN 端点），收到 ({lo}, {hi})"
            )));
        }
    }
    if tolerances.is_empty() {
        return Err(PyValueError::new_err(
            "da_ads_split: tolerances 至少需要一个正的有限容差",
        ));
    }
    for (i, &tol) in tolerances.iter().enumerate() {
        if !tol.is_finite() || tol <= 0.0 {
            return Err(PyValueError::new_err(format!(
                "da_ads_split: 第 {i} 个容差无效，收到 {tol}，须为正的有限值"
            )));
        }
    }
    let kind = match tolerance_kind {
        "absolute" => ToleranceKind::Absolute,
        "relative" => ToleranceKind::Relative,
        other => {
            return Err(PyValueError::new_err(format!(
                "da_ads_split: tolerance_kind 只接受 absolute 或 relative，收到 {other}"
            )))
        }
    };
    if let Some(t) = &targets {
        if !t.is_empty() && t.len() != tolerances.len() {
            return Err(PyValueError::new_err(format!(
                "da_ads_split: targets 长度 {} 与 tolerances 长度 {} 不一致",
                t.len(),
                tolerances.len()
            )));
        }
    }
    if max_leaves == 0 {
        return Err(PyValueError::new_err("da_ads_split: max_leaves 必须为正"));
    }

    let config = AdsConfigCore {
        tolerances,
        tolerance_kind: kind,
        targets: targets.unwrap_or_default(),
        max_splits_per_var,
        max_leaves,
    };
    let domain_iv: Vec<Interval> = domain.iter().map(|&(lo, hi)| Interval { lo, hi }).collect();
    // 回调异常暂存：出错时给驱动器返回输入克隆作哑结果（分量数与输入一致，
    // 不会 panic），驱动器照常走完递归。结果随后丢弃、异常原样重抛。
    let err: Mutex<Option<PyErr>> = Mutex::new(None);
    let cb = func.clone_ref(py);
    let core = catch_da_panic(|| {
        py.allow_threads(|| {
            ads_split(
                |inputs: &[DaCore]| {
                    Python::with_gil(|py| match call_map(py, &cb, inputs) {
                        Ok(cores) => cores,
                        Err(e) => {
                            *err.lock() = Some(e);
                            inputs.to_vec()
                        }
                    })
                },
                &domain_iv,
                &config,
            )
        })
    })
    .map_err(da_err)?;
    if let Some(e) = err.into_inner() {
        return Err(e);
    }
    Ok(AdsResult::from_core(core))
}

/// Python 接口：CR3BP 多项式流传播（issue #786，ADR 0059）。
///
/// 初值六分量偏差作为 DA 变量（变量 1..=6），固定步长 RK4 在 DA 算术下
/// 积分。各求值时刻的状态为初值偏差的 ``order`` 阶截断 Taylor 多项式。
/// DA 上下文由调用方先 ``da_init_py(order, 6)`` 初始化（阶数上限 >=
/// ``order``、变量数 >= 6），内核临时切换截断阶并在返回前恢复旧值。
///
/// # 参数
/// - ``mu``：质量参数 mu（无量纲，正有限值）。
/// - ``t_span``：传播区间 ``(t0, t_end)``，两端为不同有限值。
/// - ``t_eval``：求值时刻，沿 t_span 方向严格单调且落在闭区间内。
/// - ``initial_state``：名义初值 6 维。
/// - ``order``：截断阶，取 1..=当前上下文阶数。
/// - ``step``：RK4 步长模长，正有限值。
/// - ``thrust``：会合系段常值连续推力加速度三分量，CR3BP 无量纲加速度单位，
///   缺省 ``None`` 等价于零向量。给定时长度必须为 3 且各分量有限。零推力
///   调用的结果与无推力内核逐位一致。
///
/// # 返回
/// Python dict：``{"times": [...], "states": [[6], ...],
/// "flows": [[Da × 6], ...], "n_steps": int}``。
///
/// # 错误
/// 前置条件/参数错误抛 ``ValueError``。传播期 DA 运算失败抛
/// ``RuntimeError``。DA 版 EOM 不设最小距离钳制，近碰撞轨迹表现为
/// DA 域错误（定义差异见 ``e2m2e-dyn::polynomial_flow`` 模块文档）。
#[pyfunction]
#[pyo3(signature = (mu, t_span, t_eval, initial_state, order, step, thrust = None))]
#[allow(clippy::too_many_arguments)]
pub fn propagate_cr3bp_da_py(
    mu: f64,
    t_span: (f64, f64),
    t_eval: Vec<f64>,
    initial_state: Vec<f64>,
    order: u32,
    step: f64,
    thrust: Option<Vec<f64>>,
    py: Python<'_>,
) -> PyResult<PyObject> {
    use e2m2e_dyn::polynomial_flow::{propagate_cr3bp_da_with_thrust, DaFlowError};
    use pyo3::types::PyDict;

    if initial_state.len() != 6 {
        return Err(PyValueError::new_err(format!(
            "initial_state must have length 6, got {}",
            initial_state.len()
        )));
    }
    if t_eval.is_empty() {
        return Err(PyValueError::new_err("t_eval must not be empty"));
    }
    let mut state0 = [0.0_f64; 6];
    state0.copy_from_slice(&initial_state);
    let thrust_accel: [f64; 3] = match thrust {
        None => [0.0; 3],
        Some(components) => {
            if components.len() != 3 {
                return Err(PyValueError::new_err(format!(
                    "thrust must have length 3, got {}",
                    components.len()
                )));
            }
            if !components.iter().all(|c| c.is_finite()) {
                return Err(PyValueError::new_err(format!(
                    "thrust components must be finite, got {components:?}"
                )));
            }
            [components[0], components[1], components[2]]
        }
    };

    // 释 GIL 段 = DA 传播主循环。DA 上下文是进程级、截断阶线程局部，
    // allow_threads 不换线程，闭包内无 Python 对象。
    let result = py
        .allow_threads(|| {
            propagate_cr3bp_da_with_thrust(mu, t_span, &t_eval, &state0, order, step, &thrust_accel)
        })
        .map_err(|e| match e {
            DaFlowError::Context(msg) => PyValueError::new_err(msg),
            DaFlowError::Runtime(msg) => {
                PyRuntimeError::new_err(format!("CR3BP DA propagation failed: {msg}"))
            }
        })?;

    let flows: Vec<Vec<Da>> = result
        .flows
        .into_iter()
        .map(|v| v.into_iter().map(Da::from_core).collect())
        .collect();
    let dict = PyDict::new(py);
    dict.set_item("times", result.times)?;
    dict.set_item("states", result.states)?;
    dict.set_item("flows", flows)?;
    dict.set_item("n_steps", result.n_steps)?;
    Ok(dict.into())
}

/// 由 Python 可见的制图参数构造地心宿命 DA 配置。
#[allow(clippy::too_many_arguments)]
fn fate_da_config(
    earth_gm: f64,
    moon_gm: f64,
    moon_elements: Vec<f64>,
    sun_gm: f64,
    sun_elements: Option<Vec<f64>>,
    earth_radius_km: f64,
    moon_radius_km: f64,
    hill_earth_km: f64,
    hill_moon_km: f64,
    span_s: f64,
) -> PyResult<e2m2e_dyn::fate_da::FateDaConfig> {
    let map = super::three_body::fate_map_config(
        earth_gm,
        moon_gm,
        moon_elements,
        sun_gm,
        sun_elements,
        earth_radius_km,
        moon_radius_km,
        hill_earth_km,
        hill_moon_km,
        span_s,
        false,
        2,
    )?;
    Ok(e2m2e_dyn::fate_da::FateDaConfig::from(&map))
}

/// 把 DA 流错误翻译为 Python 异常：Context 对应 ValueError，Runtime 对应 RuntimeError。
fn fate_da_err(prefix: &str, e: e2m2e_dyn::polynomial_flow::DaFlowError) -> PyErr {
    use e2m2e_dyn::polynomial_flow::DaFlowError;
    match e {
        DaFlowError::Context(msg) => PyValueError::new_err(msg),
        DaFlowError::Runtime(msg) => PyRuntimeError::new_err(format!("{prefix}: {msg}")),
    }
}

/// 单个判据包围转成 Python dict（lo、hi、status）。
fn criterion_to_py(
    py: Python<'_>,
    bound: e2m2e_dyn::fate_da::CriterionBound,
) -> PyResult<PyObject> {
    let dict = PyDict::new(py);
    dict.set_item("lo", bound.lo)?;
    dict.set_item("hi", bound.hi)?;
    dict.set_item("status", bound.status.as_str())?;
    Ok(dict.into())
}

/// 校验并解析格半宽（6 维，有限非负）。
fn parse_half_widths(cell_half_widths: Option<Vec<f64>>) -> PyResult<Option<[f64; 6]>> {
    match cell_half_widths {
        None => Ok(None),
        Some(values) => {
            if values.len() != 6 {
                return Err(PyValueError::new_err(format!(
                    "cell_half_widths must have length 6, got {}",
                    values.len()
                )));
            }
            if !values.iter().all(|h| h.is_finite() && *h >= 0.0) {
                return Err(PyValueError::new_err(
                    "cell_half_widths components must be finite non-negative values",
                ));
            }
            let mut widths = [0.0_f64; 6];
            widths.copy_from_slice(&values);
            Ok(Some(widths))
        }
    }
}

/// Python 接口：地心 EM/EMS 宿命的 DA 多项式流传播（issue #826，ADR 0059）。
///
/// 以格心初值的六分量偏差为 DA 变量，固定步长 RK4 在 DA 算术下积分
/// 状态、切向量与 MEGNO 累加量。各求值时刻返回状态、MEGNO 瞬时值与
/// 均值多项式，可经 ``Da.eval`` 或 ``CompiledDa`` 在格内任意偏差处求值。
///
/// # 参数
/// - 前十个参数与 ``propagate_geocentric_fate_map_py`` 的制图配置同名同义，
///   但 ``stop_on_terminal``、``n_out`` 与 ``hill_moon_km`` 不适用：DA 流总
///   积分满窗，也不输出月 Hill 进入计数。
/// - ``t_eval``：求值时刻序列，严格递增且落在 ``[0, span_s]``。
/// - ``initial_state``：格心 6 维地心惯性系初态（km / km/s）。
/// - ``order``：截断阶，取 1..=当前 DA 上下文阶数。
/// - ``step``：RK4 步长模长（s），正有限值。
/// - ``cell_half_widths``：可选格半宽 6 维，给定时额外返回逐求值时刻的
///   判据保守包围。
///
/// # 返回
/// Python dict：``{"times", "states", "flows", "megno", "megno_mean",
/// "n_steps", "cell"}``。``cell`` 为 None 或逐时刻
/// ``{"reentry": {"lo", "hi", "status"}, "impact": ..., "escape": ...}``。
///
/// # 错误
/// 前置条件/参数错误抛 ``ValueError``。传播期 DA 运算失败抛
/// ``RuntimeError``。
#[pyfunction]
#[pyo3(signature = (earth_gm, moon_gm, moon_elements, sun_gm, sun_elements, earth_radius_km, moon_radius_km, hill_earth_km, hill_moon_km, span_s, t_eval, initial_state, order, step, cell_half_widths = None))]
#[allow(clippy::too_many_arguments)]
pub fn propagate_geocentric_fate_da_py(
    earth_gm: f64,
    moon_gm: f64,
    moon_elements: Vec<f64>,
    sun_gm: f64,
    sun_elements: Option<Vec<f64>>,
    earth_radius_km: f64,
    moon_radius_km: f64,
    hill_earth_km: f64,
    hill_moon_km: f64,
    span_s: f64,
    t_eval: Vec<f64>,
    initial_state: Vec<f64>,
    order: u32,
    step: f64,
    cell_half_widths: Option<Vec<f64>>,
    py: Python<'_>,
) -> PyResult<PyObject> {
    use e2m2e_dyn::fate_da::{fate_da_cell_bounds, propagate_geocentric_fate_da};

    if initial_state.len() != 6 {
        return Err(PyValueError::new_err(format!(
            "initial_state must have length 6, got {}",
            initial_state.len()
        )));
    }
    let config = fate_da_config(
        earth_gm,
        moon_gm,
        moon_elements,
        sun_gm,
        sun_elements,
        earth_radius_km,
        moon_radius_km,
        hill_earth_km,
        hill_moon_km,
        span_s,
    )?;
    let half_widths = parse_half_widths(cell_half_widths)?;
    let mut state0 = [0.0_f64; 6];
    state0.copy_from_slice(&initial_state);

    let (result, cell) = py
        .allow_threads(|| {
            let result = propagate_geocentric_fate_da(&config, &t_eval, &state0, order, step)?;
            let cell = match half_widths {
                Some(widths) => Some(fate_da_cell_bounds(
                    &config,
                    &result.times,
                    &result.flows,
                    &widths,
                    order,
                )?),
                None => None,
            };
            Ok::<_, e2m2e_dyn::polynomial_flow::DaFlowError>((result, cell))
        })
        .map_err(|e| fate_da_err("geocentric fate DA propagation failed", e))?;

    fate_da_result_to_py(py, result, cell)
}

/// 把 DA 传播结果转成 Python dict（传播入口共用）。
fn fate_da_result_to_py(
    py: Python<'_>,
    result: e2m2e_dyn::fate_da::FateDaResult,
    cell: Option<Vec<e2m2e_dyn::fate_da::FateCellSample>>,
) -> PyResult<PyObject> {
    let flows: Vec<Vec<Da>> = result
        .flows
        .into_iter()
        .map(|row| row.into_iter().map(Da::from_core).collect())
        .collect();
    let megno: Vec<Da> = result.megno.into_iter().map(Da::from_core).collect();
    let megno_mean: Vec<Da> = result.megno_mean.into_iter().map(Da::from_core).collect();

    let cell_py = match cell {
        None => py.None(),
        Some(samples) => {
            let list = PyList::empty(py);
            for sample in samples {
                let dict = PyDict::new(py);
                dict.set_item("reentry", criterion_to_py(py, sample.reentry)?)?;
                dict.set_item("impact", criterion_to_py(py, sample.impact)?)?;
                dict.set_item("escape", criterion_to_py(py, sample.escape)?)?;
                list.append(dict)?;
            }
            list.into()
        }
    };

    let dict = PyDict::new(py);
    dict.set_item("times", result.times)?;
    dict.set_item("states", result.states)?;
    dict.set_item("flows", flows)?;
    dict.set_item("megno", megno)?;
    dict.set_item("megno_mean", megno_mean)?;
    dict.set_item("n_steps", result.n_steps)?;
    dict.set_item("cell", cell_py)?;
    Ok(dict.into())
}

/// Python 接口：由调用方多项式初值出发的地心宿命 DA 多项式流（issue #788）。
///
/// 状态六分量直接取 ``initial_state`` 的多项式，变量含义与个数由调用方
/// 决定（制图路径用 (a, e) 两变量）。切向量与 MEGNO 累加量取常数初值，
/// 不额外占用变量。事件序列、截断阶管理与返回约定同
/// ``propagate_geocentric_fate_da_py``，但不返回格内判据包围。
///
/// # 参数
/// - 前十个参数为制图配置，含义同 ``propagate_geocentric_fate_map_py``。
/// - ``t_eval``：求值时刻序列，严格递增且落在 ``[0, span_s]``。
/// - ``initial_state``：六个 ``Da``，状态六分量在调用方变量上的多项式。
/// - ``order``：截断阶，取 1..=当前 DA 上下文阶数。
/// - ``step``：RK4 步长模长（s），正有限值。
///
/// # 返回
/// Python dict：``{"times", "states", "flows", "megno", "megno_mean",
/// "n_steps", "cell": None}``。
///
/// # 错误
/// 前置条件/参数错误抛 ``ValueError``。传播期 DA 运算失败抛
/// ``RuntimeError``。
#[pyfunction]
#[pyo3(signature = (earth_gm, moon_gm, moon_elements, sun_gm, sun_elements, earth_radius_km, moon_radius_km, hill_earth_km, hill_moon_km, span_s, t_eval, initial_state, order, step))]
#[allow(clippy::too_many_arguments)]
pub fn propagate_geocentric_fate_da_with_initial_py(
    earth_gm: f64,
    moon_gm: f64,
    moon_elements: Vec<f64>,
    sun_gm: f64,
    sun_elements: Option<Vec<f64>>,
    earth_radius_km: f64,
    moon_radius_km: f64,
    hill_earth_km: f64,
    hill_moon_km: f64,
    span_s: f64,
    t_eval: Vec<f64>,
    initial_state: Vec<Py<Da>>,
    order: u32,
    step: f64,
    py: Python<'_>,
) -> PyResult<PyObject> {
    use e2m2e_dyn::fate_da::propagate_geocentric_fate_da_with_initial;

    if initial_state.len() != 6 {
        return Err(PyValueError::new_err(format!(
            "initial_state must have length 6, got {}",
            initial_state.len()
        )));
    }
    let config = fate_da_config(
        earth_gm,
        moon_gm,
        moon_elements,
        sun_gm,
        sun_elements,
        earth_radius_km,
        moon_radius_km,
        hill_earth_km,
        hill_moon_km,
        span_s,
    )?;
    let state0: [DaCore; 6] = std::array::from_fn(|i| initial_state[i].borrow(py).inner.clone());

    let result = py
        .allow_threads(|| {
            propagate_geocentric_fate_da_with_initial(&config, &t_eval, &state0, order, step)
        })
        .map_err(|e| fate_da_err("geocentric fate DA propagation failed", e))?;

    fate_da_result_to_py(py, result, None)
}

/// Python 接口：逐求值时刻的再入、撞月、逃逸判据函数多项式（issue #788）。
///
/// 返回列表 ``[[g_reentry, g_impact, g_escape], ...]``，每个元素对应
/// ``times`` 的一个时刻。多项式与 ``flows`` 在同一组 DA 变量上，可直接作为
/// ``da_ads_split`` 的目标分量，或经 ``Da.bound`` 取单位盒包围。
///
/// # 参数
/// - 前九个参数为制图配置。``hill_moon_km`` 不参与判据。
/// - ``times`` / ``flows``：DA 流传播的返回项。
/// - ``order``：构造 ``flows`` 时的截断阶。
///
/// # 错误
/// 参数或长度错误抛 ``ValueError``。DA 运算失败抛 ``RuntimeError``。
#[pyfunction]
#[pyo3(signature = (earth_gm, moon_gm, moon_elements, sun_gm, sun_elements, earth_radius_km, moon_radius_km, hill_earth_km, hill_moon_km, times, flows, order))]
#[allow(clippy::too_many_arguments)]
pub fn geocentric_fate_criteria_py(
    earth_gm: f64,
    moon_gm: f64,
    moon_elements: Vec<f64>,
    sun_gm: f64,
    sun_elements: Option<Vec<f64>>,
    earth_radius_km: f64,
    moon_radius_km: f64,
    hill_earth_km: f64,
    hill_moon_km: f64,
    times: Vec<f64>,
    flows: Vec<Vec<Py<Da>>>,
    order: u32,
    py: Python<'_>,
) -> PyResult<Vec<Vec<Da>>> {
    use e2m2e_dyn::fate_da::fate_da_criterion_polys;

    let config = fate_da_config(
        earth_gm,
        moon_gm,
        moon_elements,
        sun_gm,
        sun_elements,
        earth_radius_km,
        moon_radius_km,
        hill_earth_km,
        hill_moon_km,
        // 判据多项式的构造不积分，跨度不参与。
        0.0,
    )?;
    let flow_cores: Vec<Vec<DaCore>> = flows
        .iter()
        .map(|row| {
            row.iter()
                .map(|poly| poly.borrow(py).inner.clone())
                .collect()
        })
        .collect();

    let polys = py
        .allow_threads(|| fate_da_criterion_polys(&config, &times, &flow_cores, order))
        .map_err(|e| fate_da_err("geocentric fate criteria construction failed", e))?;

    Ok(polys
        .into_iter()
        .map(|row| row.into_iter().map(Da::from_core).collect())
        .collect())
}

/// Python 接口：在给定初值偏差处求值地心宿命 DA 多项式流（issue #826）。
///
/// 判据按相邻求值时刻的判据函数符号变化判定穿越，时刻按线性插值给出，
/// 与 ``propagate_geocentric_fate_map_py`` 的事件定义一致。终端码取最早
/// 穿越步的优先序事件（0 再入、1 撞月、2 逃逸）。
///
/// # 参数
/// - 前九个参数为制图配置（同 ``propagate_geocentric_fate_map_py``，其中
///   ``hill_moon_km`` 不参与 DA 路径的判据）。
/// - ``times`` / ``flows`` / ``megno`` / ``megno_mean``：DA 流传播的返回项。
/// - ``deviation``：格内初值偏差 6 维（km / km/s）。
///
/// # 返回
/// Python dict：``{"states", "megno", "megno_mean", "reentry",
/// "t_reentry_s", "impact", "t_impact_s", "escaped", "t_escape_s",
/// "terminal", "t_terminal_s"}``。未触发的时刻字段为 None。
///
/// # 错误
/// 参数或长度错误抛 ``ValueError``。DA 求值失败或跨代次对象混用抛
/// ``RuntimeError``。
#[pyfunction]
#[pyo3(signature = (earth_gm, moon_gm, moon_elements, sun_gm, sun_elements, earth_radius_km, moon_radius_km, hill_earth_km, hill_moon_km, times, flows, megno, megno_mean, deviation))]
#[allow(clippy::too_many_arguments)]
pub fn evaluate_geocentric_fate_da_py(
    earth_gm: f64,
    moon_gm: f64,
    moon_elements: Vec<f64>,
    sun_gm: f64,
    sun_elements: Option<Vec<f64>>,
    earth_radius_km: f64,
    moon_radius_km: f64,
    hill_earth_km: f64,
    hill_moon_km: f64,
    times: Vec<f64>,
    flows: Vec<Vec<Py<Da>>>,
    megno: Vec<Py<Da>>,
    megno_mean: Vec<Py<Da>>,
    deviation: Vec<f64>,
    py: Python<'_>,
) -> PyResult<PyObject> {
    if deviation.len() != 6 {
        return Err(PyValueError::new_err(format!(
            "deviation must have length 6, got {}",
            deviation.len()
        )));
    }
    let config = fate_da_config(
        earth_gm,
        moon_gm,
        moon_elements,
        sun_gm,
        sun_elements,
        earth_radius_km,
        moon_radius_km,
        hill_earth_km,
        hill_moon_km,
        // 求值不积分，跨度不参与。用 0 明确表示未使用。
        0.0,
    )?;

    evaluate_fate_verdict_to_py(py, &config, &times, &flows, &megno, &megno_mean, &deviation)
}

/// Python 接口：在任意维求值点求值地心宿命 DA 多项式流（issue #788）。
///
/// 判据与 ``evaluate_geocentric_fate_da_py`` 相同，区别是求值点
/// ``args`` 的维数由调用方决定，须与 ``flows`` 的 DA 变量个数一致。制图
/// 路径用 (a, e) 两变量，因此传两维。
///
/// # 返回与错误
/// 返回约定同 ``evaluate_geocentric_fate_da_py``。参数错误抛
/// ``ValueError``，DA 求值失败或跨代次对象混用抛 ``RuntimeError``。
#[pyfunction]
#[pyo3(signature = (earth_gm, moon_gm, moon_elements, sun_gm, sun_elements, earth_radius_km, moon_radius_km, hill_earth_km, hill_moon_km, times, flows, megno, megno_mean, args))]
#[allow(clippy::too_many_arguments)]
pub fn evaluate_geocentric_fate_da_at_py(
    earth_gm: f64,
    moon_gm: f64,
    moon_elements: Vec<f64>,
    sun_gm: f64,
    sun_elements: Option<Vec<f64>>,
    earth_radius_km: f64,
    moon_radius_km: f64,
    hill_earth_km: f64,
    hill_moon_km: f64,
    times: Vec<f64>,
    flows: Vec<Vec<Py<Da>>>,
    megno: Vec<Py<Da>>,
    megno_mean: Vec<Py<Da>>,
    args: Vec<f64>,
    py: Python<'_>,
) -> PyResult<PyObject> {
    if args.is_empty() {
        return Err(PyValueError::new_err(
            "args 不能为空：须给出与 DA 流变量个数一致的求值点",
        ));
    }
    if let Some(first) = flows.first().and_then(|row| row.first()) {
        let n_vars = first.borrow(py).linear().len();
        if args.len() != n_vars {
            return Err(PyValueError::new_err(format!(
                "args 长度 {} 与流的变量数 {n_vars} 不一致",
                args.len()
            )));
        }
    }
    let config = fate_da_config(
        earth_gm,
        moon_gm,
        moon_elements,
        sun_gm,
        sun_elements,
        earth_radius_km,
        moon_radius_km,
        hill_earth_km,
        hill_moon_km,
        // 求值不积分，跨度不参与。用 0 明确表示未使用。
        0.0,
    )?;
    evaluate_fate_verdict_to_py(py, &config, &times, &flows, &megno, &megno_mean, &args)
}

/// 判据求值共用实现：把 Python 侧多项式转核心对象、求值并构造返回 dict。
#[allow(clippy::too_many_arguments)]
fn evaluate_fate_verdict_to_py(
    py: Python<'_>,
    config: &e2m2e_dyn::fate_da::FateDaConfig,
    times: &[f64],
    flows: &[Vec<Py<Da>>],
    megno: &[Py<Da>],
    megno_mean: &[Py<Da>],
    deviation: &[f64],
) -> PyResult<PyObject> {
    use e2m2e_dyn::fate_da::evaluate_fate_da;

    let flow_cores: Vec<Vec<DaCore>> = flows
        .iter()
        .map(|row| {
            row.iter()
                .map(|poly| poly.borrow(py).inner.clone())
                .collect()
        })
        .collect();
    let megno_cores: Vec<DaCore> = megno
        .iter()
        .map(|poly| poly.borrow(py).inner.clone())
        .collect();
    let megno_mean_cores: Vec<DaCore> = megno_mean
        .iter()
        .map(|poly| poly.borrow(py).inner.clone())
        .collect();

    let verdict = py
        .allow_threads(|| {
            evaluate_fate_da(
                config,
                times,
                &flow_cores,
                &megno_cores,
                &megno_mean_cores,
                deviation,
            )
        })
        .map_err(|e| fate_da_err("geocentric fate DA evaluation failed", e))?;

    let dict = PyDict::new(py);
    dict.set_item("states", verdict.states)?;
    dict.set_item("megno", verdict.megno)?;
    dict.set_item("megno_mean", verdict.megno_mean)?;
    dict.set_item("reentry", verdict.reentry)?;
    dict.set_item("t_reentry_s", verdict.t_reentry_s)?;
    dict.set_item("impact", verdict.impact)?;
    dict.set_item("t_impact_s", verdict.t_impact_s)?;
    dict.set_item("escaped", verdict.escaped)?;
    dict.set_item("t_escape_s", verdict.t_escape_s)?;
    dict.set_item("terminal", verdict.terminal)?;
    dict.set_item("t_terminal_s", verdict.t_terminal_s)?;
    Ok(dict.into())
}
