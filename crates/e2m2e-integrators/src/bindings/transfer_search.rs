//! WSB 三维网格搜索的 PyO3 绑定。

use pyo3::prelude::*;

/// WSB 候选结果。
#[pyclass(frozen, get_all)]
#[derive(Clone, Debug)]
pub struct WsbCandidate {
    pub sun_phase0: f64,
    pub departure_phase: f64,
    pub tof_sec: f64,
    pub departure_state: Vec<f64>,
    pub perilune_state: Vec<f64>,
    pub perilune_alt_km: f64,
    pub perilune_time_dim: f64,
    pub arrival_state: Vec<f64>,
    pub h2_kepler: f64,
    pub dv_departure: f64,
    pub dv_arrival: f64,
    pub total_dv: f64,
    pub arrival_time_dim: f64,
}

impl From<e2m2e_dyn::wsb::WsbCandidate> for WsbCandidate {
    fn from(candidate: e2m2e_dyn::wsb::WsbCandidate) -> Self {
        Self {
            sun_phase0: candidate.sun_phase0,
            departure_phase: candidate.departure_phase,
            tof_sec: candidate.tof_sec,
            departure_state: candidate.departure_state.to_vec(),
            perilune_state: candidate.perilune_state.to_vec(),
            perilune_alt_km: candidate.perilune_alt_km,
            perilune_time_dim: candidate.perilune_time_dim,
            arrival_state: candidate.arrival_state.to_vec(),
            h2_kepler: candidate.h2_kepler,
            dv_departure: candidate.dv_departure,
            dv_arrival: candidate.dv_arrival,
            total_dv: candidate.total_dv,
            arrival_time_dim: candidate.arrival_time_dim,
        }
    }
}

/// 建进度回调 drainer。
///
/// 每次先阻塞接收一个增量，再合并已经排队的增量。回调失败不终止线程。
fn spawn_progress_drainer(
    callback: Option<PyObject>,
) -> (
    Option<crossbeam_channel::Sender<usize>>,
    Option<std::thread::JoinHandle<()>>,
) {
    match callback {
        Some(cb) => {
            let (tx, rx) = crossbeam_channel::unbounded::<usize>();
            let drainer = std::thread::spawn(move || {
                while let Ok(n) = rx.recv() {
                    let mut delta = n;
                    while let Ok(m) = rx.try_recv() {
                        delta += m;
                    }
                    Python::with_gil(|py| {
                        let _ = cb.bind(py).call1((delta,));
                    });
                }
            });
            (Some(tx), Some(drainer))
        }
        None => (None, None),
    }
}

/// Python 接口：WSB 三维网格搜索。
///
/// BCR4BP 传播、近月点检测、H_2、到达态插值与候选筛选全程在 Rust 执行。
#[pyfunction]
#[pyo3(signature = (departure_state, target_state, mu, mu_sun, sun_distance, sun_angular_rate, sun_phase_min, sun_phase_max, n_sun_phase, departure_phase_min, departure_phase_max, n_departure_phase, tof_min_sec, tof_max_sec, n_tof, perilune_alt_min, perilune_alt_max, max_total_dv, h2_energy_threshold, tli_speed_factor, n_propagation_samples, rtol, atol, max_step, max_steps, secondary_radius_km, characteristic_length_km, characteristic_time_sec, *, parallel=None, n_workers=None, progress_callback=None))]
#[allow(clippy::too_many_arguments)]
pub fn wsb_search_py(
    departure_state: Vec<f64>,
    target_state: Vec<f64>,
    mu: f64,
    mu_sun: f64,
    sun_distance: f64,
    sun_angular_rate: f64,
    sun_phase_min: f64,
    sun_phase_max: f64,
    n_sun_phase: usize,
    departure_phase_min: f64,
    departure_phase_max: f64,
    n_departure_phase: usize,
    tof_min_sec: f64,
    tof_max_sec: f64,
    n_tof: usize,
    perilune_alt_min: f64,
    perilune_alt_max: f64,
    max_total_dv: f64,
    h2_energy_threshold: f64,
    tli_speed_factor: f64,
    n_propagation_samples: usize,
    rtol: f64,
    atol: f64,
    max_step: f64,
    max_steps: usize,
    secondary_radius_km: f64,
    characteristic_length_km: f64,
    characteristic_time_sec: f64,
    parallel: Option<bool>,
    n_workers: Option<usize>,
    progress_callback: Option<PyObject>,
    py: Python<'_>,
) -> PyResult<(Vec<WsbCandidate>, usize, usize)> {
    if departure_state.len() != 6 || target_state.len() != 6 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "departure_state 与 target_state 必须都是长度 6 的状态",
        ));
    }
    if n_sun_phase == 0 || n_departure_phase == 0 || n_tof == 0 || n_propagation_samples == 0 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "WSB 网格计数必须全部大于 0",
        ));
    }

    let mut departure = [0.0_f64; 6];
    let mut target = [0.0_f64; 6];
    departure.copy_from_slice(&departure_state);
    target.copy_from_slice(&target_state);
    let params = e2m2e_dyn::wsb::WsbSearchParams {
        sun_phase_min,
        sun_phase_max,
        n_sun_phase,
        departure_phase_min,
        departure_phase_max,
        n_departure_phase,
        tof_min_sec,
        tof_max_sec,
        n_tof,
        perilune_alt_min,
        perilune_alt_max,
        max_total_dv,
        h2_energy_threshold,
        tli_speed_factor,
        n_propagation_samples,
        rtol,
        atol,
        max_step,
        max_steps,
        secondary_radius_km,
        characteristic_length_km,
        characteristic_time_sec,
    };
    let use_parallel =
        parallel.unwrap_or_else(|| std::env::var("E2M2E_WSB_PARALLEL").map_or(true, |v| v != "0"));
    let pool = match n_workers {
        Some(n) if use_parallel => Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(n.max(1))
                .build()
                .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?,
        ),
        _ => None,
    };

    let result = py.allow_threads(move || {
        let (tx, drainer) = spawn_progress_drainer(progress_callback);
        let work = || {
            if use_parallel {
                e2m2e_dyn::wsb::wsb_search_parallel(
                    &departure,
                    &target,
                    mu,
                    mu_sun,
                    sun_distance,
                    sun_angular_rate,
                    &params,
                    tx.as_ref(),
                )
            } else {
                e2m2e_dyn::wsb::wsb_search_serial(
                    &departure,
                    &target,
                    mu,
                    mu_sun,
                    sun_distance,
                    sun_angular_rate,
                    &params,
                    tx.as_ref(),
                )
            }
        };
        let result = if let Some(pool) = pool.as_ref() {
            pool.install(work)
        } else {
            work()
        };
        drop(tx);
        if let Some(drainer) = drainer {
            let _ = drainer.join();
        }
        result
    });

    let result = result.map_err(pyo3::exceptions::PyRuntimeError::new_err)?;
    Ok((
        result
            .candidates
            .into_iter()
            .map(WsbCandidate::from)
            .collect(),
        result.n_propagation_failures,
        result.n_perilune_in_window,
    ))
}
