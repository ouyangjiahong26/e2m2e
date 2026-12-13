//! Python force 元组解析为 `CompiledForce`（供 compiled/lowthrust/打靶绑定共用）。

use std::collections::HashMap;

use pyo3::prelude::*;
use pyo3::types::PyTuple;

/// 解析单个 Python force 元组为 CompiledForce。
///
/// 元组格式（首元素是 type 标签）：
/// - `("gravity", c_flat, s_flat, mu, radius, degree, order, input_frame,
///   propagation_frame, body, propagation_origin, tide_mode, k_love_flat,
///   k_plus_flat_or_none, tide_dissipation_or_none)`，其中 `tide_dissipation_or_none`
///   为 `None` 或 `("out_of_phase", k_love_imag_flat)`、`("time_lag", dt_s)`、
///   `("constant_q", q)`
/// - `("third_body", body, mu)`
/// - `("indirect", body, mu)`
/// - `("srp", area, mass, cr, shadow_bodies_list)`
/// - `("srp", area, mass, cr, shadow_bodies_list, shadow_radii_or_none,
///     reference_irradiance_or_none)`
/// - `("ecom_srp", dyb, shadow_bodies_list, shadow_radii_or_none,
///     reference_irradiance_or_none)`
/// - `("uniform_accel", [aR, aT, aN], direction_frame)`，direction_frame 固定为 `"RTN"`
pub(crate) fn parse_force_tuple(
    item: &Bound<'_, PyAny>,
) -> PyResult<e2m2e_forces::forces::compiled::CompiledForce> {
    use e2m2e_forces::forces::compiled::CompiledForce;
    use e2m2e_forces::forces::drag::DragAtmosphere;
    use e2m2e_forces::forces::gravity_field::TideMode;

    let tuple = item
        .downcast::<PyTuple>()
        .map_err(|_| pyo3::exceptions::PyTypeError::new_err("force must be a tuple"))?;
    let tag: String = tuple
        .get_item(0)?
        .extract()
        .map_err(|_| pyo3::exceptions::PyTypeError::new_err("force tag must be a string"))?;

    match tag.as_str() {
        "point_mass" => {
            let mu: f64 = tuple.get_item(1)?.extract().map_err(|_| {
                pyo3::exceptions::PyTypeError::new_err("point_mass mu must be float")
            })?;
            Ok(CompiledForce::PointMass { mu })
        }
        "gravity" => {
            // 15 个元素
            if tuple.len() != 15 {
                return Err(pyo3::exceptions::PyTypeError::new_err(format!(
                    "gravity force tuple must have 15 elements, got {}",
                    tuple.len()
                )));
            }
            let c_flat: Vec<f64> = tuple.get_item(1)?.extract()?;
            let s_flat: Vec<f64> = tuple.get_item(2)?.extract()?;
            let mu: f64 = tuple.get_item(3)?.extract()?;
            let radius: f64 = tuple.get_item(4)?.extract()?;
            let degree: usize = tuple.get_item(5)?.extract()?;
            let order: usize = tuple.get_item(6)?.extract()?;
            let input_frame: String = tuple.get_item(7)?.extract()?;
            let propagation_frame: String = tuple.get_item(8)?.extract()?;
            let body: String = tuple.get_item(9)?.extract()?;
            let propagation_origin: String = tuple.get_item(10)?.extract()?;
            let tide_mode_int: usize = tuple.get_item(11)?.extract()?;
            let k_love_flat: Vec<f64> = tuple.get_item(12)?.extract()?;
            let k_plus_flat_obj = tuple.get_item(13)?;
            let k_plus_flat: Option<Vec<f64>> = if k_plus_flat_obj.is_none() {
                None
            } else {
                Some(k_plus_flat_obj.extract()?)
            };
            let dissipation = parse_tide_dissipation(&tuple.get_item(14)?)?;
            if tide_mode_int == 0
                && !matches!(
                    dissipation,
                    e2m2e_forces::forces::gravity_field::TideDissipation::None
                )
            {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "tide dissipation requires tide_mode 1 or 2",
                ));
            }
            let tide_mode = match tide_mode_int {
                0 => TideMode::None,
                1 => TideMode::Solid,
                2 => TideMode::SolidAndPole,
                _ => {
                    return Err(pyo3::exceptions::PyValueError::new_err(format!(
                        "tide_mode must be 0/1/2, got {}",
                        tide_mode_int
                    )))
                }
            };
            Ok(CompiledForce::GravityField {
                c_flat,
                s_flat,
                mu,
                radius,
                degree,
                order,
                input_frame,
                propagation_frame,
                body,
                propagation_origin,
                tide_mode,
                k_love_flat,
                k_plus_flat,
                dissipation,
            })
        }
        "third_body" => {
            let body: String = tuple.get_item(1)?.extract()?;
            let mu: f64 = tuple.get_item(2)?.extract()?;
            Ok(CompiledForce::ThirdBody { body, mu })
        }
        "indirect" => {
            let body: String = tuple.get_item(1)?.extract()?;
            let mu: f64 = tuple.get_item(2)?.extract()?;
            Ok(CompiledForce::IndirectTerm { body, mu })
        }
        "srp" => {
            let area: f64 = tuple.get_item(1)?.extract()?;
            let mass: f64 = tuple.get_item(2)?.extract()?;
            let cr: f64 = tuple.get_item(3)?.extract()?;
            let shadow_bodies: Vec<String> = tuple.get_item(4)?.extract()?;
            let shadow_radii = parse_shadow_radii(tuple, 5)?;
            let reference_irradiance_w_m2 = parse_reference_irradiance(tuple, 6)?;
            Ok(CompiledForce::SRP {
                area,
                mass,
                cr,
                shadow_bodies,
                shadow_radii,
                reference_irradiance_w_m2,
            })
        }
        "srp_variable_mass" => {
            let area: f64 = tuple.get_item(1)?.extract()?;
            let cr: f64 = tuple.get_item(2)?.extract()?;
            let shadow_bodies: Vec<String> = tuple.get_item(3)?.extract()?;
            Ok(CompiledForce::SRPVariableMass {
                area,
                cr,
                shadow_bodies,
            })
        }
        "ecom_srp" => {
            let dyb_vec: Vec<f64> = tuple.get_item(1)?.extract().map_err(|_| {
                pyo3::exceptions::PyTypeError::new_err("ecom_srp dyb must be a list of floats")
            })?;
            if dyb_vec.len() != 9 {
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "ecom_srp dyb must have 9 elements, got {}",
                    dyb_vec.len()
                )));
            }
            let mut dyb = [0.0_f64; 9];
            dyb.copy_from_slice(&dyb_vec);
            let shadow_bodies: Vec<String> = tuple.get_item(2)?.extract()?;
            let shadow_radii = parse_shadow_radii(tuple, 3)?;
            let reference_irradiance_w_m2 = parse_reference_irradiance(tuple, 4)?;
            Ok(CompiledForce::EcomSrp {
                dyb,
                shadow_bodies,
                shadow_radii,
                reference_irradiance_w_m2,
            })
        }
        "relativistic" => {
            // 元组格式：
            // ("relativistic", central_body, primary_body_or_none,
            //  mu_central, mu_primary_or_none,
            //  enable_schwarzschild, enable_lt, enable_de_sitter,
            //  angular_momentum_vector_or_none, body_radius_override_or_none, gamma)
            let central_body: String = tuple.get_item(1)?.extract()?;
            let primary_obj = tuple.get_item(2)?;
            let primary_body: Option<String> = if primary_obj.is_none() {
                None
            } else {
                Some(primary_obj.extract()?)
            };
            let mu_central: f64 = tuple.get_item(3)?.extract()?;
            let mu_primary_obj = tuple.get_item(4)?;
            let mu_primary: Option<f64> = if mu_primary_obj.is_none() {
                None
            } else {
                Some(mu_primary_obj.extract()?)
            };
            let enable_schwarzschild: bool = tuple.get_item(5)?.extract()?;
            let enable_lense_thirring: bool = tuple.get_item(6)?.extract()?;
            let enable_de_sitter: bool = tuple.get_item(7)?.extract()?;
            // angular_momentum_vector 可选（None 时自动 sxform 算）
            let j_obj = tuple.get_item(8)?;
            let angular_momentum_vector: Option<[f64; 3]> = if j_obj.is_none() {
                None
            } else {
                let v: Vec<f64> = j_obj.extract()?;
                if v.len() == 3 {
                    Some([v[0], v[1], v[2]])
                } else {
                    None
                }
            };
            let radius_obj = tuple.get_item(9)?;
            let body_radius_override: Option<f64> = if radius_obj.is_none() {
                None
            } else {
                Some(radius_obj.extract()?)
            };
            let gamma: f64 = tuple.get_item(10)?.extract()?;
            Ok(CompiledForce::Relativistic {
                central_body,
                primary_body,
                mu_central,
                mu_primary,
                enable_schwarzschild,
                enable_lense_thirring,
                enable_de_sitter,
                angular_momentum_vector,
                body_radius_override,
                gamma,
            })
        }
        "low_thrust" => {
            // 元组格式：("low_thrust", mass, thrust, t_start, t_end, direction,
            // direction_frame)。起止时间同时为 None 时表示常开。
            let mass: f64 = tuple.get_item(1)?.extract()?;
            let thrust: f64 = tuple.get_item(2)?.extract()?;
            let start_obj = tuple.get_item(3)?;
            let t_start: Option<f64> = if start_obj.is_none() {
                None
            } else {
                Some(start_obj.extract()?)
            };
            let end_obj = tuple.get_item(4)?;
            let t_end: Option<f64> = if end_obj.is_none() {
                None
            } else {
                Some(end_obj.extract()?)
            };
            let direction: Vec<f64> = tuple.get_item(5)?.extract()?;
            let frame_obj = tuple.get_item(6)?;
            let direction_frame: Option<String> = if frame_obj.is_none() {
                None
            } else {
                Some(frame_obj.extract()?)
            };
            if mass <= 0.0 {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "low_thrust mass must be positive",
                ));
            }
            if thrust < 0.0 {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "low_thrust thrust must be non-negative",
                ));
            }
            if t_start.is_some() != t_end.is_some() {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "low_thrust pulse requires both t_start and t_end",
                ));
            }
            if let (Some(start), Some(end)) = (t_start, t_end) {
                if end < start {
                    return Err(pyo3::exceptions::PyValueError::new_err(
                        "low_thrust t_end must be greater than or equal to t_start",
                    ));
                }
            }
            if direction.len() != 3 {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "low_thrust direction must have 3 elements",
                ));
            }
            if !matches!(
                direction_frame.as_deref(),
                None | Some("VNB") | Some("LVLH")
            ) {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "low_thrust direction_frame must be None, 'VNB', or 'LVLH'",
                ));
            }
            Ok(CompiledForce::LowThrust {
                mass,
                thrust,
                t_start,
                t_end,
                direction: [direction[0], direction[1], direction[2]],
                direction_frame,
            })
        }
        "uniform_accel" => {
            // 元组格式：("uniform_accel", [aR, aT, aN], direction_frame)。
            let acceleration: Vec<f64> = tuple.get_item(1)?.extract().map_err(|_| {
                pyo3::exceptions::PyTypeError::new_err(
                    "uniform_accel acceleration must be a list of floats",
                )
            })?;
            let direction_frame: String = tuple.get_item(2)?.extract()?;
            if acceleration.len() != 3 {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "uniform_accel acceleration must have 3 elements",
                ));
            }
            if direction_frame != "RTN" {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "uniform_accel direction_frame must be 'RTN'",
                ));
            }
            Ok(CompiledForce::UniformAcceleration {
                acceleration_rtn: [acceleration[0], acceleration[1], acceleration[2]],
                direction_frame,
            })
        }
        "drag" => {
            // 元组格式：("drag", area, mass, cd, propagation_frame, f107, ap)
            let area: f64 = tuple.get_item(1)?.extract()?;
            let mass: f64 = tuple.get_item(2)?.extract()?;
            let cd: f64 = tuple.get_item(3)?.extract()?;
            let propagation_frame: String = tuple.get_item(4)?.extract()?;
            let f107: f64 = tuple.get_item(5)?.extract()?;
            let ap: f64 = tuple.get_item(6)?.extract()?;
            Ok(CompiledForce::Drag {
                area,
                mass,
                cd,
                atmosphere: DragAtmosphere::Exponential { f107, ap },
                propagation_frame,
            })
        }
        "drag_nrlmsise00" => {
            // 元组格式：
            // ("drag_nrlmsise00", area, mass, cd, propagation_frame, f107_daily, f107_avg, ap[7])
            let area: f64 = tuple.get_item(1)?.extract()?;
            let mass: f64 = tuple.get_item(2)?.extract()?;
            let cd: f64 = tuple.get_item(3)?.extract()?;
            let propagation_frame: String = tuple.get_item(4)?.extract()?;
            let f107_daily: f64 = tuple.get_item(5)?.extract()?;
            let f107_avg: f64 = tuple.get_item(6)?.extract()?;
            let ap_list: Vec<f64> = tuple.get_item(7)?.extract()?;
            let ap: [f64; 7] = ap_list.as_slice().try_into().map_err(|_| {
                pyo3::exceptions::PyValueError::new_err(format!(
                    "drag_nrlmsise00 atmosphere ap must have 7 elements, got {}",
                    ap_list.len()
                ))
            })?;
            Ok(CompiledForce::Drag {
                area,
                mass,
                cd,
                atmosphere: DragAtmosphere::Nrlmsise00 {
                    f107_daily,
                    f107_avg,
                    ap,
                },
                propagation_frame,
            })
        }
        _ => Err(pyo3::exceptions::PyValueError::new_err(format!(
            "unknown force tag {:?}",
            tag
        ))),
    }
}

#[cfg(test)]
mod tests {
    use super::parse_force_tuple;
    use pyo3::prelude::*;
    use pyo3::types::PyTuple;

    /// 构造 15 元素的 gravity 力元组，潮汐耗散元素由参数给出。
    fn gravity_tuple(py: Python<'_>, tide_mode: i64, dissipation: Py<PyAny>) -> Bound<'_, PyTuple> {
        let zeros: Vec<f64> = vec![0.0; 25];
        let items: Vec<Py<PyAny>> = vec![
            "gravity".into_pyobject(py).unwrap().into_any().unbind(),
            zeros.clone().into_pyobject(py).unwrap().into_any().unbind(),
            zeros.clone().into_pyobject(py).unwrap().into_any().unbind(),
            398600.4415_f64
                .into_pyobject(py)
                .unwrap()
                .into_any()
                .unbind(),
            6378.1363_f64.into_pyobject(py).unwrap().into_any().unbind(),
            4_i64.into_pyobject(py).unwrap().into_any().unbind(),
            4_i64.into_pyobject(py).unwrap().into_any().unbind(),
            "ITRF93".into_pyobject(py).unwrap().into_any().unbind(),
            "J2000".into_pyobject(py).unwrap().into_any().unbind(),
            "EARTH".into_pyobject(py).unwrap().into_any().unbind(),
            "EARTH".into_pyobject(py).unwrap().into_any().unbind(),
            tide_mode.into_pyobject(py).unwrap().into_any().unbind(),
            zeros.into_pyobject(py).unwrap().into_any().unbind(),
            py.None(),
            dissipation,
        ];
        PyTuple::new(py, items).unwrap()
    }

    /// 初始化解释器后在各测试内取得 GIL。cargo test 不开 auto-initialize，需显式准备。
    fn with_initialized_python(f: impl FnOnce(Python<'_>)) {
        pyo3::prepare_freethreaded_python();
        Python::with_gil(f);
    }

    /// 解析失败时返回错误，解析成功即视为测试失败（CompiledForce 不实现 Debug）。
    fn expect_err(tuple: &Bound<'_, PyAny>) -> PyErr {
        match parse_force_tuple(tuple) {
            Err(e) => e,
            Ok(_) => panic!("expected parse error"),
        }
    }

    /// 耗散元素被解析为对应的 TideDissipation。
    #[test]
    fn test_gravity_tuple_parses_dissipation() {
        use e2m2e_forces::forces::compiled::CompiledForce;
        use e2m2e_forces::forces::gravity_field::TideDissipation;
        with_initialized_python(|py| {
            let dissipation = ("time_lag", 600.0_f64)
                .into_pyobject(py)
                .unwrap()
                .into_any()
                .unbind();
            let tuple = gravity_tuple(py, 1, dissipation);
            match parse_force_tuple(tuple.as_any()) {
                Ok(CompiledForce::GravityField { dissipation, .. }) => {
                    assert_eq!(dissipation, TideDissipation::TimeLag { time_lag_s: 600.0 });
                }
                _ => panic!("expected GravityField variant"),
            }
        });
    }

    /// tide_mode 为 0 时携带耗散元素报错，与单点查询绑定一致，耗散不被静默丢弃。
    #[test]
    fn test_gravity_tuple_rejects_dissipation_without_tide_mode() {
        with_initialized_python(|py| {
            let dissipation = ("constant_q", 37.0_f64)
                .into_pyobject(py)
                .unwrap()
                .into_any()
                .unbind();
            let tuple = gravity_tuple(py, 0, dissipation);
            let err = expect_err(tuple.as_any());
            assert!(err.to_string().contains("tide_mode"), "{err}");
        });
    }

    /// 元素个数不是 15 的 gravity 元组报 TypeError。
    #[test]
    fn test_gravity_tuple_requires_15_elements() {
        with_initialized_python(|py| {
            let tuple = gravity_tuple(py, 1, py.None());
            let short = PyTuple::new(py, tuple.iter().take(14)).unwrap();
            let err = expect_err(short.as_any());
            assert!(
                err.is_instance_of::<pyo3::exceptions::PyTypeError>(py),
                "{err}"
            );
        });
    }
}

/// 解析潮汐耗散元素：`None`，或 `("out_of_phase", k_love_imag_flat)`（25 元素）、
/// `("time_lag", dt_s)`（正值有限，单位秒）、`("constant_q", q)`（大于 1 的有限值）。
pub(crate) fn parse_tide_dissipation(
    value: &Bound<'_, PyAny>,
) -> PyResult<e2m2e_forces::forces::gravity_field::TideDissipation> {
    use e2m2e_forces::forces::gravity_field::TideDissipation;

    if value.is_none() {
        return Ok(TideDissipation::None);
    }
    let tuple = value.downcast::<PyTuple>().map_err(|_| {
        pyo3::exceptions::PyTypeError::new_err(
            "tide dissipation must be None or (kind, value) tuple",
        )
    })?;
    if tuple.len() != 2 {
        return Err(pyo3::exceptions::PyTypeError::new_err(format!(
            "tide dissipation tuple must have 2 elements, got {}",
            tuple.len()
        )));
    }
    let kind: String = tuple.get_item(0)?.extract()?;
    match kind.as_str() {
        "out_of_phase" => {
            let k_love_imag_flat: Vec<f64> = tuple.get_item(1)?.extract()?;
            if k_love_imag_flat.len() != 25 {
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "tide dissipation out_of_phase k_love_imag_flat must be length 25, got {}",
                    k_love_imag_flat.len()
                )));
            }
            Ok(TideDissipation::OutOfPhase { k_love_imag_flat })
        }
        "time_lag" => {
            let time_lag_s: f64 = tuple.get_item(1)?.extract()?;
            if !time_lag_s.is_finite() || time_lag_s <= 0.0 {
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "tide dissipation time_lag must be positive and finite, got {time_lag_s}"
                )));
            }
            Ok(TideDissipation::TimeLag { time_lag_s })
        }
        "constant_q" => {
            let quality_factor: f64 = tuple.get_item(1)?.extract()?;
            if !quality_factor.is_finite() || quality_factor <= 1.0 {
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "tide dissipation constant_q quality_factor must be greater than 1 and finite, got {quality_factor}"
                )));
            }
            Ok(TideDissipation::ConstantQ { quality_factor })
        }
        _ => Err(pyo3::exceptions::PyValueError::new_err(format!(
            "unknown tide dissipation kind {kind:?}; expected out_of_phase, time_lag or constant_q"
        ))),
    }
}

/// 解析 SRP/ECOM 元组尾部的自定义阴影半径（dict[str, float] 或 None）。
fn parse_shadow_radii(tuple: &Bound<'_, PyTuple>, index: usize) -> PyResult<Vec<(String, f64)>> {
    if tuple.len() <= index {
        return Ok(Vec::new());
    }
    let value = tuple.get_item(index)?;
    if value.is_none() {
        return Ok(Vec::new());
    }
    let radii: HashMap<String, f64> = value.extract().map_err(|_| {
        pyo3::exceptions::PyTypeError::new_err(
            "shadow_radii must be a dict of body name to radius in km",
        )
    })?;
    for (body, radius) in &radii {
        if !radius.is_finite() || *radius <= 0.0 {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "shadow radius for {body:?} must be positive and finite"
            )));
        }
    }
    Ok(radii.into_iter().collect())
}

/// 解析 SRP/ECOM 元组尾部的参考辐照度（float 或 None）。
fn parse_reference_irradiance(tuple: &Bound<'_, PyTuple>, index: usize) -> PyResult<Option<f64>> {
    if tuple.len() <= index {
        return Ok(None);
    }
    let value = tuple.get_item(index)?;
    if value.is_none() {
        return Ok(None);
    }
    let irradiance: f64 = value.extract().map_err(|_| {
        pyo3::exceptions::PyTypeError::new_err("reference_irradiance_w_m2 must be a float or None")
    })?;
    if !irradiance.is_finite() || irradiance <= 0.0 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "reference_irradiance_w_m2 must be positive and finite",
        ));
    }
    Ok(Some(irradiance))
}
