//! 编译型力模型传播（RK/STM/IAS15/低推力/分段）的 PyO3 绑定（整模块 spice 门控）。
//!
//! 子模块按入口类别拆分：
//! - [`six_d`]：6D 编译型力模型单段与分段积分。
//! - [`low_thrust`]：7D 可变质量低推力与 64D 灵敏度传播。
//! - [`stm`]：NBody 42D/6D、编译型力模型 STM 与 IAS15。
//! - [`core`]：上述入口共用的 RK 主循环与 `t_eval` 校验。
//!
//! 符号路径经本模块 re-export 保持 `bindings::compiled::*` 不变。

pub(crate) mod core;
mod low_thrust;
mod six_d;
mod stm;

pub use low_thrust::{
    augmented_eom_7d_py, propagate_compiled_lowthrust, propagate_compiled_lowthrust_sensitivity,
};
pub use six_d::{propagate_compiled, propagate_segments_py};
pub use stm::{
    propagate_compiled_ias15_py, propagate_compiled_stm_py, propagate_with_state_py,
    propagate_with_stm_py,
};
