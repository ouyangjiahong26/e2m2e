//! e2m2e-dyn: 任务设计动力学（WSB 搜索、MEGNO、Q-law、PAL 延拓）。
//!
//! 从 e2m2e-forces 拆出的非力模块（ADR 0058）：crate 名 forces 不再名不副实，
//! 力模型与 cr3bp/bcr4bp 动力学内核留守 e2m2e-forces，本 crate 以
//! `default-features = false` 依赖 forces 取用内核，自身无 CSPICE 构建链。
//! PyO3 绑定位于 e2m2e-integrators，扩展 ABI 由该 crate 的版本文件定义。

pub mod cartography;
pub mod fate_da;
pub mod megno;
pub mod pal_continuation;
pub mod polynomial_flow;
pub mod qlaw;
pub mod wsb;
