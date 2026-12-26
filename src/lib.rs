//! # pid-control
//!
//! A research-grade PID controller library with anti-windup, bumpless transfer,
//! cascade control, and Ziegler-Nichols auto-tuning. Pure Rust, no external dependencies.

pub mod anti_windup;
pub mod auto_tune;
pub mod cascade;
pub mod pid;
pub mod tuning;

pub use anti_windup::AntiWindupConfig;
pub use cascade::CascadeController;
pub use pid::PidController;
