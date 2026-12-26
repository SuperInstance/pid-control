//! # pid-control
//!
//! A small PID controller library with anti-windup, bumpless transfer,
//! cascade control, and Ziegler-Nichols auto-tuning. Pure Rust, no external dependencies.

#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeExamples;

pub mod anti_windup;
pub mod auto_tune;
pub mod cascade;
pub mod pid;
pub mod tuning;

pub use anti_windup::AntiWindupConfig;
pub use cascade::CascadeController;
pub use pid::PidController;

/// Why a controller step or an auto-tune was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PidError {
    /// `dt` is not a finite number above zero.
    BadTimeStep,
    /// A setpoint, measurement or gain is NaN or infinite, or the result would be.
    NotFinite,
    /// A lower limit is above its upper limit, a limit is NaN, or the
    /// integral limits do not include zero.
    BadLimits,
    /// The number of measurements differs from the number of controllers.
    CountMismatch,
}

impl std::fmt::Display for PidError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::BadTimeStep => "time step must be finite and above zero",
            Self::NotFinite => "a value is NaN or infinite",
            Self::BadLimits => "limits are inverted, NaN, or exclude zero",
            Self::CountMismatch => "measurement count differs from controller count",
        })
    }
}

impl std::error::Error for PidError {}

/// New integral after one step. Saturation may hold back part or all of this
/// step's increment, but never removes integral gathered earlier, so
/// anti-windup cannot push the output against the error.
#[allow(clippy::too_many_arguments)]
pub(crate) fn integrate(
    integral: f64,
    error: f64,
    dt: f64,
    ki: f64,
    other_terms: f64,
    limits: (f64, f64),
    coeff: f64,
    conditional: bool,
) -> f64 {
    let step = error * dt;
    let di = ki * step;
    if di == 0.0 {
        return integral + step;
    }
    let u = other_terms + ki * integral + di;
    let excess = if u > limits.1 && di > 0.0 {
        (u - limits.1).min(di)
    } else if u < limits.0 && di < 0.0 {
        (u - limits.0).max(di)
    } else {
        0.0
    };
    if excess == 0.0 {
        return integral + step;
    }
    let held = if conditional {
        1.0
    } else {
        coeff * (excess / di)
    };
    integral + step * (1.0 - held.clamp(0.0, 1.0))
}
