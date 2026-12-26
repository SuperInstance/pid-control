//! Auto-tuning via relay method and Ziegler-Nichols.

use crate::tuning::{TuningParams, ZieglerNichols};

/// Why the relay experiment gave no tuning.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TuneError {
    /// The measurement did not complete a swing through the setpoint and back
    /// with at least [`MIN_HALF_SAMPLES`] samples on each side. A plant without
    /// enough lag only chatters at the sample rate, which is not an oscillation.
    NotOscillating,
    /// It swings, but period or amplitude still vary by more than 10 %.
    NotSteady,
    /// A sample was NaN or infinite, `dt` was not above zero, or the settings
    /// of the experiment are invalid.
    BadInput,
}

impl std::fmt::Display for TuneError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::NotOscillating => "the plant does not oscillate under the relay",
            Self::NotSteady => "the oscillation has not become steady",
            Self::BadInput => "the experiment was given invalid input",
        })
    }
}

impl std::error::Error for TuneError {}

/// Fewest samples in each half of an oscillation for it to be believed.
pub const MIN_HALF_SAMPLES: usize = 5;
const MAX_CYCLES: usize = 1000;
const MAX_STEPS: usize = 10_000_000;

#[derive(Debug, Clone, Copy)]
struct Cycle {
    period: f64,
    amplitude: f64,
}

/// State of the auto-tuner relay experiment.
#[derive(Debug, Clone)]
pub struct AutoTuner {
    /// Relay amplitude
    pub relay_amplitude: f64,
    /// Setpoint for the relay experiment
    pub setpoint: f64,
    cycles: Vec<Cycle>,
    target_cycles: usize,
    relay_high: Option<bool>,
    half_samples: usize,
    half_long_enough: bool,
    cycle_start: Option<f64>,
    low: f64,
    high: f64,
    time: f64,
    bad_input: bool,
    done: bool,
}

impl AutoTuner {
    /// Create a new auto-tuner using the relay feedback method. The relay
    /// switches between `+relay_amplitude` and `-relay_amplitude`.
    pub fn new(setpoint: f64, relay_amplitude: f64) -> Self {
        Self {
            relay_amplitude,
            setpoint,
            cycles: Vec::new(),
            target_cycles: 4,
            relay_high: None,
            half_samples: 0,
            half_long_enough: true,
            cycle_start: None,
            low: f64::INFINITY,
            high: f64::NEG_INFINITY,
            time: 0.0,
            bad_input: !(setpoint.is_finite()
                && relay_amplitude.is_finite()
                && relay_amplitude > 0.0),
            done: false,
        }
    }

    /// Number of steady cycles to require (2 to 1000).
    pub fn with_cycles(mut self, n: usize) -> Self {
        self.target_cycles = n.clamp(2, MAX_CYCLES);
        self
    }

    /// Feed one measurement sample, returns the relay output to apply.
    ///
    /// Returns 0 once done, and for bad input (which also makes
    /// [`result`](Self::result) fail).
    pub fn update(&mut self, measurement: f64, dt: f64) -> f64 {
        if !(measurement.is_finite() && dt.is_finite() && dt > 0.0) {
            self.bad_input = true;
        }
        if self.done || self.bad_input {
            return 0.0;
        }
        self.time += dt;
        let high_now = measurement < self.setpoint;
        if let Some(was_high) = self.relay_high {
            if was_high != high_now {
                let long_enough = self.half_samples >= MIN_HALF_SAMPLES;
                self.half_samples = 0;
                // A cycle runs from one switch to "high" to the next.
                if high_now {
                    if let Some(start) = self.cycle_start {
                        if long_enough && self.half_long_enough {
                            self.cycles.push(Cycle {
                                period: self.time - start,
                                amplitude: (self.high - self.low) / 2.0,
                            });
                            if self.cycles.len() > self.target_cycles {
                                self.cycles.remove(0);
                            }
                            self.done = self.steady();
                        } else {
                            self.cycles.clear();
                        }
                    }
                    self.cycle_start = Some(self.time);
                    self.low = f64::INFINITY;
                    self.high = f64::NEG_INFINITY;
                }
                self.half_long_enough = long_enough;
            }
        }
        self.relay_high = Some(high_now);
        self.half_samples += 1;
        self.low = self.low.min(measurement);
        self.high = self.high.max(measurement);
        if self.done {
            0.0
        } else if high_now {
            self.relay_amplitude
        } else {
            -self.relay_amplitude
        }
    }

    fn means(&self) -> (f64, f64) {
        let n = self.cycles.len() as f64;
        let period = self.cycles.iter().map(|c| c.period).sum::<f64>() / n;
        let amplitude = self.cycles.iter().map(|c| c.amplitude).sum::<f64>() / n;
        (period, amplitude)
    }

    fn steady(&self) -> bool {
        let (period, amplitude) = self.means();
        self.cycles.len() >= self.target_cycles
            && amplitude > 0.0
            && self.cycles.iter().all(|c| {
                (c.period - period).abs() <= 0.1 * period
                    && (c.amplitude - amplitude).abs() <= 0.1 * amplitude
            })
    }

    /// Check if auto-tuning is complete.
    pub fn is_done(&self) -> bool {
        self.done && !self.bad_input
    }

    /// Ultimate gain and period, or why there are none.
    ///
    /// The gain is the describing-function estimate `4 d / (pi a)`, so it is an
    /// approximation, rougher when the oscillation is far from a sine wave.
    pub fn result(&self) -> Result<(f64, f64), TuneError> {
        if self.bad_input {
            return Err(TuneError::BadInput);
        }
        if !self.done {
            return Err(if self.cycles.is_empty() {
                TuneError::NotOscillating
            } else {
                TuneError::NotSteady
            });
        }
        let (period, amplitude) = self.means();
        let ku = 4.0 * self.relay_amplitude / (std::f64::consts::PI * amplitude);
        Ok((ku, period))
    }

    /// [`result`](Self::result) without the reason.
    pub fn ultimate_params(&self) -> Option<(f64, f64)> {
        self.result().ok()
    }

    /// Compute PID tuning parameters from the relay experiment.
    pub fn compute_pid_tuning(&self) -> Option<TuningParams> {
        let (ku, tu) = self.ultimate_params()?;
        Some(ZieglerNichols::pid_classic(ku, tu))
    }
}

/// Run a simulated relay auto-tune experiment on a first-order plant with dead
/// time. At most 10 million steps are simulated.
pub fn simulate_auto_tune(
    plant_gain: f64,
    plant_time_const: f64,
    plant_dead_time: f64,
    setpoint: f64,
    relay_amplitude: f64,
    dt: f64,
    duration: f64,
) -> AutoTuner {
    let mut tuner = AutoTuner::new(setpoint, relay_amplitude);
    let valid = plant_gain.is_finite()
        && plant_time_const.is_finite()
        && plant_time_const > 0.0
        && plant_dead_time.is_finite()
        && plant_dead_time >= 0.0
        && dt.is_finite()
        && dt > 0.0
        && duration.is_finite();
    let delay = (plant_dead_time / dt).round();
    if !valid || delay > MAX_STEPS as f64 {
        tuner.bad_input = true;
        return tuner;
    }
    let delay = delay as usize;
    let steps = ((duration / dt) as usize).min(MAX_STEPS);
    let decay = 1.0 - (-dt / plant_time_const).exp();
    let mut in_flight = std::collections::VecDeque::new();
    let mut measurement = 0.0;
    for _ in 0..steps {
        in_flight.push_back(tuner.update(measurement, dt));
        let input = if in_flight.len() > delay {
            in_flight.pop_front().unwrap_or(0.0)
        } else {
            0.0
        };
        measurement += (input * plant_gain - measurement) * decay;
        if tuner.done {
            break;
        }
    }
    tuner
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_auto_tuner_creation() {
        let at = AutoTuner::new(1.0, 0.5);
        assert!(!at.is_done());
        assert!((at.relay_amplitude - 0.5).abs() < 1e-9);
    }

    #[test]
    fn test_relay_switching() {
        let mut at = AutoTuner::new(0.0, 1.0);
        let out1 = at.update(0.5, 0.01); // error < 0
        assert!((out1 + 1.0).abs() < 1e-9);
        let out2 = at.update(-0.5, 0.01); // error > 0
        assert!((out2 - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_simulated_auto_tune() {
        let result = simulate_auto_tune(2.0, 1.0, 0.1, 0.0, 0.5, 0.001, 20.0);
        assert!(result.is_done());
    }

    #[test]
    fn test_ultimate_params_computation() {
        let result = simulate_auto_tune(2.0, 1.0, 0.1, 0.0, 0.5, 0.001, 30.0);
        let (ku, tu) = result.ultimate_params().expect("oscillates");
        assert!(ku > 0.0, "ku={}", ku);
        assert!(tu > 0.0, "tu={}", tu);
    }

    #[test]
    fn test_pid_tuning_from_auto_tune() {
        let result = simulate_auto_tune(2.0, 1.0, 0.1, 0.0, 0.5, 0.001, 30.0);
        let tuning = result.compute_pid_tuning().expect("oscillates");
        assert!(tuning.kp > 0.0);
    }

    #[test]
    fn test_auto_tuner_with_cycles() {
        let at = AutoTuner::new(1.0, 0.5).with_cycles(6);
        assert_eq!(at.target_cycles, 6);
    }
}
