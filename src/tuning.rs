//! Ziegler-Nichols and other tuning methods.

/// Tuning parameters (Kp, Ki, Kd).
#[derive(Debug, Clone, Copy)]
pub struct TuningParams {
    pub kp: f64,
    pub ki: f64,
    pub kd: f64,
}

impl TuningParams {
    fn invalid() -> Self {
        Self {
            kp: f64::NAN,
            ki: f64::NAN,
            kd: f64::NAN,
        }
    }
}

/// Result of a step response analysis.
#[derive(Debug, Clone)]
pub struct StepResponse {
    /// Process gain
    pub gain: f64,
    /// Time constant (seconds)
    pub time_constant: f64,
    /// Dead time (seconds)
    pub dead_time: f64,
}

impl StepResponse {
    /// Estimate a first-order-plus-dead-time model from a step test (two-point
    /// method: the times at 28.3 % and 63.2 % of the change). `data` is
    /// (time, value) pairs from the moment a step of `step_size` is applied,
    /// with strictly rising times, ending after the response has settled.
    ///
    /// Returns `None` if the data cannot support an estimate: too short, not
    /// finite, no change, or the last tenth still moving.
    pub fn from_step_data(data: &[(f64, f64)], step_size: f64) -> Option<Self> {
        if data.len() < 3 || !step_size.is_finite() || step_size == 0.0 {
            return None;
        }
        if !data.iter().all(|&(t, v)| t.is_finite() && v.is_finite())
            || !data.windows(2).all(|w| w[1].0 > w[0].0)
        {
            return None;
        }
        let (t0, v0) = data[0];
        let change = data[data.len() - 1].1 - v0;
        if change == 0.0 || !change.is_finite() {
            return None;
        }
        let tail = &data[data.len() - (data.len() / 10).max(2)..];
        let end = data[data.len() - 1].1;
        if tail
            .iter()
            .any(|&(_, v)| ((v - end) / change).abs() > 0.025)
        {
            return None;
        }
        let crossing = |level: f64| {
            data.windows(2).find_map(|w| {
                let y0 = (w[0].1 - v0) / change;
                let y1 = (w[1].1 - v0) / change;
                (y0 < level && y1 >= level)
                    .then(|| w[0].0 + (w[1].0 - w[0].0) * (level - y0) / (y1 - y0) - t0)
            })
        };
        let t28 = crossing(0.283)?;
        let t63 = crossing(0.632)?;
        let time_constant = 1.5 * (t63 - t28);
        let gain = change / step_size;
        if !(time_constant > 0.0 && time_constant.is_finite() && gain.is_finite()) {
            return None;
        }
        Some(StepResponse {
            gain,
            time_constant,
            dead_time: (t63 - time_constant).max(0.0),
        })
    }
}

/// Ziegler-Nichols tuning methods.
pub struct ZieglerNichols;

impl ZieglerNichols {
    /// Classic Ziegler-Nichols PID tuning from ultimate gain and period.
    /// `ku` = ultimate gain, `tu` = ultimate period.
    pub fn pid_classic(ku: f64, tu: f64) -> TuningParams {
        TuningParams {
            kp: 0.6 * ku,
            ki: 1.2 * ku / tu,
            kd: 0.075 * ku * tu,
        }
    }

    /// Ziegler-Nichols PI tuning.
    pub fn pi_classic(ku: f64, tu: f64) -> TuningParams {
        TuningParams {
            kp: 0.45 * ku,
            ki: 0.54 * ku / tu,
            kd: 0.0,
        }
    }

    /// Ziegler-Nichols P-only tuning.
    pub fn p_classic(ku: f64) -> TuningParams {
        TuningParams {
            kp: 0.5 * ku,
            ki: 0.0,
            kd: 0.0,
        }
    }

    /// Some-overshoot PID (modified Z-N): Kp = Ku/3, Ti = Tu/2, Td = Tu/3.
    pub fn pid_some_overshoot(ku: f64, tu: f64) -> TuningParams {
        TuningParams {
            kp: ku / 3.0,
            ki: 2.0 * ku / (3.0 * tu),
            kd: ku * tu / 9.0,
        }
    }

    /// No-overshoot PID (modified Z-N).
    pub fn pid_no_overshoot(ku: f64, tu: f64) -> TuningParams {
        TuningParams {
            kp: 0.2 * ku,
            ki: 0.4 * ku / tu,
            kd: 0.066 * ku * tu,
        }
    }

    /// Tyreus-Luyben PID tuning: Kp = Ku/2.2, Ti = 2.2 Tu, Td = Tu/6.3.
    pub fn tyreus_luyben_pid(ku: f64, tu: f64) -> TuningParams {
        let kc = ku / 2.2;
        TuningParams {
            kp: kc,
            ki: kc / (2.2 * tu),
            kd: kc * tu / 6.3,
        }
    }

    /// Cohen-Coon PID tuning from a first-order-plus-dead-time model.
    ///
    /// `gain` must be non-zero and both times above zero. Otherwise the gains
    /// are NaN, which [`PidController::try_update`](crate::PidController::try_update)
    /// refuses.
    pub fn cohen_coon(gain: f64, time_const: f64, dead_time: f64) -> TuningParams {
        if !(gain.is_finite() && gain != 0.0 && time_const > 0.0 && dead_time > 0.0) {
            return TuningParams::invalid();
        }
        let r = dead_time / time_const;
        let kc = (time_const / dead_time) * (4.0 / 3.0 + r / 4.0) / gain;
        let ti = dead_time * (32.0 + 6.0 * r) / (13.0 + 8.0 * r);
        let td = dead_time * 4.0 / (11.0 + 2.0 * r);
        TuningParams {
            kp: kc,
            ki: kc / ti,
            kd: kc * td,
        }
    }

    /// Internal Model Control (IMC) PID tuning (Rivera et al.) with closed-loop
    /// time constant `lambda`. Bad input gives NaN gains, as in
    /// [`cohen_coon`](Self::cohen_coon).
    pub fn imc_pid(gain: f64, time_const: f64, dead_time: f64, lambda: f64) -> TuningParams {
        if !(gain.is_finite()
            && gain != 0.0
            && time_const > 0.0
            && dead_time >= 0.0
            && lambda > 0.0)
        {
            return TuningParams::invalid();
        }
        let kc = (2.0 * time_const + dead_time) / (gain * (2.0 * lambda + dead_time));
        let ti = time_const + dead_time / 2.0;
        let td = time_const * dead_time / (2.0 * time_const + dead_time);
        TuningParams {
            kp: kc,
            ki: kc / ti,
            kd: kc * td,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_zn_pid_classic() {
        let t = ZieglerNichols::pid_classic(10.0, 2.0);
        assert!((t.kp - 6.0).abs() < 1e-9);
        assert!((t.ki - 6.0).abs() < 1e-9);
        assert!((t.kd - 1.5).abs() < 1e-9);
    }

    #[test]
    fn test_zn_pi_classic() {
        let t = ZieglerNichols::pi_classic(10.0, 2.0);
        assert!((t.kp - 4.5).abs() < 1e-9);
        assert!((t.ki - 2.7).abs() < 1e-9);
        assert!((t.kd).abs() < 1e-9);
    }

    #[test]
    fn test_zn_p_classic() {
        let t = ZieglerNichols::p_classic(10.0);
        assert!((t.kp - 5.0).abs() < 1e-9);
    }

    #[test]
    fn test_cohen_coon_tuning() {
        let t = ZieglerNichols::cohen_coon(1.0, 10.0, 2.0);
        assert!(t.kp > 0.0);
        assert!(t.ki > 0.0);
        assert!(t.kd > 0.0);
    }

    #[test]
    fn test_imc_tuning() {
        let t = ZieglerNichols::imc_pid(1.0, 10.0, 2.0, 1.0);
        assert!(t.kp > 0.0);
        assert!(t.ki > 0.0);
        assert!(t.kd > 0.0);
    }

    #[test]
    fn test_step_response_analysis() {
        let data: Vec<(f64, f64)> = vec![
            (0.0, 0.0),
            (0.5, 0.0),
            (1.0, 0.1),
            (2.0, 0.4),
            (3.0, 0.7),
            (5.0, 0.9),
            (8.0, 0.98),
            (10.0, 1.0),
        ];
        let resp = StepResponse::from_step_data(&data, 1.0).unwrap();
        assert!(resp.gain > 0.0);
        assert!(resp.time_constant > 0.0);
    }

    #[test]
    fn test_tyreus_luyben() {
        let t = ZieglerNichols::tyreus_luyben_pid(10.0, 2.0);
        assert!(t.kp > 0.0);
        assert!(t.ki > 0.0);
        assert!(t.kd > 0.0);
        // More conservative: lower Kp than classic Z-N
        let classic = ZieglerNichols::pid_classic(10.0, 2.0);
        assert!(t.kp < classic.kp);
    }

    #[test]
    fn test_no_overshoot_more_conservative() {
        let no_os = ZieglerNichols::pid_no_overshoot(10.0, 2.0);
        let some_os = ZieglerNichols::pid_some_overshoot(10.0, 2.0);
        assert!(no_os.kp < some_os.kp);
    }
}
