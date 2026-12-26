use robo_pid_control::PidController;

#[test]
fn saturating_p_term_does_not_reverse_the_output_at_setpoint() {
    let mut pid = PidController::new(10.0, 1.0, 0.0).with_output_limits(-1.0, 1.0);
    for _ in 0..50 {
        assert_eq!(pid.update(1.0, 0.0, 0.01), 1.0);
    }
    let out = pid.update(1.0, 1.0, 0.01);
    assert!(
        out >= 0.0,
        "output {out} at setpoint after only positive error"
    );
}

use robo_pid_control::anti_windup::{AntiWindupConfig, AntiWindupPid};
use robo_pid_control::auto_tune::{simulate_auto_tune, AutoTuner, TuneError};
use robo_pid_control::PidError;

fn rng(seed: &mut u64) -> f64 {
    *seed ^= *seed << 13;
    *seed ^= *seed >> 7;
    *seed ^= *seed << 17;
    (*seed % 10_000) as f64 / 10_000.0
}

/// Independent reference: add the increment in tiny pieces, stopping at the limit.
#[test]
fn integral_matches_piecewise_reference() {
    let mut s = 7u64;
    for _ in 0..200 {
        let (kp, ki) = (rng(&mut s) * 5.0, 0.1 + rng(&mut s) * 5.0);
        let mut pid = PidController::new(kp, ki, 0.0).with_output_limits(-1.0, 1.0);
        let mut i = 0.0;
        for _ in 0..30 {
            let (sp, m) = (rng(&mut s) * 4.0 - 2.0, rng(&mut s) * 4.0 - 2.0);
            let out = pid.update(sp, m, 0.1);
            let piece = (sp - m) * 0.1 / 2000.0;
            for _ in 0..2000 {
                let u = kp * (sp - m) + ki * (i + piece);
                if (piece > 0.0 && u <= 1.0) || (piece < 0.0 && u >= -1.0) {
                    i += piece;
                }
            }
            assert!((pid.integral_term() - i).abs() < 1e-3);
            assert!((out - (kp * (sp - m) + ki * i).clamp(-1.0, 1.0)).abs() < 1e-2);
        }
    }
}

/// Runs a saturating step on a plant and checks sign and settling.
fn closed_loop(second_order: bool, step: &mut dyn FnMut(f64) -> f64) {
    let (dt, mut y, mut v, mut min_error) = (0.01, 0.0, 0.0, f64::INFINITY);
    for _ in 0..6000 {
        let e: f64 = 1.0 - y;
        min_error = f64::min(min_error, e);
        let u = step(y);
        // Until the error has ever been negative, the output cannot be.
        if min_error >= 0.0 && !second_order {
            assert!(u >= 0.0, "u={u} y={y}");
        }
        if second_order {
            v += (u - 1.5 * v - y) * dt;
            y += v * dt;
        } else {
            y += (u - y) * dt;
        }
    }
    assert!((y - 1.0).abs() < 0.02, "y={y}");
}

#[test]
fn closed_loops_on_first_and_second_order_plants() {
    for second in [false, true] {
        let mut pid = PidController::new(8.0, 2.0, if second { 3.0 } else { 0.0 })
            .with_output_limits(-1.5, 1.5);
        closed_loop(second, &mut |y| pid.update(1.0, y, 0.01));
        for config in [
            AntiWindupConfig::back_calc(1.0),
            AntiWindupConfig::conditional(),
        ] {
            let mut pid = AntiWindupPid::new(8.0, 2.0, if second { 3.0 } else { 0.0 }, config)
                .with_output_limits(-1.5, 1.5);
            closed_loop(second, &mut |y| pid.update(1.0, y, 0.01));
        }
    }
}

#[test]
fn bad_input_is_refused_and_leaves_state_alone() {
    let mut pid = PidController::new(1.0, 1.0, 1.0);
    let good = pid.update(1.0, 0.0, 0.1);
    for (m, dt) in [(f64::NAN, 0.1), (0.0, 0.0), (0.0, -1.0), (0.0, f64::NAN)] {
        assert!(pid.try_update(1.0, m, dt).is_err());
        assert_eq!(pid.update(1.0, m, dt), good);
    }
    assert!(pid.update(1.0, 0.0, 0.1).is_finite());
    let mut pid = PidController::new(1.0, 0.0, 0.0).with_output_limits(1.0, -1.0);
    assert_eq!(pid.try_update(1.0, 0.0, 0.1), Err(PidError::BadLimits));
}

#[test]
fn relay_estimate_is_near_the_analytic_value() {
    // FOPDT K=2, tau=1, theta=0.2: phase crossover w solves w*theta + atan(w*tau) = pi.
    let (mut lo, mut hi) = (0.1f64, 100.0f64);
    for _ in 0..100 {
        let w = (lo + hi) / 2.0;
        if w * 0.2 + w.atan() < std::f64::consts::PI {
            lo = w;
        } else {
            hi = w;
        }
    }
    let (ku_true, tu_true) = (
        (1.0 + lo * lo).sqrt() / 2.0,
        2.0 * std::f64::consts::PI / lo,
    );
    let (ku, tu) = simulate_auto_tune(2.0, 1.0, 0.2, 0.0, 0.5, 0.001, 60.0)
        .result()
        .unwrap();
    assert!((tu / tu_true - 1.0).abs() < 0.1, "tu {tu} vs {tu_true}");
    assert!((ku / ku_true - 1.0).abs() < 0.3, "ku {ku} vs {ku_true}");
}

#[test]
fn plants_that_do_not_oscillate_are_errors() {
    // No lag: chatter only. Unreachable setpoint: never crosses.
    for run in [
        simulate_auto_tune(2.0, 1.0, 0.0, 0.0, 0.5, 0.001, 30.0),
        simulate_auto_tune(2.0, 1.0, 0.1, 5.0, 0.5, 0.001, 30.0),
    ] {
        assert_eq!(run.result(), Err(TuneError::NotOscillating));
    }
    let mut tuner = AutoTuner::new(0.0, 1.0);
    tuner.update(f64::NAN, 0.1);
    assert_eq!(tuner.result(), Err(TuneError::BadInput));
}

#[test]
fn refused_multi_cascade_step_repeats_the_previous_output() {
    let pid = robo_pid_control::PidController::new(2.0, 0.5, 0.0);
    let mut c = robo_pid_control::cascade::MultiCascade::new(vec![pid.clone(), pid]);
    let good = c.update(1.0, &[0.0, 0.0], 0.1);
    assert!(good != 0.0);
    assert_eq!(c.update(1.0, &[f64::NAN, 0.0], 0.1), good);
    assert_eq!(c.update(1.0, &[0.0], 0.1), good);
}
