# pid-control

PID controller library for Rust with anti-windup, bumpless transfer, cascade control, and Ziegler-Nichols auto-tuning.

## Features

- **Core PID**: Proportional, integral, derivative terms with configurable gains and output limits
- **Anti-Windup**: Clamping, back-calculation, and conditional integration strategies
- **Bumpless Transfer**: `AntiWindupPid::bumpless_transfer` preloads the integral; no spike when the measurement is at the setpoint
- **Tuning Methods**: Ziegler-Nichols (classic, some-overshoot, no-overshoot), Tyreus-Luyben, Cohen-Coon, IMC
- **Cascade Control**: Dual-loop and multi-loop cascade PID architectures
- **Auto-Tuning**: Relay feedback method for automatic PID parameter estimation
- **Zero Dependencies**: Pure `std` Rust, no external crates

## Usage

```rust
use robo_pid_control::PidController;

let mut pid = PidController::new(2.0, 0.5, 0.1)
    .with_output_limits(-10.0, 10.0);

let dt = 0.01;
let mut measurement = 0.0;
for _ in 0..1000 {
    let output = pid.update(1.0, measurement, dt);
    measurement += output * dt;
}
```

A step with a bad `dt`, NaN input or inverted limits changes nothing and repeats
the previous output; `try_update` returns the reason instead. Anti-windup only
holds back new integral, so it never drives the output against the error.

## Auto-tuning

```rust
use robo_pid_control::auto_tune::simulate_auto_tune;

// First-order plant with 0.1 s dead time.
let run = simulate_auto_tune(2.0, 1.0, 0.1, 0.0, 0.5, 0.001, 30.0);
let (ku, tu) = run.result().expect("this plant oscillates");
assert!(ku > 0.0 && tu > 0.0);

// Without dead time it only chatters, and that is reported.
let run = simulate_auto_tune(2.0, 1.0, 0.0, 0.0, 0.5, 0.001, 30.0);
assert!(run.result().is_err());
```

The ultimate gain is the usual relay estimate and is approximate. A setpoint far
from zero makes the oscillation lopsided and the estimate rougher.

## Install

```sh
cargo add robo-pid-control
```

## Version history

See crates.io. Changes are in `CHANGELOG.md`.

## Modules

- `pid` — Core PID controller
- `anti_windup` — Anti-windup strategies
- `tuning` — Ziegler-Nichols and other tuning methods
- `cascade` — Cascade and multi-loop controllers
- `auto_tune` — Relay feedback auto-tuning

## License

MIT
