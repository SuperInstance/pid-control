# Changelog

## 0.2.0

- Anti-windup no longer removes integral gathered earlier; a saturating
  proportional term could drive the output to the opposite limit.
- `try_update` added; bad input no longer poisons controller state.
- Auto-tuner measures real amplitude and period, rejects chatter and unsteady
  runs, and `result()` says why. The simulation honours dead time.
- Cohen-Coon, IMC, Tyreus-Luyben and some-overshoot gains now follow the
  published formulas. Step-response fit uses the two-point method.
- `MultiCascade::update` no longer panics on a wrong measurement count.
