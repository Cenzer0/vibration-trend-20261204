# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty
[u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

`main.py` (Python 3.13, standard library only) reads one JSON line per test
case from `$MAKEFUN_INPUT_DIR/<id>.in` (`timestamps` + `values`) and writes
one JSON line `{"label": ..., "onset_time": ...}` to
`$MAKEFUN_OUTPUT_DIR/<id>.out`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`.

## Approach

1. **Inactive (floor) readings** are separated from active readings by
   repeatedly splitting at the largest log-value gap, accepting the split
   only when the low cluster is a genuine floor (far below the active
   median, or interleaved in time with the active readings).
2. **Rules A/B**: fewer than 15 active readings, or an active span under
   14 days, means `insufficient_data`.
3. **Glitches** (isolated readings > 2.5x or < 0.4x the median of their
   neighbours) are replaced by the neighbour median.
4. **Spike check**: a sustained run of the 7-reading median level above
   1.35x the baseline, with a peak and a recovery back toward the baseline,
   is `spike_recovery`. Runs starting before a confirmed pre-baseline are
   rejected, so downward steps are not mistaken for spikes.
5. **Changepoint scan**: a linear+linear fit in log space over the smoothed
   level (prefix sums, O(n)) finds the best kink; significance gates
   (SSE vs constant and vs single-line fits) plus an elevation gate
   (>= 1.18x the pre-change median) decide whether a change is real.
6. **Shape**: post-change thirds decide between `sustained_rise`
   (last third >= 1.3x first third), `spike_recovery` (last third
   collapsed back toward baseline), and `step_stable`. Onsets use a
   geometric-midpoint level crossing for steps and a local log-slope jump
   (cross-checked against a level threshold) for rises.
7. **Rule C**: a departure confined to the last 2-5 elevated readings,
   with the onset bracket under 7 days from the end, is
   `insufficient_data`; a strong visible departure is classified as a
   change instead.

Deterministic (no randomness, no wall-clock use) and fast: ~0.3 s on a
30,000-point series (limit 1.2 s per test).

## Tests

Passes all 8 public examples (label + onset within the checker's
tolerance) and 35/39 synthetic robustness cases (no-change drift, steps
with overshoot/gaps, spikes with recovery, two-stage rises, restart
transients, tail-departure rule-C cases). The 4 misses are deliberately
harsh stretch cases: a 1.6x total rise under 7% noise (onset is below the
noise floor) and a 1.5x spike in one seed.

## License

MIT — see `LICENSE`.
