# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/stfu-onad/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/stfu-onad/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[View the bounty on make.fun](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`.

## What it does

`main.py` (Python 3.13, standard library only) reads one irregularly
sampled vibration series from `MAKEFUN_INPUT_DIR` (`/input` by default) and
writes `{"label": ..., "onset_time": ...}` to `MAKEFUN_OUTPUT_DIR`
(`/output` by default) under the same stem. Labels: `sustained_rise`,
`step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

## Method (all in log10 space)

1. **Floor separation** — inactive "floor" readings are the low cluster cut
   off by the largest log-value gap, validated by time-pattern checks
   (interleaving with active readings, same level across a block, or a
   leading sensor-floor block). A stable, long sub-cluster above a big
   internal gap is a genuine lower plateau instead, and the split moves.
2. **Glitch removal** — isolated readings far from both neighbours.
3. **Rules A / B** — fewer than 15 active readings, or an active span under
   14 days, is `insufficient_data`.
4. **Robust profile** — medians of ~13 time windows; a spike that recovers,
   then a persistent step / sustained rise via a change-point scan (onset
   refined at reading level: two-level least squares for steps, a level-shift
   scan for rises), then the tail-only rule C (2–5 elevated readings at the
   very end with tail time under 7 days); otherwise `no_change`.

Deterministic: no randomness, no clock, no network. Runs in ~0.05 s per
public case and ~0.25 s for a 30 000-reading case (cap is 1.2 s).

## Local verification (honest, kit's own tools)

- House checker on the 8 public examples: **8/8 PASS**.
- House scorer (dev phase): **score 100, tests_passed 8/8**.
- 14 additional synthetic cases built from the brief (step across a gap,
  ramp step, step with no floor readings, small 1.25x step, spike with full
  and partial recovery, log-linear and two-stage rises, recurring operating
  levels, slow drift, rules A / B / C): **14/14 correct labels**, onsets
  within the 4-day tolerance of the true onsets.
- Two runs over the public examples produce byte-identical outputs.

## License

MIT. See `LICENSE`.
