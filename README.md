# Vibration Trend Classifier

[![Bounty](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Anonymus22/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Anonymus22/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classifies an irregularly sampled vibration series and estimates when its
baseline changed. Entry for the make.fun bounty
[Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

## Usage

Python 3.13 standard library only, no dependencies:

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

`main.py` reads each `<stem>.in` (one UTF-8 JSON line with `timestamps` and
`values`) from `MAKEFUN_INPUT_DIR` (default `/input`) and writes
`<stem>.out` (one UTF-8 JSON line with `label` and `onset_time`) to
`MAKEFUN_OUTPUT_DIR` (default `/output`).

## Labels

- `sustained_rise` - the baseline keeps rising through the end
- `step_stable` - the baseline moves to a persistent higher plateau
- `spike_recovery` - a genuine multi-reading elevation that recovers
- `no_change` - the baseline stays essentially unchanged
- `insufficient_data` - rules A (fewer than 15 active readings), B (active
  span under 14 days), or C (a clear upward departure only at the very end,
  2-5 elevated readings within 7 days)

## How it works

1. **Inactive floor** - low readings are separated from the active baseline
   by the biggest log-gap in the sorted values (runs of 3+), so inactive
   periods logging a floor level never count as the baseline.
2. **Glitches** - a reading that deviates 5x from both immediate neighbours
   is ignored (but still counts as a timestamp for rules A/B).
3. **Upper level** - a rolling q75 (window 9) of log values is stable under
   recurring operating levels that would otherwise mask or mimic a change.
4. **Changepoint scan** - the biggest sustained jump between a pre window
   and a post window on that level; a time-based (21-day) fallback scan
   covers densely sampled series where a reading-count window spans too
   little time.
5. **Classification** - a confirmed change (>=6 readings before onset
   spanning >=10 days, >=7 at/after onset spanning >=14 days) is a rise when
   the post-change level keeps climbing, a spike when it peaks and recovers,
   otherwise a step.
6. **Onset** - steps/spikes: the first reading crossing the midpoint
   between the pre-change level and the post-change level. Rises: the knee
   of a flat+line fit, averaged between raw space and log space (the raw
   knee lands late on convex rises, the log knee early on linear ones).

## Results

- Public examples: **8/8** (house checker), including exact onsets for the
  two step cases (74.088 and 50.9925).
- 13 synthetic hidden-test-style cases (rules A/B/C, two-stage and
  accelerating rises, step across a gap, small +25% step, restart transient,
  weekly cycles, dense 30,000-reading slow rise): **13/13**.
- Runtime: ~0.05 s per public case, ~0.3 s for a 30,000-reading case
  (cap is 1.2 s). Output is byte-identical across repeated runs.

## License

MIT - see `LICENSE`.
