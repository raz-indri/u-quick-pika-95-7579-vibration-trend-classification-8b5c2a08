[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/raz-indri/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/raz-indri/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Classifies a vibration amplitude series into one of five trends and
estimates the onset of the change: `sustained_rise`, `step_stable`,
`spike_recovery`, `no_change`, or `insufficient_data` (rules A/B/C).

## Method

All levels are compared in log10 space with medians throughout, so
glitches, daily/weekly cycles, and heavy-tailed noise cannot move the
level:

1. Split low "inactive floor" readings from active ones — by the
   largest log-gap with a real population on both sides, plus a
   time-block detector for floor blocks whose values overlap the
   active range.
2. Apply rules A/B on the active set (fewer than 15 active readings,
   or active span under 14 days).
3. Scan split points with binned medians: the best split detects a
   departure of at least 15% (post-window median minus pre-window
   median), with confirmation windows on the raw readings.
4. Walk the smoothed curve back from the split to the departure's
   start and read the onset off the plateau end.
5. Classify the post-onset trajectory: spike (peak then recovery,
   excluding brief restart transients right after a gap), sustained
   rise (level keeps climbing past the transition week), else step
   (new plateau).
6. If nothing is confirmed, apply rule C to a short elevated tail
   (a restart transient after a gap does not trigger it).

## Run

```sh
MAKEFUN_INPUT_DIR=input MAKEFUN_OUTPUT_DIR=output python3 main.py
```

Python 3.13 standard library only, no network, no assets.
