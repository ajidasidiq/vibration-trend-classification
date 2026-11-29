# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty of the same name. `main.py` (Python 3.13,
standard library only) reads one JSON line `{"timestamps": [...],
"values": [...]}` from `MAKEFUN_INPUT_DIR/<id>.in` and writes one JSON
line `{"label": ..., "onset_time": ...}` to `MAKEFUN_OUTPUT_DIR/<id>.out`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`.

Method, all in log10 amplitude:

1. Split inactive floor readings from active readings: the floor is a
   low cluster separated from the active cluster by a large gap in
   sorted log values (with a level-cut fallback when transitional
   readings bridge the gap). A gap only counts as a floor split when
   the low side is far below the active level or is interleaved in
   time with active readings, so a genuine earlier level is never
   mistaken for a floor.
2. Drop isolated glitches with a neighbour-median filter.
3. Apply the brief's insufficient-data rules A (fewer than 15 active
   readings) and B (active span under 14 days) on the full active set.
4. Detect a change with a long-window (10 vs 10 readings) median shift
   that is statistically significant, with a smoothed-peak fallback
   for narrow spikes. Refine the onset as the earliest split whose
   next 4 readings are all above the 75th percentile of the 15
   readings before it (the upper recurring operating level) and whose
   next 7 readings stay above it — a cycle peak falls back, a real
   change does not.
5. Classify the post-onset shape: recovery toward baseline is a
   spike, a still-climbing late level is a sustained rise, otherwise
   a step. With no confirmed change, rule C (a clear departure only
   in the last 2–5 readings, too recent to judge) gives
   `insufficient_data`, else `no_change`.

Dense series (over 300 readings) are binned to 0.5-day medians for
detection; the active counts and spans for rules A/B and for
confirmation always use the unbinned active set.

Local grade on the kit's 8 public examples: 8/8 (labels correct;
onsets within tolerance, two of them essentially exact).
