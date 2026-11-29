#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from
MAKEFUN_INPUT_DIR/<id>.in and writes {"label": ..., "onset_time": ...}
to MAKEFUN_OUTPUT_DIR/<id>.out.  Stdlib only.

Method (all work in log10 amplitude, where multiplicative changes are
additive and the noise is roughly homoscedastic):
  1. Split inactive floor readings from active readings: the floor is a
     low cluster separated from the active cluster by a large gap in
     sorted log values.  A gap only counts as a floor split when the low
     side is far below the active level or is interleaved in time with
     active readings (a real level change is time-separated and modest).
  2. Drop isolated glitches with a neighbour-median filter.
  3. Apply the brief's insufficient-data rules A (fewer than 15 active
     readings) and B (active span under 14 days) on the full active set.
  4. Smooth the active series with a rolling median, estimate the
     pre-change baseline from the first readings and the noise from the
     median absolute deviation, then find the first sustained crossing
     of baseline + threshold.  Verify the change is confirmed (enough
     readings / span before and after onset).
  5. Classify the post-onset shape: recovery toward baseline -> spike,
     late level still climbing -> sustained rise, otherwise a plateau
     -> step.  If no confirmed change, test rule C (a clear departure
     only in the last 2-5 readings, too recent to judge) -> insufficient,
     else no change.
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    if n % 2:
        return s[n // 2]
    return 0.5 * (s[n // 2 - 1] + s[n // 2])


def mad_sigma(xs, centre):
    if not xs:
        return 0.0
    return 1.4826 * median([abs(x - centre) for x in xs])


def quantile(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    pos = q * (len(s) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(s) - 1)
    return s[lo] + (pos - lo) * (s[hi] - s[lo])


def split_active(ts, ys):
    """Return indices of active readings (log values ys, times ts).

    Finds the lowest large gap in sorted log values that separates a
    plausible inactive floor from the active cluster.
    """
    n = len(ys)
    if n < 4:
        return list(range(n))
    order = sorted(range(n), key=lambda i: ys[i])
    logs = [ys[i] for i in order]
    for j in range(n - 1):
        gap = logs[j + 1] - logs[j]
        if gap < 0.30:
            continue
        low_idx = order[:j + 1]
        high_idx = order[j + 1:]
        if len(low_idx) < 2 or len(high_idx) < 4:
            continue
        hi_med = median([ys[i] for i in high_idx])
        far_below = logs[j] < math.log10(0.12) + hi_med
        # Interleaved in time: active readings occur both before the
        # last floor reading and after the first one.
        lt = [ts[i] for i in low_idx]
        ht = [ts[i] for i in high_idx]
        interleaved = min(ht) < max(lt) and max(ht) > min(lt)
        if far_below or interleaved:
            return sorted(high_idx)
    # No clean gap (the floor may be bridged by transitional readings):
    # fall back to a level cut.  The main operating level is the median
    # of the top quartile; readings far below it are floor, but only
    # when they are interleaved in time with the main level (a genuine
    # earlier level is time-separated and must stay active).
    srt = sorted(ys)
    hi = median(srt[(3 * n) // 4:])
    cut = hi - math.log10(3.5)
    low_idx = [i for i in range(n) if ys[i] <= cut]
    high_idx = [i for i in range(n) if ys[i] > cut]
    if 2 <= len(low_idx) <= 0.7 * n and len(high_idx) >= 4:
        lt = [ts[i] for i in low_idx]
        ht = [ts[i] for i in high_idx]
        if min(ht) < max(lt) and max(ht) > min(lt):
            return sorted(high_idx)
    return list(range(n))


def drop_glitches(ts, ys):
    """Drop isolated single readings far from their neighbours.

    A reading counts as a glitch when it deviates from the median of
    its (up to) four neighbours by more than 0.30 dex while those
    neighbours agree with each other.  Returns kept indices.
    """
    n = len(ys)
    keep = []
    for i in range(n):
        nb = [ys[k] for k in (i - 2, i - 1, i + 1, i + 2)
              if 0 <= k < n]
        if len(nb) >= 3:
            m = median(nb)
            spread = max(nb) - min(nb)
            if abs(ys[i] - m) > 0.30 and spread < 0.30:
                continue
        keep.append(i)
    # Never drop so much that nothing is left to judge.
    return keep if len(keep) >= 4 else list(range(n))


def rolling_median(ys, w=5):
    half = w // 2
    out = []
    for i in range(len(ys)):
        lo = max(0, i - half)
        hi = min(len(ys), i + half + 1)
        out.append(median(ys[lo:hi]))
    return out


def classify(ts, vs):
    n = len(ts)
    if n == 0:
        return "insufficient_data", None
    ys = [math.log10(v) if v > 0 else -9.0 for v in vs]

    act = split_active(ts, ys)
    ats = [ts[i] for i in act]
    ays = [ys[i] for i in act]
    na = len(act)
    # Rules A and B use the full active set, glitches included.
    if na < 15:
        return "insufficient_data", None
    if ats[-1] - ats[0] < 14.0:
        return "insufficient_data", None

    keep = drop_glitches(ats, ays)
    ct0 = [ats[i] for i in keep]
    cy0 = [ays[i] for i in keep]
    m0 = len(ct0)
    if m0 < 15:
        return "insufficient_data", None

    # Dense series (up to 30,000 readings) would make count-based
    # windows span hours instead of days.  Bin to 0.5-day medians
    # when there are many readings; the public examples (~100
    # readings) are unaffected.  Rules A/B and the confirmation
    # counts still use the unbinned active set.
    ct, cy = ct0, cy0
    if m0 > 300:
        bins = {}
        for t, y in zip(ct0, cy0):
            bins.setdefault(int(t // 0.5), []).append((t, y))
        ct = []
        cy = []
        for k in sorted(bins):
            ts_b = [p[0] for p in bins[k]]
            ys_b = [p[1] for p in bins[k]]
            ct.append(median(ts_b))
            cy.append(median(ys_b))
    m = len(ct)

    sm = rolling_median(cy, 5)
    # Baseline from a wide (9-point) smooth, so a brief restart
    # transient of a few readings cannot drag it up; the median over
    # the first quarter averages out daily/weekly cycles.  It is only
    # a fallback for the tail test.  Change detection is two-stage:
    # (1) a long-window (10 vs 10 readings) median shift that is
    # statistically significant -- cycles and restart transients do
    # not survive a 10-reading window; (2) onset refinement by a
    # piecewise fit (flat before, then a step or a rising line),
    # which is what pins a gradual rise's onset instead of the
    # earliest point whose post-window already contains high values.
    sm9 = rolling_median(cy, 9)
    nb = min(20, max(6, m // 4))
    base = median(sm9[:nb])
    resid = [cy[i] - sm[i] for i in range(m)]
    sigma = mad_sigma(resid, median(resid))
    sigma = max(sigma, 0.015)
    thr = max(0.05, 4.0 * sigma / math.sqrt(5.0))
    thr = min(thr, 0.12)

    def lin_sse(xs, ys):
        n = len(xs)
        if n < 5:
            return float("inf")
        mx = sum(xs) / n
        my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        if sxx <= 0:
            return float("inf")
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        b = sxy / sxx
        if b < 0:
            return float("inf")
        a = my - b * mx
        return sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))

    i0 = None
    for i in range(10, m - 9):
        pre10 = cy[i - 10:i]
        post10 = cy[i:i + 10]
        s = median(post10) - median(pre10)
        if s <= 0.05:
            continue
        se = math.sqrt((max(mad_sigma(pre10, median(pre10)), 0.01) ** 2
                        + max(mad_sigma(post10, median(post10)), 0.01) ** 2)
                       / 10.0)
        if s / max(se, 0.008) < 4.5:
            continue
        i0 = i
        break
    if i0 is None:
        # Peak fallback: a narrow spike may not move a 10-reading
        # median enough to trip the scan above, but a smoothed peak
        # well above the early baseline is still a change candidate;
        # the refinement below still has to confirm it (a brief
        # transient fails its 7-reading persistence check).
        peak_i = max(range(m), key=lambda k: sm[k])
        if sm[peak_i] - base > 0.15:
            i0 = peak_i
    if i0 is None:
        return tail_or_none(ct0, cy0, ats, ays, base, thr)

    # Refine the onset: the earliest split whose next 4 readings are
    # all above the median of the 15 before it by >0.045 dex, and whose
    # next 7 readings stay >0.05 dex above it.  Short post windows are
    # what localise the onset (a long post window already contains
    # later, higher values and pulls the estimate early or late); the
    # 15-reading pre median averages out the daily/weekly cycle, and
    # the 7-reading check kills brief transients and cycle peaks.
    best_k = None
    for k in range(max(15, i0 - 20), min(m - 7, i0 + 40) + 1):
        pre = cy[k - 15:k]
        # Reference level: the 75th percentile of the pre window.
        # Series can alternate between recurring operating levels
        # (dev-1: ~8.5 and ~11); the median across regimes is neither,
        # while the upper level is the baseline the change sits on.
        pm = quantile(pre, 0.75)
        post4 = cy[k:k + 4]
        post7 = cy[k:k + 7]
        if median(post4) - pm <= 0.045:
            continue
        if min(post4) <= pm:
            continue
        # No fall-back: every one of the next 7 readings must stay
        # above the pre level (a cycle peak returns to the trough
        # within a few readings; a real change does not).
        if min(post7) <= pm:
            continue
        if median(post7) - pm <= 0.05:
            continue
        best_k = k
        break
    if best_k is None:
        return tail_or_none(ct0, cy0, ats, ays, base, thr)

    j = best_k
    j = best_k
    local_base = quantile(cy[max(0, j - 15):j], 0.75)
    # Confirmation: enough active readings and span on both sides.
    pre_n = sum(1 for t in ats if t < ct[j])
    pre_span = (ct[j - 1] - ats[0]) if j > 0 else 0.0
    post_n = sum(1 for t in ats if t >= ct[j])
    post_span = ats[-1] - ct[j]
    if pre_n < 6 or pre_span < 10.0 or post_n < 7 or post_span < 14.0:
        return tail_or_none(ct0, cy0, ats, ays, base, thr)

    onset = 0.5 * (ct[j - 1] + ct[j]) if j > 0 else ct[j]

    post = cy[j:]
    post_t = ct[j:]
    # Early post level: readings a little after the onset, skipping a
    # finite ramp (a step's ramp readings would otherwise look like
    # the start of a sustained rise).  Fall back to the first 7.
    early = [y for t, y in zip(post_t, post)
             if ct[j] + 2.0 <= t < ct[j] + 9.0] or post[:7]
    early_med = median(early[:7])
    late = post[-7:]
    late_med = median(late)
    peak = max(sm[j:])
    elev = peak - local_base
    if elev < thr:
        return tail_or_none(ct0, cy0, ats, ays, base, thr)

    # Spike: the late level has fallen back most of the way to baseline.
    if late_med - local_base < 0.60 * elev and late_med - local_base < 0.20:
        # Recovery must be real: the late level is well below the peak.
        if peak - late_med > 0.08:
            return "spike_recovery", onset
    # Sustained rise: still climbing through the end.
    if late_med - early_med > 0.12 and late_med - early_med > 0.30 * (late_med - local_base):
        return "sustained_rise", onset
    # A step that keeps creeping up slowly is still a step unless the
    # climb is large; a two-stage rise shows a big late-minus-early gap.
    return "step_stable", onset


def tail_or_none(ct, cy, ats, ays, base, thr):
    """Rule C: a clear departure only in the last 2-5 active readings,
    too recent to judge -> insufficient_data; otherwise no_change."""
    m = len(ct)
    # Baseline from the bulk of the series (excluding the last 5).
    bulk = cy[:max(6, m - 5)]
    b0 = median(bulk) if bulk else base
    for k in (5, 4, 3, 2):
        if m - k < 6:
            continue
        tail = cy[m - k:]
        if median(tail) <= b0 + thr:
            continue
        if min(tail) <= b0 + 0.5 * thr and median(tail) - b0 < 2 * thr:
            continue
        # A transient that already fell back by the last reading, or a
        # return to an earlier high regime, does not trigger rule C.
        if tail[-1] < b0 + 0.5 * thr:
            continue
        earlier_high = any(
            median(cy[i:i + 5]) > median(tail) - 0.10
            for i in range(0, max(0, m - k - 4)))
        if earlier_high:
            continue
        first_tail_t = ct[m - k]
        last_pre_t = ct[m - k - 1]
        mid = 0.5 * (last_pre_t + first_tail_t)
        if ats[-1] - mid < 7.0:
            return "insufficient_data", None
        # Too wide a tail window to judge: try a narrower one.
        continue
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    for name in files:
        stem = name[:-3]
        try:
            with open(os.path.join(in_dir, name), "r",
                      encoding="utf-8") as fh:
                data = json.loads(fh.read().strip().splitlines()[0])
            ts = [float(x) for x in data["timestamps"]]
            vs = [float(x) for x in data["values"]]
            label, onset = classify(ts, vs)
            if label in ("sustained_rise", "step_stable", "spike_recovery"):
                if onset is None:
                    onset = ts[len(ts) // 2]
                onset = min(max(onset, ts[0]), ts[-1])
            else:
                onset = None
        except Exception:
            label, onset = "no_change", None
            ts = [0.0]
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
