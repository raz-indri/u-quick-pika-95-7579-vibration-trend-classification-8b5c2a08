"""Vibration trend classification and onset estimation.

Reads one JSON line {timestamps, values} from MAKEFUN_INPUT_DIR and writes
one JSON line {label, onset_time} to MAKEFUN_OUTPUT_DIR.

Method (all in log10 space, medians throughout so glitches and cycles
cannot move the level):
  1. Split low "inactive floor" readings from active ones by the largest
     log-gap below the 60th percentile.
  2. Rules A/B on the active set (count < 15, or span < 14 days).
  3. Scan split points with binned medians: post-window (7d/14d) median
     minus pre-window (21d) median. The best split detects a departure.
  4. Walk the smoothed curve back from the split to its local minimum
     (the departure's true start) and read the onset off the plateau end.
  5. Classify the post-onset trajectory: spike (peak then recovery),
     sustained rise (level keeps climbing), else step (new plateau).
  6. If nothing is confirmed, apply rule C to a short elevated tail.
"""
import json
import math
import os
from statistics import median

LOG115 = math.log10(1.15)
LOG105 = math.log10(1.05)
EPS = 0.016  # log10 tolerance when walking a smoothed curve back


def med(vals):
    return median(vals)


def floor_block_idx(t, v):
    """Indices in low floor blocks the value gap cannot see: runs of >=2
    consecutive readings, each far below the series' upper-half median,
    with the readings on both sides at least twice as high (a low pocket
    surrounded by the active level). Both sides are required: a step's
    pre-phase is low too, but it starts the series, so it has no high
    readings before it."""
    n = len(t)
    if n < 5:
        return set()
    y = [math.log10(x) for x in v]
    ref = med([a for a in y if a >= med(y)])
    low = [a < ref - math.log10(2.5) for a in y]
    out = set()
    i = 0
    while i < n:
        if not low[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and low[j + 1] and t[j + 1] - t[j] <= 5.0:
            j += 1
        if j - i + 1 >= 2 and i > 0 and j + 1 < n:
            run_med = med(y[i:j + 1])
            before = [y[k] for k in range(max(0, i - 3), i)]
            after = [y[k] for k in range(j + 1, min(n, j + 4))]
            if med(before) >= run_med + math.log10(2.0) and \
                    med(after) >= run_med + math.log10(2.0):
                out.update(range(i, j + 1))
        i = j + 1
    return out


def active_idx(v, t=None):
    """Indices of active readings; low floor readings are excluded.

    The floor gap is the largest log-gap whose lower side is a small
    fraction of the level above it. A time-separated low block is a
    pre-change baseline, not floor, so it is never split off."""
    sv = sorted(v)
    n = len(sv)
    best_gap, best_i = 0.0, -1
    for i in range(n - 1):
        lo, hi = sv[i], sv[i + 1]
        if lo <= 0 or hi <= 0:
            continue
        # A floor split needs a real population on both sides: a lone
        # glitch (x5 or /5) can open a wider log-gap than the true floor
        # gap, and splitting on it would discard (or keep) everything.
        if i + 1 < 3 or n - i - 1 < 3:
            continue
        g = math.log10(hi / lo)
        if g < 0.30:
            continue
        ratio = lo / med(sv[i + 1:])
        if ratio > 0.30:
            continue
        if t is not None and ratio > 0.15:
            blo = [tj for tj, x in zip(t, v) if x <= lo]
            ahi = [tj for tj, x in zip(t, v) if x >= hi]
            if blo and ahi and max(blo) < min(ahi):
                continue
        if g > best_gap:
            best_gap, best_i = g, i
    if best_i >= 0:
        thr = math.sqrt(sv[best_i] * sv[best_i + 1])
        act = [i for i, x in enumerate(v) if x >= thr]
    else:
        act = list(range(n))
    if t is not None:
        # Low floor blocks whose values overlap the active range (so no
        # clean value gap exists) are dropped by their time pattern.
        ta = [t[i] for i in act]
        va = [v[i] for i in act]
        drop = floor_block_idx(ta, va)
        act = [i for j, i in enumerate(act) if j not in drop]
    return act


def rolling_med(y, w=5):
    h = w // 2
    n = len(y)
    return [med(y[max(0, i - h):min(n, i + h + 1)]) for i in range(n)]


def bins_of(t, y, nb=48):
    """Equal-time bins: (center time, median log value, first index)."""
    t0, t1 = t[0], t[-1]
    span = t1 - t0
    if span <= 0:
        return [(t0, y[0], 0)]
    width = span / nb
    buckets = [[] for _ in range(nb)]
    for i, (ti, yi) in enumerate(zip(t, y)):
        b = int((ti - t0) / width)
        buckets[min(b, nb - 1)].append((i, yi))
    out = []
    for b, vals in enumerate(buckets):
        if vals:
            out.append((t0 + (b + 0.5) * width,
                        med([v for _, v in vals]), vals[0][0]))
    return out


def scan_split(t, y, bn):
    """Best change split: max post-window median minus pre-window median."""
    n = len(t)
    best = (0.0, -1)
    for bi in range(1, len(bn)):
        tc, _, k = bn[bi]
        pre = [m for (bt, m, _) in bn if tc - 21 <= bt < tc]
        if len(pre) < 3:
            pre = [m for (_, m, _) in bn[:bi]][-6:]
        if len(pre) < 1:
            continue
        # A late split's pre window is contaminated by the change itself
        # (ramp/plateau bins mixed with baseline bins): reject it so the
        # earliest clean split wins. Smooth the pre bins first, so a lone
        # glitch or a weekly cycle cannot fake contamination.
        spre = rolling_med(pre, 4)
        if max(spre) - med(spre) >= 0.10:
            continue
        post7 = [m for (bt, m, _) in bn if tc <= bt < tc + 7]
        post14 = [m for (bt, m, _) in bn if tc <= bt < tc + 14]
        if not post7:
            post7 = [m for (_, m, _) in bn[bi:bi + 2]]
        if not post14:
            post14 = [m for (_, m, _) in bn[bi:bi + 3]]
        if not post7 or not post14:
            continue
        score = max(med(post7), med(post14)) - med(pre)
        if score > best[0]:
            # confirmation windows on raw readings
            if k >= 6 and t[k - 1] - t[0] >= 10 and n - k >= 7 \
                    and t[-1] - t[k] >= 14:
                best = (score, k)
    return best


def _slope(xs, ys):
    n = len(xs)
    if n < 3:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    den = sum((a - mx) ** 2 for a in xs)
    if den <= 0:
        return 0.0
    return sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / den


def walk_back(s, t, d, log_b0):
    """From split d, walk the smoothed curve back to the departure's start.

    Stops when the curve returns to baseline level, or at a local minimum
    near baseline that the curve was flat before (a real onset). A local
    minimum well above baseline is a wobble inside the change: step past
    it and keep walking.
    Returns the plateau-end index m (onset lies between t[m], t[m+1])."""
    stop = log_b0 + 0.010
    near = log_b0 + 0.02
    j = d
    while j > 0:
        if s[j - 1] <= stop:
            break
        if s[j - 1] <= s[j] + EPS:
            j -= 1
            continue
        # uptick going back: a real onset minimum sits near baseline and
        # was flat before it; otherwise it is a wobble, keep walking.
        if s[j] > near:
            j -= 1
            continue
        lo = j - 1
        while lo > 0 and t[j] - t[lo] < 21:
            lo -= 1
        if j - lo >= 5 and _slope(t[lo:j + 1], s[lo:j + 1]) * 10 >= 0.012:
            j -= 1  # already rising: a wobble, keep walking back
            continue
        break
    m = j
    while m + 1 < len(s) and s[m + 1] <= s[j] + EPS \
            and t[m + 1] - t[j] <= 2.0:
        m += 1
    return m


def classify(t_all, v_all):
    if len(t_all) < 4 or len(t_all) != len(v_all):
        return "insufficient_data", None
    act = active_idx(v_all, t_all)
    t = [t_all[i] for i in act]
    v = [v_all[i] for i in act]
    n = len(t)
    if n < 15 or t[-1] - t[0] < 14:
        return "insufficient_data", None
    y = [math.log10(x) for x in v]
    log_b0 = med(y[:max(6, n // 4)])
    s = rolling_med(y)
    bn = bins_of(t, y)
    score, k = scan_split(t, y, bn)
    onset = None
    if score >= LOG115 and k > 0:
        m = walk_back(s, t, k, log_b0)
        # clamp: onset must leave >=6 pre readings spanning >=10 days
        need = next((i for i in range(n)
                     if i + 1 >= 6 and t[i] - t[0] >= 10), n - 1)
        m = max(m, need)
        pre_n, post_n = m + 1, n - m - 1
        if pre_n >= 6 and t[m] - t[0] >= 10 and post_n >= 7 \
                and t[-1] - t[m + 1] >= 14:
            log_b1 = med(y[:m + 1])
            b1 = 10 ** log_b1
            t_on = t[m + 1]
            win = [y[i] for i in range(m + 1, n) if t[i] < t_on + 14]
            if len(win) < 3:
                # A gap right after onset leaves the 14-day window with
                # too few readings (or only pre-gap ones); confirm against
                # the first post-onset readings instead.
                win = y[m + 1:m + 8]
            strong = sum(1 for yi in win if yi >= log_b1 + math.log10(1.35))
            if win and (med(win) >= log_b1 + LOG115 or strong >= 5):
                onset = 0.5 * (t[m] + t[m + 1]) if m + 1 < n else t[m]
                post = list(range(m + 1, n))
                peak = 10 ** max(s[i] for i in post)
                q = max(3, len(post) // 4)
                end_level = med([v[i] for i in post[-q:]])
                # The first days after onset hold the transition itself
                # (a step's ramp, an overshoot): measure the early regime
                # from the quarter of post-onset TIME after that first
                # week, so a ramp is not mistaken for a continuing rise.
                # Time-based, not count-based: a gap must not push the
                # "early" window into the late plateau.
                span = t[-1] - t_on
                e0 = t_on + 7.0
                e1 = e0 + span / 4.0
                early_vals = [v[i] for i in post if e0 <= t[i] < e1]
                if not early_vals:
                    early_vals = [v[i] for i in post if t[i] >= e0][:q] \
                        or [v[i] for i in post[:q]]
                early_level = med(early_vals)
                if end_level < peak / 1.35 and peak > 1.35 * b1:
                    # Restart transient, not a spike: the elevation starts
                    # right after a multi-day gap and is gone within days.
                    hi_idx = [i for i in post if v[i] >= 1.35 * b1]
                    if hi_idx:
                        brief = t[hi_idx[-1]] - t[hi_idx[0]] < 4.0
                        gap_before = hi_idx[0] > 0 and \
                            t[hi_idx[0]] - t[hi_idx[0] - 1] >= 4.0
                        if brief and gap_before:
                            return "no_change", None
                    return "spike_recovery", round(onset, 4)
                rise = end_level / early_level >= 1.25
                if not rise:
                    tp = [t[i] for i in post if t[i] >= e0]
                    yp = [y[i] for i in post if t[i] >= e0]
                    mt, my = med(tp), med(yp)
                    den = sum((a - mt) ** 2 for a in tp)
                    slope = (sum((a - mt) * (b - my)
                                 for a, b in zip(tp, yp)) / den) if den else 0
                    total = slope * (tp[-1] - tp[0])
                    rise = total > math.log10(1.28) \
                        and end_level / early_level >= 1.15
                return ("sustained_rise" if rise else "step_stable",
                        round(onset, 4))
    # Rule C: short elevated tail only at the very end.
    thresh = log_b0 + math.log10(1.25)
    r = n - 1
    while r >= 0 and s[r] > thresh:
        r -= 1
    cnt = n - 1 - r
    if cnt >= 2 and r >= 0:
        tail_med = med(v[r + 1:])
        b0lin = 10 ** log_b0
        # A restart transient does not trigger C: if the elevated tail
        # starts right after a multi-day gap in the readings, it is the
        # restart effect, not an unjudgeable departure.
        restart = t[r + 1] - t[r] >= 4.0
        if 2 <= cnt <= 5 and not restart:
            mid = 0.5 * (t[r] + t[r + 1])
            if t[-1] - mid < 7:
                # Bins strictly before the tail start (2-day margin, so
                # a bin straddling the tail cannot block the check).
                earlier = max((m for (bt, m, _) in bn
                               if bt < t[r + 1] - 2.0), default=None)
                if earlier is None or earlier < math.log10(tail_med) \
                        - math.log10(1.3):
                    return "insufficient_data", None
        elif cnt >= 6 and not restart and t[-1] - t[r + 1] < 14 \
                and tail_med >= 1.3 * b0lin:
            return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), encoding="utf-8") as f:
            line = next((ln for ln in f if ln.strip()), "")
        try:
            data = json.loads(line)
            label, onset = classify(data["timestamps"], data["values"])
        except Exception:
            label, onset = "no_change", None
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
