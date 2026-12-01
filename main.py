import json, math, os
from statistics import median as med

L15, L25, L35 = math.log10(1.15), math.log10(1.25), math.log10(1.35)

def slope(ts, ys):
    n = len(ts)
    if n < 2: return 0.0
    mt, my = med(ts), med(ys)
    num = sum((a - mt) * (b - my) for a, b in zip(ts, ys))
    den = sum((a - mt) ** 2 for a in ts)
    return num / den if den else 0.0

def roll(ys, w):
    h = w // 2
    return [med(ys[max(0, i - h):i + h + 1]) for i in range(len(ys))]

def split_floor(t, v):
    n = len(v); sv = sorted(v)
    best, bi = 0.30, -1
    for i in range(2, n - 3):
        if sv[i] <= 0 or sv[i + 1] <= 0: continue
        g = math.log10(sv[i + 1]) - math.log10(sv[i])
        if g >= best: best, bi = g, i
    if bi < 0: return t, v
    suf = sv[bi + 1:]; m = len(suf)
    smed = suf[m // 2] if m % 2 else (suf[m // 2 - 1] + suf[m // 2]) / 2
    ratio = sv[bi] / smed if smed else 1.0
    if ratio > 0.30: return t, v
    if ratio > 0.15:
        lo_t = [t[i] for i in range(n) if v[i] <= sv[bi]]
        hi_t = [t[i] for i in range(n) if v[i] >= sv[bi + 1]]
        if lo_t and hi_t and max(lo_t) < min(hi_t): return t, v
    thr = math.sqrt(sv[bi] * sv[bi + 1])
    pairs = [(a, b) for a, b in zip(t, v) if b >= thr]
    return [p[0] for p in pairs], [p[1] for p in pairs]

def drop_floor_blocks(t, v):
    y = [math.log10(x) for x in v]; my = med(y)
    ref = med([a for a in y if a >= my]); cut = ref - math.log10(2.5)
    bad = [a < cut for a in y]; drop = set(); i = 0
    while i < len(y):
        if not bad[i]: i += 1; continue
        j = i
        while j + 1 < len(y) and bad[j + 1] and t[j + 1] - t[j] <= 5: j += 1
        if j - i + 1 >= 2:
            pre, post = y[max(0, i - 3):i], y[j + 1:j + 4]
            if pre and post and med(pre) >= med(y[i:j + 1]) + math.log10(2) \
               and med(post) >= med(y[i:j + 1]) + math.log10(2):
                drop.update(range(i, j + 1))
        i = j + 1
    keep = [k for k in range(len(y)) if k not in drop]
    return [t[k] for k in keep], [v[k] for k in keep]

def classify(t0, v0):
    if len(t0) < 4 or len(t0) != len(v0): return "insufficient_data", None
    pairs = sorted(zip(t0, v0))
    t = [float(p[0]) for p in pairs]; v = [float(p[1]) for p in pairs]
    if any(x <= 0 for x in v): return "insufficient_data", None
    t, v = split_floor(t, v)
    if len(t) >= 4: t, v = drop_floor_blocks(t, v)
    n = len(t)
    if n < 15 or t[-1] - t[0] < 14: return "insufficient_data", None
    y = [math.log10(x) for x in v]
    b0 = med(y[:max(6, n // 4)])
    s = roll(y, 5)
    # equal-time bins: (centre, median y, first reading index)
    span = t[-1] - t[0]; wdt = span / 48 or 1.0
    groups = {}
    for i, ti in enumerate(t): groups.setdefault(min(47, int((ti - t[0]) / wdt)), []).append(i)
    bins = [(t[0] + (b + .5) * wdt, med([y[i] for i in ix]), ix[0])
            for b, ix in sorted(groups.items())]
    bt = [b[0] for b in bins]; by = [b[1] for b in bins]
    best, bk = -9.0, -1
    for p in range(2, len(bins)):
        tc = bt[p]
        pre = [by[i] for i in range(p) if tc - 21 <= bt[i] < tc]
        if len(pre) < 3: pre = by[max(0, p - 6):p]
        if len(pre) < 2: continue
        sm = roll(pre, 4)
        if max(sm) - med(sm) >= 0.10: continue
        p7 = [by[i] for i in range(p, len(bins)) if tc <= bt[i] < tc + 7] or by[p:p + 2]
        p14 = [by[i] for i in range(p, len(bins)) if tc <= bt[i] < tc + 14] or by[p:p + 3]
        if not p7 or not p14: continue
        k = bins[p][2]
        if k < 6 or t[k - 1] - t[0] < 10 or n - k < 7 or t[-1] - t[k] < 14: continue
        sc = max(med(p7), med(p14)) - med(pre)
        if sc > best: best, bk = sc, k
    m = -1
    if bk >= 0 and best >= L15:
        j = bk
        while j > 0:
            if s[j - 1] <= b0 + 0.010: break
            if s[j - 1] <= s[j] + 0.016: j -= 1; continue
            if s[j] > b0 + 0.02: j -= 1; continue
            win = [(t[i], s[i]) for i in range(j) if t[i] >= t[j] - 21]
            if len(win) >= 2 and slope([a for a, _ in win], [b for _, b in win]) * 10 >= 0.012:
                j -= 1; continue
            break
        m = j
        while m + 1 < n and s[m + 1] <= s[j] + 0.016 and t[m + 1] - t[j] <= 2: m += 1
        while m + 1 < n - 1 and (m + 1 < 6 or t[m] - t[0] < 10): m += 1
        ok = m + 1 >= 6 and t[m] - t[0] >= 10 and n - m - 1 >= 7 and t[-1] - t[m + 1] >= 14
        if ok:
            lb1 = med(y[:m + 1])
            win = [y[i] for i in range(m + 1, n) if t[i] < t[m + 1] + 14]
            if len(win) < 7: win = y[m + 1:m + 8]
            if not (med(win) >= lb1 + L15 or sum(1 for a in win if a >= lb1 + L35) >= 5): ok = False
        if not ok: m = -1
    if m >= 0:
        onset = (t[m] + t[m + 1]) / 2
        lb1 = med(y[:m + 1]); b1 = 10 ** lb1
        post = list(range(m + 1, n)); pv = [v[i] for i in post]
        peak = 10 ** max(s[i] for i in post); q = max(3, len(post) // 4)
        end_lv = med(pv[-q:])
        rng = t[-1] - onset
        ev = [v[i] for i in post if onset + 7 <= t[i] < onset + 7 + rng / 4]
        if not ev:
            af = [v[i] for i in post if t[i] >= onset + 7]
            ev = af[:1] if af else pv[:q]
        early_lv = med(ev)
        label = None
        if end_lv < peak / 1.35 and peak > 1.35 * b1:
            hi = [i for i in post if v[i] >= 1.35 * b1]
            if hi and t[hi[-1]] - t[hi[0]] < 4 and hi[0] > 0 and t[hi[0]] - t[hi[0] - 1] >= 4:
                return "no_change", None
            label = "spike_recovery"
        elif end_lv / early_lv >= 1.25:
            label = "sustained_rise"
        else:
            sub = [(t[i], y[i]) for i in post if t[i] >= onset + 7]
            tot = slope([a for a, _ in sub], [b for _, b in sub]) * (sub[-1][0] - sub[0][0]) if len(sub) >= 2 else 0.0
            label = "sustained_rise" if tot > math.log10(1.28) and end_lv / early_lv >= 1.15 else "step_stable"
        if label == "sustained_rise":  # plateau-skip: leave a flat shelf, not jump onto it
            ps = max(s[m:]); a = -1
            for i in range(max(0, m - 1), min(n, m + 2)):
                if s[i] >= b0 + 0.05: a = i; break
            if a > 0:
                lvl = med(s[a:a + 5]); bef = med(s[max(0, a - 6):a])
                if lvl - bef >= 0.04 and lvl <= b0 + 0.45 * (ps - b0):
                    b = a
                    while b + 1 < n and abs(med(s[max(a, b - 3):b + 2]) - lvl) <= 0.030 \
                            and s[b + 1] <= lvl + 0.030: b += 1
                    if t[b] - t[a] >= 7:
                        drift = abs(med(s[max(a, b - 4):b + 1]) - lvl)
                        up = any(t[i] <= t[b] + 15 and s[i] >= lvl + 0.10 for i in range(b + 1, n))
                        if drift <= 0.035 and drift / (t[b] - t[a]) <= 0.0035 and up \
                           and b + 1 >= 6 and t[b] - t[0] >= 10 and n - b - 1 >= 7 and t[-1] - t[b + 1] >= 14:
                            onset = (t[b] + t[b + 1]) / 2
        return label, onset
    # Rule C: unconfirmed late tail
    thr = b0 + L25; r = -1
    for i in range(n - 1, -1, -1):
        if s[i] <= thr: r = i; break
    cnt = n - 1 - r
    if cnt >= 2 and r >= 0:
        tail_med = med(v[r + 1:]); restart = t[r + 1] - t[r] >= 4
        if not restart:
            if 2 <= cnt <= 5:
                mid = (t[r] + t[r + 1]) / 2
                lim = math.log10(tail_med) - math.log10(1.3)
                if t[-1] - mid < 7 and all(by[i] < lim for i in range(len(bins)) if bt[i] < t[r + 1] - 2):
                    return "insufficient_data", None
            if cnt >= 6 and t[-1] - t[r + 1] < 14 and tail_med >= 1.3 * 10 ** b0:
                return "insufficient_data", None
    return "no_change", None

def main():
    idir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    odir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(odir, exist_ok=True)
    for fn in sorted(os.listdir(idir)):
        if not fn.endswith(".in"): continue
        label, onset = "no_change", None
        try:
            line = next(x for x in open(os.path.join(idir, fn)) if x.strip())
            d = json.loads(line)
            label, onset = classify(d["timestamps"], d["values"])
        except Exception:
            pass
        with open(os.path.join(odir, fn[:-3] + ".out"), "w") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")

if __name__ == "__main__":
    main()
