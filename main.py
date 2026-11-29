import json, os
from bisect import bisect_left
from math import log


def med(a):
    a = sorted(a)
    n = len(a)
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])


def q75(a):
    a = sorted(a)
    return a[min(len(a) - 1, int(0.75 * len(a)))]


def floor_mask(t, v):
    # Floor (inactive) readings: separated from the active level by a big
    # multiplicative gap, in runs >= 3. An edge run is floor only when the
    # active span on the other side is short (<14d) or the level ratio >= 8x
    # (a long low run followed by a long high span is a low baseline, not floor).
    n = len(v)
    lv = sorted(log(x) for x in v)
    bi, bg = -1, 0.0
    for i in range(n - 1):
        g = lv[i + 1] - lv[i]
        if g > bg:
            bg, bi = g, i
    if bg <= 1.1 or bi < 0 or (bi + 1) / n > 0.9:
        return [False] * n
    thr = 0.5 * (lv[bi] + lv[bi + 1])
    cand = [log(x) < thr for x in v]
    floor = [False] * n
    i = 0
    while i < n:
        if not cand[i]:
            i += 1
            continue
        j = i
        while j < n and cand[j]:
            j += 1
        if j - i >= 3:
            if i == 0 or j == n:
                lo = j if i == 0 else 0
                hi = n if i == 0 else i
                rest = [v[k] for k in range(lo, hi) if not cand[k]]
                rest_t = [t[k] for k in range(lo, hi) if not cand[k]]
                if not rest or rest_t[-1] - rest_t[0] < 14 or med(rest) / med(v[i:j]) >= 8:
                    for k in range(i, j):
                        floor[k] = True
            else:
                for k in range(i, j):
                    floor[k] = True
        i = j
    return floor


def classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    floor = floor_mask(t, v)
    ai = [k for k in range(n) if not floor[k]]
    at = [t[k] for k in ai]
    av = [v[k] for k in ai]
    # rules A / B (glitches count as active here)
    if len(ai) < 15 or at[-1] - at[0] < 14:
        return "insufficient_data", None
    # isolated glitches: far from BOTH immediate neighbours (5x)
    m = len(av)
    gli = [False] * m
    for k in range(m):
        ns = []
        if k > 0:
            ns.append(av[k - 1])
        if k < m - 1:
            ns.append(av[k + 1])
        if ns and all(av[k] > 5 * x or av[k] < x / 5 for x in ns):
            gli[k] = True
    ct = [at[k] for k in range(m) if not gli[k]]
    cv = [av[k] for k in range(m) if not gli[k]]
    if len(ct) < 15:
        return "insufficient_data", None
    y = [log(x) for x in cv]
    L = len(y)
    # u: rolling upper level (q75, window 9) -- stable under operating levels
    u = []
    for k in range(L):
        u.append(log(q75(cv[max(0, k - 4):min(L, k + 5)])))

    def wm(a, lo, hi):
        lo = max(0, lo)
        hi = min(len(a), hi)
        return med(a[lo:hi]) if hi > lo else None

    def counts(k):
        pre = [x for x in range(m) if at[x] < ct[k]]
        post = [x for x in range(m) if at[x] >= ct[k]]
        return pre, post

    def confirmed(k):
        pre, post = counts(k)
        if len(pre) < 6 or len(post) < 7:
            return False
        return at[pre[-1]] - at[pre[0]] >= 10 and at[post[-1]] - at[post[0]] >= 14

    def onset_mid(k):
        return ct[0] if k <= 0 else 0.5 * (ct[k - 1] + ct[k])

    def jump_at(k):
        pre = wm(u, k - 14, k)
        post = wm(u, k + 4, k + 14)
        return None if pre is None or post is None else post - pre

    def step_onset(best_k):
        # first raw reading crossing the midpoint between the pre-change
        # level and the post-change level (u peak is glitch-robust)
        pre = wm(u, best_k - 14, best_k)
        if pre is None:
            return best_k
        peak = max(u[best_k:]) if best_k < L else u[-1]
        tgt = pre + 0.5 * (peak - pre)
        for j in range(best_k, L):
            if y[j] > tgt and (j + 1 >= L or y[j + 1] > tgt):
                return j
        for j in range(best_k, L):
            if y[j] > tgt:
                return j
        return min(L - 1, best_k + 4)

    def rule_c_tail():
        # rule C: a clear upward departure only at the very end, with 2-5
        # elevated active readings, ending high, within 7 days of the
        # midpoint bracketing its first elevated reading
        if L < 8:
            return False
        pre = wm(u, max(0, L - 18), L - 6)
        if pre is None or y[L - 1] <= pre + 0.25:
            return False
        j = None
        for i in range(max(0, L - 6), L):
            if y[i] > pre + 0.25:
                j = i
                break
        if j is None:
            return False
        cnt = sum(1 for i in range(j, L) if y[i] > pre + 0.25)
        if not (2 <= cnt <= 5):
            return False
        mid = (ct[j - 1] + ct[j]) / 2 if j > 0 else ct[j]
        return ct[L - 1] - mid < 7

    def rise_onset(best_k):
        # average of the flat+line knee in raw space and in log space:
        # the raw knee lands late on convex rises, the log knee early on
        # linear ones; their average cancels the bias (prefix sums, O(n))
        R = min(L, best_k + 12)
        if R < 12:
            return onset_mid(best_k)

        def knee(vals):
            ps = [0.0]
            ps2 = [0.0]
            pt = [0.0]
            pt2 = [0.0]
            pst = [0.0]
            for i in range(R):
                ps.append(ps[-1] + vals[i])
                ps2.append(ps2[-1] + vals[i] * vals[i])
                pt.append(pt[-1] + ct[i])
                pt2.append(pt2[-1] + ct[i] * ct[i])
                pst.append(pst[-1] + vals[i] * ct[i])
            bj = None
            bs = None
            for j in range(6, R - 4):
                m1 = j
                s1 = ps[j]
                s1q = ps2[j]
                sse_l = s1q - s1 * s1 / m1
                m2 = R - j
                s2 = ps[R] - ps[j]
                s2q = ps2[R] - ps2[j]
                tt = pt[R] - pt[j]
                tt2 = pt2[R] - pt2[j]
                st = pst[R] - pst[j]
                den = m2 * tt2 - tt * tt
                b = 0.0 if abs(den) < 1e-12 else (m2 * st - s2 * tt) / den
                a = (s2 - b * tt) / m2
                sse_r = s2q - 2 * a * s2 - 2 * b * st + m2 * a * a + 2 * a * b * tt + b * b * tt2
                tot = sse_l + sse_r
                if bs is None or tot < bs:
                    bs, bj = tot, j
            return bj if bj is not None else best_k

        return 0.5 * (onset_mid(knee(cv)) + onset_mid(knee(u)))

    # changepoint scan on u: biggest sustained jump
    best = None
    for k in range(L):
        if k < 6 or L - k < 5:
            continue
        jp = jump_at(k)
        if jp is not None and (best is None or jp > best[1]):
            best = (k, jp)
    if best is None or best[1] < 0.16:
        # fallback: time-based windows (21d pre, 2-23d post) for densely
        # sampled series, where a reading-count window spans too little time
        ps = [0.0]
        for x in u:
            ps.append(ps[-1] + x)

        def wmean(lo_t, hi_t):
            a = bisect_left(ct, lo_t)
            b = bisect_left(ct, hi_t)
            if b - a < 3:
                return None
            return (ps[b] - ps[a]) / (b - a)

        best2 = None
        for k in range(L):
            if k < 6 or L - k < 5:
                continue
            pre = wmean(ct[k] - 21, ct[k])
            post = wmean(ct[k] + 2, ct[k] + 23)
            if pre is None or post is None:
                continue
            if best2 is None or post - pre > best2[1]:
                best2 = (k, post - pre)
        if best2 is not None and best2[1] >= 0.16:
            best = best2
    if best is not None and best[1] >= 0.16:
        k, jump = best
        pre_a, post_a = counts(k)
        if confirmed(k):
            pre = wm(u, k - 14, k)
            post_early = wm(u, k + 4, k + 14)
            post_late = wm(u, L - 8, L)
            peak = max(y)
            pk = y.index(peak)
            qpre = q75(u[max(0, k - 14):k]) if k > 0 else pre
            qlate = q75(u[max(0, L - 8):L])
            if post_late - post_early > 0.35:
                return "sustained_rise", rise_onset(k)
            # rise test: does the raw level keep climbing across the post
            # period? (first half vs second half of post-change readings)
            post_y = y[k + 4:]
            if len(post_y) >= 4:
                h = len(post_y) // 2
                if med(post_y[h:]) - med(post_y[:h]) > 0.2:
                    return "sustained_rise", rise_onset(k)
            above = sum(1 for x in y[max(0, pk - 8):pk + 9] if x > pre + 0.3)
            if peak - qlate > 0.4 and peak - qpre > 0.4 and qlate - qpre < 0.5 and above >= 3:
                return "spike_recovery", onset_mid(step_onset(k))
            return "step_stable", onset_mid(step_onset(k))
        if rule_c_tail():
            return "insufficient_data", None
        if 2 <= len(post_a) <= 5:
            return "step_stable", onset_mid(step_onset(k))
        return "no_change", None
    # no step candidate: rule C tail first, then spike test, else no change
    if rule_c_tail():
        return "insufficient_data", None
    pk = max(range(L), key=lambda k: u[k])
    peak = max(y)
    pre = wm(u, pk - 14, pk - 2)
    post = wm(u, pk + 3, pk + 13)
    if pre is not None and post is not None and peak - pre > 0.4 and peak - post > 0.4:
        tgt = pre + 0.5 * (peak - pre)
        lo = pk
        for j in range(max(0, pk - 8), pk + 1):
            if y[j] > tgt:
                lo = j
                break
        hi = pk
        while hi < L - 1 and u[hi + 1] > pre + 0.25:
            hi += 1
        if hi - lo + 1 >= 3 and ct[hi] - ct[lo] >= 2 and confirmed(lo):
            return "spike_recovery", onset_mid(lo)
    return "no_change", None


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = [f for f in os.listdir(inp) if f.endswith(".in")]
    for f in files:
        stem = f[:-3]
        try:
            with open(os.path.join(inp, f), encoding="utf-8") as fh:
                d = json.load(fh)
            t = [float(x) for x in d["timestamps"]]
            v = [float(x) for x in d["values"]]
            lab, on = classify(t, v)
        except Exception:
            lab, on = "insufficient_data", None
        os.makedirs(outp, exist_ok=True)
        with open(os.path.join(outp, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps({"label": lab, "onset_time": None if on is None else round(on, 4)}) + "\n")


if __name__ == "__main__":
    main()
