"""Vibration trend classification and onset estimation (stdlib only)."""
import bisect
import json
import math
import os
import sys

LN2 = math.log(2)
RISE_FRAC = 0.08
RISE_LOG = 0.05
SPIKE_MIN = 0.3


def med(a):
    s = sorted(a)
    n = len(s)
    if not n:
        return 0.0
    h = n // 2
    return s[h] if n % 2 else (s[h - 1] + s[h]) / 2


def mad(a, c=None):
    if not a:
        return 0.0
    c = med(a) if c is None else c
    return 1.4826 * med([abs(x - c) for x in a])


def top_half_med(a):
    s = sorted(a, reverse=True)
    return med(s[:max(1, (len(s) + 1) // 2)])


def find_inactive(t, y):
    """Mark low floor readings logged while the machine is inactive."""
    n = len(y)
    floor = [False] * n
    ys = sorted(y)
    best, gi = 0.0, -1
    for i in range(n - max(4, n // 50)):
        g = ys[i + 1] - ys[i]
        if g > best:
            best, gi = g, i
    if gi >= 0 and best >= math.log(3):
        up = ys[gi + 1:]
        p10 = up[len(up) // 10]
        if ys[gi] < p10 + math.log(0.25):
            thr = (ys[gi] + ys[gi + 1]) / 2
            floor = [v < thr for v in y]
    # runs: a sharp drop, a low stretch, then a sharp recovery
    J = math.log(2.5)
    idx = [i for i in range(n) if not floor[i]]
    p = 1
    while p < len(idx):
        i = idx[p]
        if y[i] < y[idx[p - 1]] - J:
            lb = med([y[idx[q]] for q in range(max(0, p - 3), p)])
            top = y[i]
            q = p + 1
            while q < len(idx) and q - p < 3000:
                if y[idx[q]] > top + J:
                    break
                top = max(top, y[idx[q]])
                q += 1
            if q < len(idx) and q - p < 3000:
                la = med([y[idx[r]] for r in range(q, min(len(idx), q + 3))])
                if top < min(lb, la) - J:
                    for r in range(p, q):
                        floor[idx[r]] = True
                    p = q
                    continue
        p += 1
    # local two-sided dips well below the surrounding active level
    idx = [i for i in range(n) if not floor[i]]
    out = floor[:]
    for p, i in enumerate(idx):
        left = [y[j] for j in idx[max(0, p - 6):p] if t[i] - t[j] <= 10]
        right = [y[j] for j in idx[p + 1:p + 7] if t[j] - t[i] <= 10]
        if not left and not right:
            continue
        lo = (not left or y[i] < top_half_med(left) - LN2) and \
             (not right or y[i] < top_half_med(right) - LN2)
        if lo:
            out[i] = True
    return out


def find_glitches(t, y, act):
    """Isolated single-reading spikes/dips among active readings."""
    g = set()
    m = len(act)
    for p in range(m):
        i = act[p]
        nb = [y[act[q]] for q in range(max(0, p - 3), min(m, p + 4)) if q != p]
        if len(nb) < 2:
            continue
        if 0 < p < m - 1:
            a, b = y[act[p - 1]], y[act[p + 1]]
            if y[i] - max(a, b) > math.log(1.4) and y[i] - med(nb) > math.log(1.5):
                g.add(i)
            elif min(a, b) - y[i] > math.log(1.4) and med(nb) - y[i] > math.log(1.5):
                g.add(i)
        else:
            q = [y[act[k]] for k in ((1, 2) if p == 0 else (m - 2, m - 3)) if 0 <= k < m]
            if len(q) == 2 and abs(y[i] - med(q)) > math.log(1.6) and abs(q[0] - q[1]) < math.log(1.3):
                g.add(i)
    return g


def remove_transients(t, y, inactive, act):
    """Drop decaying restart transients right after an inactive spell."""
    drop = set()
    gaps = sorted(t[act[p]] - t[act[p - 1]] for p in range(1, len(act)))
    gthr = max(2.0, 4 * gaps[len(gaps) // 2]) if gaps else 2.0
    ta = [t[i] for i in act]
    done = -1e18
    for p in range(1, len(act)):
        i, h = act[p], act[p - 1]
        if t[i] < done + 2:
            continue
        restart = t[i] - t[h] > gthr or sum(inactive[k] for k in range(h + 1, i)) >= 2
        if not restart:
            continue
        done = t[i]
        lo = bisect.bisect_right(ta, t[i] + 2)
        hi = bisect.bisect_right(ta, t[i] + 9)
        if hi - lo < 3:
            continue
        st = max(1, (hi - lo) // 41)
        lvl = med([y[act[q]] for q in range(lo, hi, st)]) + math.log(1.08)
        for q in range(p, lo):
            if y[act[q]] > lvl:
                drop.add(act[q])
    return drop


def make_bins(tc, yc, w):
    bins = []  # (t_first, t_last, t_mid, value)
    cur_t, cur_y, start = [], [], None
    for a, b in zip(tc, yc):
        if start is None or a - start >= w:
            if cur_t:
                bins.append((cur_t[0], cur_t[-1], med(cur_t), med(cur_y)))
            cur_t, cur_y, start = [], [], a
        cur_t.append(a)
        cur_y.append(b)
    if cur_t:
        bins.append((cur_t[0], cur_t[-1], med(cur_t), med(cur_y)))
    return bins


def theil_sen(xs, ys):
    sl = []
    n = len(xs)
    step = max(1, n // 60)
    for i in range(0, n, step):
        for j in range(i + 1, n, step):
            if xs[j] - xs[i] > 1e-9:
                sl.append((ys[j] - ys[i]) / (xs[j] - xs[i]))
    return med(sl) if sl else 0.0


def classify(t, v):
    n = len(t)
    y = [math.log(max(x, 1e-12)) for x in v]
    inactive = find_inactive(t, y)
    act = [i for i in range(n) if not inactive[i]]
    # Rules A and B (glitches count as active)
    if len(act) < 15 or t[act[-1]] - t[act[0]] < 14:
        return 'insufficient_data', None
    gl = find_glitches(t, y, act)
    act2 = [i for i in act if i not in gl]
    tr = remove_transients(t, y, inactive, act2)
    clean = [i for i in act2 if i not in tr]
    tc = [t[i] for i in clean]
    yc = [y[i] for i in clean]
    span = tc[-1] - tc[0]
    w = max(0.5, span / 250)
    bins = make_bins(tc, yc, w)
    m = len(bins)
    bv = [b[3] for b in bins]
    bt = [b[2] for b in bins]
    if m < 6:
        return 'no_change', None

    # epidemic (elevated segment) fit: maximise between-group sum of squares
    ps = [0.0]
    for x in bv:
        ps.append(ps[-1] + x)
    tot = ps[-1]
    best, bk, bj = 0.0, -1, -1
    t0 = bt[0]
    for k in range(1, m):
        if bt[k] - t0 < 8:
            continue
        for j in range(k + 2, m + 1):
            if bins[j - 1][1] - bins[k][0] < 1.0:
                continue
            ni = j - k
            no = m - ni
            si = ps[j] - ps[k]
            so = tot - si
            mi, mo = si / ni, so / no
            if mi <= mo:
                continue
            s = ni * no / m * (mi - mo) ** 2
            if s > best:
                best, bk, bj = s, k, j
    if bk < 0:
        return tail_check(t, y, act, gl, tc, yc, bins, None)
    pre = bv[:bk]
    a = med(pre)
    inside = bv[bk:bj]
    d = med(inside) - a
    resid = [x - a for x in pre] + [x - med(inside) for x in inside] + \
            [x - med(bv[bj:]) for x in bv[bj:]]
    sig = mad(resid, 0.0)
    if d < max(0.12, 2.0 * sig):
        return tail_check(t, y, act, gl, tc, yc, bins, None)

    # local noise from consecutive bin differences
    sloc = mad([bv[i + 1] - bv[i] for i in range(m - 1)], 0.0) / math.sqrt(2)

    # shape of the series from the elevated segment on
    pt = bt[bk:]
    pv = bv[bk:]
    D = pt[-1] - pt[0]
    sw = [med([pv[q] for q in range(len(pv)) if abs(pt[q] - pt[p]) <= 1.0]) for p in range(len(pv))]
    P = max(sw)
    E = med([pv[q] for q in range(len(pv)) if pt[q] >= pt[-1] - max(3.0, 0.25 * D)])
    rise = 0.0
    if E - a < 0.5 * (P - a):
        if P - a < SPIKE_MIN:
            return tail_check(t, y, act, gl, tc, yc, bins, None)
        lab = 'spike_recovery'
    else:
        q3 = [math.exp(pv[i]) for i in range(len(pv)) if pt[0] + D / 2 <= pt[i] < pt[0] + 0.75 * D]
        q4 = [math.exp(pv[i]) for i in range(len(pv)) if pt[i] >= pt[0] + 0.75 * D]
        lab = 'step_stable'
        if q3 and q4:
            m3, m4 = med(q3), med(q4)
            rise = (m4 - m3) / max(1e-12, m4 - math.exp(a))
            if rise > RISE_FRAC and math.log(m4 / m3) > RISE_LOG:
                lab = 'sustained_rise'

    prev = [x for x in tc if x < bins[bk][0]]
    onset_bk = (prev[-1] + bins[bk][0]) / 2 if prev else bins[bk][0]
    if lab == 'sustained_rise':
        onset = hinge_onset(bins, t0, bins[bk][0])
    else:
        # walk back to where the transition crosses mid height
        th = a + 0.5 * d
        sm = [med(bv[max(0, i - 1):i + 2]) for i in range(m)]
        k = bk
        while k > 1 and sm[k - 1] > th and bt[k - 1] - t0 >= 8:
            k -= 1
        onset_hi = bins[k][0]
        prev = [x for x in tc if x < onset_hi]
        onset = (prev[-1] + onset_hi) / 2 if prev else onset_hi

    # confirmation counts on active readings (incl. glitches)
    ta = [t[i] for i in act]

    def confirmed(o):
        pre_r = [x for x in ta if x < o]
        post_r = [x for x in ta if x >= o]
        return len(pre_r) >= 6 and pre_r[-1] - pre_r[0] >= 10 and \
            len(post_r) >= 7 and post_r[-1] - post_r[0] >= 14
    if confirmed(onset):
        return lab, onset
    if confirmed(onset_bk):
        return lab, onset_bk
    return tail_check(t, y, act, gl, tc, yc, bins, (onset, a, d))


def hinge_onset(bins, t0, tmax):
    """Least-squares fit v = a + b*u + c*u^2, u = max(0, t - tau), on raw amplitudes."""
    xs = [b[2] for b in bins]
    ys = [math.exp(b[3]) for b in bins]
    n = len(xs)
    best, bt_ = None, xs[n // 2]
    for k in range(1, n - 2):
        tau = (bins[k - 1][1] + bins[k][0]) / 2
        if tau - t0 < 8:
            continue
        if tau > tmax:
            break
        u = [max(0.0, x - tau) for x in xs]
        cols = [[1.0] * n, u, [p * p for p in u]]
        c = lstsq(cols, ys)
        if c is None or c[1] * (xs[-1] - tau) + c[2] * (xs[-1] - tau) ** 2 <= 0:
            continue
        sse = sum((q - c[0] - c[1] * p - c[2] * p * p) ** 2 for p, q in zip(u, ys))
        if best is None or sse < best:
            best, bt_ = sse, tau
    return bt_


def lstsq(cols, ys):
    k = len(cols)
    A = [[sum(p * q for p, q in zip(cols[i], cols[j])) for j in range(k)] for i in range(k)]
    r = [sum(p * q for p, q in zip(cols[i], ys)) for i in range(k)]
    for i in range(k):
        if abs(A[i][i]) < 1e-12:
            return None
        for j in range(i + 1, k):
            f = A[j][i] / A[i][i]
            for l in range(k):
                A[j][l] -= f * A[i][l]
            r[j] -= f * r[i]
    x = [0.0] * k
    for i in reversed(range(k)):
        x[i] = (r[i] - sum(A[i][l] * x[l] for l in range(i + 1, k))) / A[i][i]
    return x


def tail_check(t, y, act, gl, tc, yc, bins, change):
    """Rule C: a clear upward departure only in the last 2..5 active readings."""
    ta = [t[i] for i in act]
    good = [i for i in act if i not in gl]
    if len(good) < 8:
        return 'no_change', None
    base = [y[i] for i in good[:-5]]
    a = med(base[-40:]) if base else 0.0
    s = mad(base[-40:], a)
    thr = a + max(0.15, 3 * s)
    c = 0
    for i in reversed(good):
        if y[i] > thr:
            c += 1
        else:
            break
    if 2 <= c <= 5:
        first = good[-c]
        tail_v = [y[i] for i in good[-c:]]
        # previous active timestamp (incl. glitches)
        pos = act.index(first)
        if pos > 0:
            mid = (t[act[pos - 1]] + t[first]) / 2
            if ta[-1] - mid < 7:
                # earlier high regime? (sustained run at similar level)
                hb = [b for b in bins if b[1] < t[first]]
                reg = 0
                hi = med(tail_v) - 0.1
                for b in hb:
                    win = [c[3] for c in hb if abs(c[2] - b[2]) <= 1.5]
                    if len(win) >= 3 and med(win) >= hi:
                        reg = 1
                        break
                if not reg:
                    return 'insufficient_data', None
    return 'no_change', None


def solve(obj):
    t = [float(x) for x in obj['timestamps']]
    v = [float(x) for x in obj['values']]
    try:
        lab, on = classify(t, v)
    except Exception:
        lab, on = 'no_change', None
    if lab in ('sustained_rise', 'step_stable', 'spike_recovery'):
        if on is None or not math.isfinite(on):
            on = t[len(t) // 2]
        on = min(max(on, t[0]), t[-1])
        on = round(on, 6)
        on = min(max(on, t[0]), t[-1])
    else:
        on = None
    return {'label': lab, 'onset_time': on}


def main():
    ind = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    outd = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    os.makedirs(outd, exist_ok=True)
    for name in sorted(os.listdir(ind)):
        if not name.endswith('.in'):
            continue
        try:
            with open(os.path.join(ind, name), encoding='utf-8') as f:
                obj = json.loads(f.read())
            res = solve(obj)
        except Exception:
            res = {'label': 'no_change', 'onset_time': None}
        with open(os.path.join(outd, name[:-3] + '.out'), 'w', encoding='utf-8') as f:
            f.write(json.dumps(res) + '\n')


if __name__ == '__main__':
    main()
