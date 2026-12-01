import json, math, os

def med(a):
    a = sorted(a)
    n = len(a)
    return a[n // 2] if n % 2 else (a[n // 2 - 1] + a[n // 2]) / 2

def runs(mask):
    c = 0
    p = False
    for x in mask:
        if x and not p:
            c += 1
        p = x
    return c

def solve(t, v):
    n = len(t)
    lg = [math.log10(x) for x in v]
    act = [True] * n
    # floor: low inactive readings, found by the biggest log-gap
    order = sorted(range(n), key=lambda i: lg[i])
    sl = [lg[i] for i in order]
    gaps = sorted(((sl[i + 1] - sl[i], i) for i in range(n - 1)
                   if sl[i + 1] - sl[i] >= 0.15), reverse=True)
    for g, i in gaps:
        lo, hi = order[:i + 1], order[i + 1:]
        if len(hi) < 4:
            continue
        ratio = 10 ** (-g)
        spread = sl[i] - sl[0]
        lom = [False] * n
        for j in lo:
            lom[j] = True
        lot = [t[j] for j in lo]
        hit = [t[j] for j in hi]
        inter = runs(lom) >= 2 or (min(hit) < min(lot) and max(hit) > max(lot))
        th3 = [0, 0, 0]
        for x in hit:
            th3[min(2, int(3 * (x - t[0]) / (t[-1] - t[0] + 1e-9)))] = 1
        wide = sum(th3) >= 2
        if ratio <= 0.06 or (ratio <= 0.65 and spread <= 0.60 and inter and wide):
            for j in lo:
                act[j] = False
            break
    # floor edge blocks: a long low run at the start/end
    for _ in range(5):
        av = [v[i] for i in range(n) if act[i]]
        if len(av) < 4:
            break
        thr = 0.15 * med(av)
        k = 0
        while k < n and not act[k]:
            k += 1
        s = k
        while k < n and act[k] and v[k] < thr:
            k += 1
        if k - s >= 3:
            for j in range(s, k):
                act[j] = False
            continue
        k = n - 1
        while k >= 0 and not act[k]:
            k -= 1
        e = k
        while k >= 0 and act[k] and v[k] < thr:
            k -= 1
        if e - k >= 3:
            for j in range(k + 1, e + 1):
                act[j] = False
            continue
        break
    ai = [i for i in range(n) if act[i]]
    at = [t[i] for i in ai]
    ay = [lg[i] for i in ai]
    m = len(ai)
    if m < 15 or at[-1] - at[0] < 14:
        return 'insufficient_data', None
    # glitches: isolated readings far from both neighbours
    keep = [True] * m
    for k in range(m):
        L = med(ay[max(0, k - 3):k]) if k else None
        R = med(ay[k + 1:k + 4]) if k < m - 1 else None
        if L is not None and R is not None:
            if abs(L - R) <= 0.25 and abs(ay[k] - L) > 0.3 and abs(ay[k] - R) > 0.3:
                keep[k] = False
        elif L is not None and abs(ay[k] - L) > 0.45:
            keep[k] = False
        elif R is not None and abs(ay[k] - R) > 0.45:
            keep[k] = False
    ct = [at[k] for k in range(m) if keep[k]]
    cy = [ay[k] for k in range(m) if keep[k]]
    if len(ct) < 10:
        ct, cy = at, ay
    m2 = len(ct)
    sm = [med(cy[max(0, k - 2):k + 3]) for k in range(m2)]
    t0, t1 = ct[0], ct[-1]
    span = t1 - t0
    b1 = sorted(cy[k] for k in range(m2) if ct[k] < t0 + 0.2 * span) or sorted(cy[:6])
    L0 = b1[min(len(b1) - 1, int(0.6 * len(b1)))]
    sig = max(0.02, 1.4826 * med([abs(x - L0) for x in b1]))
    # spike: a multi-day elevation that recovers
    pk = max(range(m2), key=lambda k: sm[k])
    peak = sm[pk] - L0
    if peak >= 0.15:
        thr = L0 + 0.4 * peak
        a = pk
        while a > 0 and sm[a - 1] > thr:
            a -= 1
        b = pk
        while b < m2 - 1 and sm[b + 1] > thr:
            b += 1
        reg = [k for k in range(a, b + 1) if cy[k] > thr]
        if len(reg) >= 3 and ct[reg[-1]] - ct[reg[0]] >= 2:
            lend = med(sm[int(m2 * 0.85):])
            if lend - L0 <= max(0.35 * peak, 2 * sig) and ct[b] < t0 + 0.9 * span:
                on = ct[reg[0]]
                pre = [x for x in at if x < on]
                post = [x for x in at if x >= on]
                if len(pre) >= 6 and len(pre) > 1 and pre[-1] - pre[0] >= 10 and len(post) >= 7 and at[-1] - post[0] >= 14:
                    return 'spike_recovery', on
    # step scan: best two-level split by SSE
    if m2 >= 13:
        S = [0.0]
        S2 = [0.0]
        for y in cy:
            S.append(S[-1] + y)
            S2.append(S2[-1] + y * y)
        def sse(a, b):
            q = b - a
            s = S[b] - S[a]
            return (S2[b] - S2[a]) - s * s / q
        sse0 = sse(0, m2)
        bk, bv = 6, None
        for k in range(6, m2 - 6):
            w = sse(0, k) + sse(k, m2)
            if bv is None or w < bv:
                bk, bv = k, w
        diff = med(cy[bk:]) - med(cy[:bk])
        if diff >= 0.06 and (sse0 - bv) / sse0 >= 0.20:
            # rise or step? slope of the post-split segment
            h = (bk + m2) // 2
            p1 = cy[bk:h]
            p2 = cy[h:]
            rising = bool(p1 and p2 and med(p2) - med(p1) > 0.08)
            on = None
            if rising:
                # onset: first crossing of L0 + min(0.07, half the step) that stays up
                # and keeps climbing; back-extrapolate the climb to the local level
                thr = L0 + min(0.07, 0.5 * diff)
                for k in range(m2 - 4):
                    if sm[k] > thr and med(sm[k:k + 7]) > thr:
                        # follow-up slope over the next 10 days
                        j = k
                        while j < m2 and ct[j] <= ct[k] + 10:
                            j += 1
                        j = min(j, k + 15)
                        if j - k < 3:
                            continue
                        xs = ct[k:j]
                        ys = sm[k:j]
                        mx = sum(xs) / len(xs)
                        my = sum(ys) / len(ys)
                        den = sum((x - mx) ** 2 for x in xs)
                        sl = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den if den > 0 else 0.0
                        if sl <= 0.005:
                            continue
                        loc = med(sm[max(0, k - 5):k]) if k > 0 else L0
                        on = ct[k] - (sm[k] - loc) / sl
                        on = max(min(on, ct[k]), ct[k] - 5, ct[0])
                        break
            if on is None:
                on = 0.5 * (ct[bk - 1] + ct[bk])
            pre = [x for x in at if x < on]
            post = [x for x in at if x >= on]
            if len(pre) >= 6 and len(pre) > 1 and pre[-1] - pre[0] >= 10 and len(post) >= 7 and at[-1] - post[0] >= 14:
                if rising:
                    return 'sustained_rise', on
                return 'step_stable', on
    # rule C: a clear departure only at the very end, 2-5 elevated readings
    thr = L0 + 0.12
    j = m2 - 1
    cnt = 0
    while j >= 0 and cy[j] > thr:
        cnt += 1
        j -= 1
    if 2 <= cnt <= 5:
        tf = ct[j + 1]
        pre_t = [x for x in at if x < tf]
        if pre_t:
            midp = 0.5 * (pre_t[-1] + tf)
            if at[-1] - midp < 7:
                tail = cy[j + 1:]
                gap = tf - pre_t[-1] > 5
                mx = max((med(cy[q:q + 5]) for q in range(0, max(1, j - 3))), default=L0)
                ret = med(tail) <= mx + 0.05
                if not gap and not ret:
                    return 'insufficient_data', None
    return 'no_change', None

def main():
    ind = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    outd = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    os.makedirs(outd, exist_ok=True)
    for fn in sorted(os.listdir(ind)):
        if not fn.endswith('.in'):
            continue
        try:
            with open(os.path.join(ind, fn), encoding='utf-8') as f:
                d = json.load(f)
            lab, on = solve(d['timestamps'], d['values'])
        except Exception:
            lab, on = 'insufficient_data', None
        out = {'label': lab, 'onset_time': None if on is None else round(float(on), 4)}
        with open(os.path.join(outd, fn[:-3] + '.out'), 'w', encoding='utf-8') as f:
            f.write(json.dumps(out) + '\n')

if __name__ == '__main__':
    main()
