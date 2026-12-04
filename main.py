import json, math, os

def median(a):
    a = sorted(a); n = len(a)
    if n == 0: return 0.0
    return a[n//2] if n % 2 else 0.5*(a[n//2-1]+a[n//2])

def percentile(a, q):
    a = sorted(a)
    if not a: return 0.0
    i = q*(len(a)-1); lo = int(i); hi = min(lo+1, len(a)-1); f = i-lo
    return a[lo]*(1-f) + a[hi]*f

LOG15 = math.log(1.5)

def floor_split(t, v):
    """Return indices of active readings (floor cluster removed)."""
    act = list(range(len(t)))
    for _ in range(3):
        vals = sorted((v[i], i) for i in act)
        m = len(vals)
        if m < 4: break
        gaps = []
        for k in range(1, m):
            a, b = vals[k-1][0], vals[k][0]
            if a > 0 and b > 0:
                gaps.append((math.log(b/a), k))
        gaps.sort(key=lambda g: -g[0])
        found = False
        for g, k in gaps:
            if g < LOG15: break
            if k > 0.85*m: continue
            L = vals[:k]; U = vals[k:]
            lvals = [x[0] for x in L]; uvals = [x[0] for x in U]
            if percentile(lvals, 0.9) <= 0.2 * median(uvals):
                is_floor = True
            else:
                lt = [t[x[1]] for x in L]; ut = [t[x[1]] for x in U]
                lo = max(min(lt), min(ut)); hi = min(max(lt), max(ut))
                if hi <= lo: continue
                lc = sum(1 for x in lt if lo <= x <= hi)
                uc = sum(1 for x in ut if lo <= x <= hi)
                is_floor = (lc >= 2 and uc >= 2)
            if is_floor:
                act = sorted(x[1] for x in U)
                found = True
                break
        if not found: break
    return sorted(act)

def solve(t, v):
    n = len(t)
    act = floor_split(t, v)
    ta = [t[i] for i in act]; va = [v[i] for i in act]
    m = len(ta)
    if m < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    # glitch-cleaned values
    vc = list(va)
    for i in range(m):
        pre = vc[max(0, i-5):i]; post = vc[i+1:i+6]
        if len(pre) >= 2 and len(post) >= 2:
            pm = median(pre); qm = median(post)
            if va[i] > 2.5*max(pm, qm) or va[i] < 0.4*min(pm, qm):
                vc[i] = 0.5*(pm+qm)
    # smoothed level (7-reading centered median)
    L = [median(vc[max(0, i-3):i+4]) for i in range(m)]
    Bpre = percentile(L, 0.25)
    if Bpre <= 0: Bpre = median(L) or 1.0

    def onset_step(jstar):
        kpre = max(6, m//7)
        pre_level = median(vc[:kpre])
        post_level = median(vc[-kpre:])
        if pre_level <= 0 or post_level <= pre_level:
            return ta[jstar]
        thr = math.sqrt(pre_level*post_level)
        for k in range(max(0, jstar-20), m-3):
            if vc[k] >= thr and median(vc[k+1:k+4]) >= thr:
                return ta[k]
        return ta[jstar]

    def onset_rise(jstar):
        kpre = max(6, m//4)
        B0 = median(vc[:kpre])
        post_level = median(vc[-10:])
        level_onset = ta[jstar]
        if B0 > 0 and post_level > B0:
            frac = max(1.10, (post_level/B0)**0.12)
            thr = B0*frac
            for k in range(max(0, jstar-20), m-3):
                if vc[k] >= thr and median(vc[k+1:k+4]) >= thr:
                    level_onset = ta[k]
                    break
        j2 = slope_onset_index(jstar)
        if j2 is not None and abs(ta[j2] - level_onset) <= 15:
            return min(ta[j2], level_onset)
        return level_onset

    def slope_onset_index(jstar):
        # local slope of log(L) over +-6 readings; onset = first sustained slope jump
        z = [math.log(x) if x > 0 else -690.0 for x in L]
        W = 6
        Q1 = [0.0]*(m+1); Qt = [0.0]*(m+1)
        Qtt = [0.0]*(m+1); Qtz = [0.0]*(m+1)
        for i in range(m):
            Q1[i+1] = Q1[i]+z[i]
            Qt[i+1] = Qt[i]+ta[i]; Qtt[i+1] = Qtt[i]+ta[i]*ta[i]; Qtz[i+1] = Qtz[i]+ta[i]*z[i]
        def wslope(a, b):
            nn = b-a
            if nn < 3: return 0.0
            if ta[b-1]-ta[a] < 0.5: return 0.0
            St = Qt[b]-Qt[a]; Stt = Qtt[b]-Qtt[a]
            Sz = Q1[b]-Q1[a]; Stz = Qtz[b]-Qtz[a]
            d = nn*Stt - St*St
            return (nn*Stz-St*Sz)/d if d > 0 else 0.0
        sl = [wslope(max(0, i-W), min(m, i+W+1)) for i in range(m)]
        kq = max(6, m//4)
        s0 = percentile(sl[:kq], 0.75)
        s1 = percentile(sl[-kq:], 0.75)
        if s1 - s0 < 0.003 or s1 < 0.004:
            return None
        thr = s0 + 0.5*(s1-s0)
        for i in range(max(0, jstar-20), m-2):
            if sl[i] > thr and sl[i+1] > thr and sl[i+2] > thr:
                nxt = sl[i+3:i+18]
                if len(nxt) >= 5 and median(nxt) > thr:
                    return i
        return None

    # ---- spike check (level based) ----
    thr = 1.35 * Bpre
    best_run = None
    i = 0
    while i < m:
        if L[i] > thr:
            j = i
            while j < m and L[j] > thr: j += 1
            peak = max(L[i:j])
            if peak >= 1.45*Bpre and (j-i) >= 4:
                # raw elevated span around the run
                a = i
                while a > 0 and vc[a-1] > 1.3*Bpre: a -= 1
                b = j-1
                while b < m-1 and vc[b+1] > 1.3*Bpre: b += 1
                raw_span = ta[b]-ta[a]
                if raw_span >= 2 and (peak >= 1.6*Bpre or raw_span >= 7):
                    if best_run is None or peak > best_run[3]:
                        best_run = (j-i, i, j, peak)
            i = j
        else:
            i += 1
    if best_run is not None:
        ln, s, e, peak = best_run
        if s >= 6 and m - e >= 7 and ta[-1] - ta[e] >= 3:
            final = median(L[-15:])
            pre_run = median(L[max(0, s-10):s])
            if final <= 1.35*Bpre and peak >= 1.35*final and pre_run <= 1.35*final and pre_run >= 0.5*final:
                onset = ta[s]
                for k in range(max(0, s-6), min(m, s+3)):
                    if vc[k] > 1.25*Bpre:
                        onset = ta[k]; break
                return "spike_recovery", onset

    # ---- changepoint scan on log(smoothed level): linear + linear ----
    z = [math.log(x) if x > 0 else -690.0 for x in L]
    P1 = [0.0]*(m+1); P2 = [0.0]*(m+1); Pt = [0.0]*(m+1)
    Ptt = [0.0]*(m+1); Ptz = [0.0]*(m+1)
    for i in range(m):
        P1[i+1] = P1[i]+z[i]; P2[i+1] = P2[i]+z[i]*z[i]
        Pt[i+1] = Pt[i]+ta[i]; Ptt[i+1] = Ptt[i]+ta[i]*ta[i]; Ptz[i+1] = Ptz[i]+ta[i]*z[i]
    def sse_const(a, b):
        nn = b-a
        if nn <= 0: return 0.0
        Sz = P1[b]-P1[a]; Szz = P2[b]-P2[a]
        return Szz - Sz*Sz/nn
    def sse_lin(a, b):
        nn = b-a
        if nn < 2: return 0.0
        Sz = P1[b]-P1[a]; Szz = P2[b]-P2[a]
        St = Pt[b]-Pt[a]; Stt = Ptt[b]-Ptt[a]; Stz = Ptz[b]-Ptz[a]
        d = nn*Stt - St*St
        if d <= 0: return sse_const(a, b)
        r = Szz - Sz*Sz/nn - (nn*Stz-St*Sz)**2/(nn*d)
        return r if r > 0 else 0.0
    SSE0 = sse_const(0, m); SSEd = sse_lin(0, m)
    jmin = None
    for j in range(6, m):
        if ta[j-1]-ta[0] >= 10:
            jmin = j; break
    best = None
    if jmin is not None:
        jmax = m-5
        for j in range(jmin, jmax+1):
            s = sse_lin(0, j) + sse_lin(j, m)
            if best is None or s < best[0]:
                best = (s, j)
    if best is not None:
        sstar, jstar = best
        pre_med = median(vc[:jstar])
        post_first = median(vc[jstar:jstar+7])
        post_last = median(vc[-7:])
        post_n = m - jstar; post_span = ta[-1]-ta[jstar]
        significant = (sstar <= 0.85*SSE0) and (sstar <= 0.90*SSEd)
        elevated = max(post_first, post_last) >= 1.18*pre_med
        if significant and elevated:
            post_n0 = m - jstar; post_span0 = ta[-1]-ta[jstar]
            jsplit = jstar
            if post_n0 >= 7 and post_span0 >= 14:
                j2 = slope_onset_index(jstar)
                if j2 is not None:
                    jsplit = min(jstar, j2)
            post = vc[jsplit:]
            pn = len(post)
            f3 = median(post[:max(1, pn//3)])
            l3 = median(post[-max(1, pn//3):])
            post_n = m - jsplit; post_span = ta[-1]-ta[jsplit]
            if post_n >= 7 and post_span >= 14:
                if l3 >= 1.3*f3:
                    return "sustained_rise", onset_rise(jstar)
                if l3 <= 0.75*f3 and l3 <= 1.35*pre_med:
                    return "spike_recovery", onset_step(jstar)
                return "step_stable", onset_step(jstar)
            if post_n <= 5:
                c_time = ta[-1] - 0.5*(ta[jstar-1]+ta[jstar])
                if c_time < 7:
                    return "insufficient_data", None
                if l3 >= 1.3*f3:
                    return "sustained_rise", onset_rise(jstar)
                return "step_stable", onset_step(jstar)
            if max(post_first, post_last) >= 1.5*pre_med:
                if l3 >= 1.3*f3:
                    return "sustained_rise", onset_rise(jstar)
                return "step_stable", onset_step(jstar)
            return "insufficient_data", None
    # ---- tail departure / rule C ----
    base = median(vc[max(0, m-17):m-7]) if m > 7 else median(vc)
    if base <= 0: base = median(vc)
    cnt = 0
    k = m-1
    while k >= 0 and vc[k] > 1.2*base and cnt < 10:
        cnt += 1; k -= 1
    if 2 <= cnt <= 5:
        first_tail = k+1
        tail_med = median(vc[first_tail:])
        if not (vc[-1] < 0.85*tail_med and vc[-1] < 1.15*base):
            earlier_high = 0.0
            w = 7
            for a in range(0, max(1, int(0.8*m))):
                if a+w <= m:
                    earlier_high = max(earlier_high, median(L[a:a+w]))
            if not (earlier_high >= 1.25*base and tail_med <= 1.3*earlier_high):
                c_time = ta[-1] - 0.5*(ta[first_tail-1]+ta[first_tail]) if first_tail > 0 else 999
                if c_time < 7:
                    return "insufficient_data", None
    return "no_change", None

def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outp, exist_ok=True)
    for fn in sorted(os.listdir(inp)):
        if not fn.endswith(".in"): continue
        with open(os.path.join(inp, fn), "r", encoding="utf-8") as f:
            d = json.load(f)
        label, onset = solve(d["timestamps"], d["values"])
        stem = fn[:-3]
        with open(os.path.join(outp, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")

if __name__ == "__main__":
    main()
