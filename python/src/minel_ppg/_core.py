"""Numba port of the MinEl_PPG beat detector.

This is a line-by-line port of c/minel_ppg.c and c/numerics.c, which in turn
reproduce minel_ppg.m exactly. Internal arrays use 1-based indexing (slot 0
unused) so each block can be checked against the C and MATLAB sources.

Arithmetic is kept in the same order as the C code, numba's fastmath is off
(no fused multiply-add), and rounding follows C's round() (half away from
zero), so beat indices match the C and MATLAB implementations sample for
sample.
"""
import math

import numpy as np
from numba import njit

FS_MIN_DEFAULT = 30.0
_EPS = 2.220446049250313e-16


# --------------------------------------------------------------------------
# numerics (c/numerics.c)
# --------------------------------------------------------------------------
@njit(cache=True)
def _cround(x):
    """C round(): half away from zero."""
    if x >= 0.0:
        r = math.floor(x)
        if x - r >= 0.5:
            r += 1.0
        return r
    r = math.floor(-x)
    if -x - r >= 0.5:
        r += 1.0
    return -r


@njit(cache=True)
def _median(x, a, n):
    """MATLAB median of x[a:a+n] (mean of the middle two when n is even).
    Small windows (the RR and amplitude histories, at most 30 values) are
    insertion-sorted in a stack buffer, as in the C code; the sorted values,
    and so the median, are the same as with a full sort."""
    if n <= 32:
        s = np.empty(32)
        for i in range(n):
            v = x[a + i]
            j = i - 1
            while j >= 0 and s[j] > v:
                s[j + 1] = s[j]
                j -= 1
            s[j + 1] = v
    else:
        s = np.sort(x[a:a + n])
    if n % 2 == 1:
        return s[n // 2]
    return (s[n // 2 - 1] + s[n // 2]) / 2.0


@njit(cache=True)
def _prctile(x, a, n, p):
    """MATLAB prctile, default method: sorted values sit at percentiles
    100*(i-0.5)/n, linear interpolation between them, clamped at the ends."""
    s = np.sort(x[a:a + n])
    pos = n * p / 100.0 + 0.5
    if pos <= 1.0:
        return s[0]
    if pos >= n:
        return s[n - 1]
    i = int(math.floor(pos))
    f = pos - i
    return s[i - 1] + f * (s[i] - s[i - 1])


@njit(cache=True)
def _movmedian_odd(x, n, w, out):
    """movmedian with odd window w, endpoints shrink."""
    h = w // 2
    for i in range(n):
        a = i - h if i - h > 0 else 0
        b = i + h if i + h < n - 1 else n - 1
        out[i] = _median(x, a, b - a + 1)


@njit(cache=True)
def _movmad_even(x, n, w, out):
    """movmad(x, w) with even w: window [i - w/2, i + w/2 - 1], endpoints
    shrink; mad = median(|x - median(x)|) (not scaled)."""
    kb = w // 2
    kf = w // 2 - 1
    tmp = np.empty(w)
    for i in range(n):
        a = i - kb if i - kb > 0 else 0
        b = i + kf if i + kf < n - 1 else n - 1
        m = b - a + 1
        med = _median(x, a, m)
        for j in range(m):
            tmp[j] = abs(x[a + j] - med)
        out[i] = _median(tmp, 0, m)


@njit(cache=True)
def _movmad30_sliding(x, n, out):
    """movmad(x, 30) with a sliding sorted window (port of the C version):
    same multiset and median formula, so it equals _movmad_even exactly."""
    kb = 15
    kf = 14
    s = np.empty(32)
    m = 0
    i = 0
    while i <= kf and i < n:
        v = x[i]
        j = m - 1
        while j >= 0 and s[j] > v:
            s[j + 1] = s[j]
            j -= 1
        s[j + 1] = v
        m += 1
        i += 1
    for i in range(n):
        if i > 0:
            add = i + kf
            rem = i - kb - 1
            if rem >= 0:
                v = x[rem]
                j = 0
                while s[j] != v:
                    j += 1
                while j < m - 1:
                    s[j] = s[j + 1]
                    j += 1
                m -= 1
            if add < n:
                v = x[add]
                j = m - 1
                while j >= 0 and s[j] > v:
                    s[j + 1] = s[j]
                    j -= 1
                s[j + 1] = v
                m += 1
        if m % 2 == 1:
            med = s[m // 2]
        else:
            med = (s[m // 2 - 1] + s[m // 2]) / 2.0
        p = 0
        while p < m and s[p] < med:
            p += 1
        lo = p - 1
        hi = p
        need = m // 2
        prev = 0.0
        cur = 0.0
        for _ in range(need + 1):
            dl = abs(s[lo] - med) if lo >= 0 else math.inf
            dr = abs(s[hi] - med) if hi < m else math.inf
            prev = cur
            if dl <= dr:
                cur = dl
                lo -= 1
            else:
                cur = dr
                hi += 1
        out[i] = cur if m % 2 == 1 else (prev + cur) / 2.0


@njit(cache=True)
def _bandpass_coeffs(fs):
    """0.5-5 Hz first-order Butterworth band-pass along the same path as
    MATLAB butter(1, [0.5 5]/(fs/2), 'bandpass'): sftrans, bilinear (T = 2),
    poly. Identical to the last bit, which matters for block extrema."""
    T = 2.0
    w1 = 0.5 / (fs / 2)
    w2 = 5.0 / (fs / 2)
    Fl = 2 / T * math.tan(math.pi * w1 / T)
    Fh = 2 / T * math.tan(math.pi * w2 / T)
    Sg = (1.0 / (Fh - Fl)) ** -1.0
    bb = -1.0 * ((Fh - Fl) / 2.0)
    r = math.sqrt(bb * bb - Fh * Fl)
    Sp1 = bb + r
    Sp2 = bb - r
    Zg = Sg * ((2 - 0.0 * T) / T) / (((2 - Sp1 * T) / T) * ((2 - Sp2 * T) / T))
    Zp1 = (2 + Sp1 * T) / (2 - Sp1 * T)
    Zp2 = (2 + Sp2 * T) / (2 - Sp2 * T)
    b = np.empty(3)
    a = np.empty(3)
    b[0] = Zg * 1.0
    b[1] = Zg * 0.0
    b[2] = Zg * -1.0
    a[0] = 1.0
    a[1] = (0.0 - Zp1 * 1.0) - Zp2 * 1.0
    a[2] = 0.0 - Zp2 * (0.0 - Zp1 * 1.0)
    return b, a


@njit(cache=True)
def _filtfilt3_extrema(b, a, x, n, out, blk_e, nb, imin, imax):
    """filtfilt (odd reflection of 6 samples, steady-state initial
    conditions) for a 3-coefficient IIR, with each block's minimum and
    maximum found during the reverse pass. Scanning backwards with <= / >=
    keeps the earliest sample on ties, as MATLAB's min/max do.
    blk_e holds 1-based block ends; imin/imax receive 1-based indices."""
    lr = 6
    if n <= lr:
        return -1
    kdc = (b[0] + b[1] + b[2]) / (a[0] + a[1] + a[2])
    c2 = 0.0 + (b[2] - kdc * a[2])
    c1 = c2 + (b[1] - kdc * a[1])
    nv = n + 2 * lr
    w = np.empty(nv)
    b0 = b[0]
    b1 = b[1]
    b2 = b[2]
    a1 = a[1]
    a2 = a[2]

    v0 = 2 * x[0] - x[lr]
    z0 = c1 * v0
    z1 = c2 * v0
    for i in range(lr):
        xi = 2 * x[0] - x[lr - i]
        yi = z0 + b0 * xi
        z0 = z1 - a1 * yi + b1 * xi
        z1 = b2 * xi - a2 * yi
        w[i] = yi
    for i in range(n):
        xi = x[i]
        yi = z0 + b0 * xi
        z0 = z1 - a1 * yi + b1 * xi
        z1 = b2 * xi - a2 * yi
        w[lr + i] = yi
    for i in range(lr):
        xi = 2 * x[n - 1] - x[n - 2 - i]
        yi = z0 + b0 * xi
        z0 = z1 - a1 * yi + b1 * xi
        z1 = b2 * xi - a2 * yi
        w[lr + n + i] = yi

    wl = w[nv - 1]
    z0 = c1 * wl
    z1 = c2 * wl
    for i in range(nv - 1, lr + n - 1, -1):
        xi = w[i]
        yi = z0 + b0 * xi
        z0 = z1 - a1 * yi + b1 * xi
        z1 = b2 * xi - a2 * yi
    last = blk_e[nb]
    q = nb - 1
    vmin = 0.0
    vmax = 0.0
    for j in range(n - 1, -1, -1):
        xi = w[lr + j]
        yi = z0 + b0 * xi
        z0 = z1 - a1 * yi + b1 * xi
        z1 = b2 * xi - a2 * yi
        out[j] = yi
        s1 = j + 1
        if s1 <= last:
            while s1 <= blk_e[q]:
                q -= 1
            if s1 == blk_e[q + 1]:
                imin[q] = s1
                imax[q] = s1
                vmin = yi
                vmax = yi
            else:
                if yi <= vmin:
                    vmin = yi
                    imin[q] = s1
                if yi >= vmax:
                    vmax = yi
                    imax[q] = s1
    return 0


@njit(cache=True)
def _find_pos(s, n, v):
    """1-based position of v in sorted s[0:n], first match; 0 if absent."""
    lo = 0
    hi = n - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if s[mid] < v:
            lo = mid + 1
        else:
            hi = mid
    if n > 0 and s[lo] == v:
        return lo + 1
    return 0


@njit(cache=True)
def _score(z, tw, ratio, cap, w):
    return math.pow(math.exp(-0.5 * z * z), tw) * math.pow(min(max(ratio, 0.05), cap), w)


# --------------------------------------------------------------------------
# rhythm-aware detector on the sparse stream (detect_beats)
# --------------------------------------------------------------------------
@njit(cache=True)
def _detect_beats(s1, N, fs, out):
    """Returns the number of beats; out[0:k] holds 1-based stream positions."""
    if N < 15:
        return 0
    AMP_CAP = 1.5
    AMP_W = 0.3
    RR_G1 = 0.6
    RR_G2 = 1.6
    GATE_ESCAPE = 3
    HR_INIT = 120.0
    HR_UP = 130.0
    HR_DN = 110.0

    s = np.zeros(N + 2)
    sa = np.zeros(N + 3)
    for i in range(1, N + 1):
        s[i] = s1[i - 1]
        sa[i] = abs(s[i])

    msum = 0.0
    for i in range(1, N + 1):
        msum += sa[i]
    off = 0.0010 * (msum / N)
    alpha = 0.202
    m_slow = np.zeros(N + 2, np.bool_)
    m_fast = np.zeros(N + 2, np.bool_)
    fast = np.zeros(N + 2, np.bool_)
    mask = np.zeros(N + 2, np.bool_)
    f5 = 1.0 / 5.0
    f3 = 1.0 / 3.0
    for i in range(1, N + 1):
        u1 = sa[i + 1] if i + 1 <= N else 0.0
        c2 = 0.5 * sa[i] + 0.5 * u1
        um2 = sa[i - 2] if i - 2 >= 1 else 0.0
        um1 = sa[i - 1] if i - 1 >= 1 else 0.0
        up1 = sa[i + 1] if i + 1 <= N else 0.0
        up2 = sa[i + 2] if i + 2 <= N else 0.0
        c5 = (((f5 * um2 + f5 * um1) + f5 * sa[i]) + f5 * up1) + f5 * up2
        c3 = (f3 * um1 + f3 * sa[i]) + f3 * up1
        m_slow[i] = (alpha * sa[i] + (1 - alpha) * c2) > c5 + off
        m_fast[i] = sa[i] > c3 + off

    # heart-rate regime with hysteresis
    st = np.zeros(N + 1, np.int64)
    nst = 0
    for i in range(1, N + 1):
        if m_slow[i] and (i == 1 or not m_slow[i - 1]):
            nst += 1
            st[nst] = i
    if nst >= 4:
        nr = nst - 1
        dst = np.empty(nr)
        mm = np.empty(nr)
        reg = np.zeros(nr + 1, np.bool_)
        for k in range(nr):
            dst[k] = st[k + 2] - st[k + 1]
        _movmedian_odd(dst, nr, 9, mm)
        state = (60 * fs / mm[0]) > HR_INIT
        for k in range(1, nr + 1):
            hr = 60 * fs / mm[k - 1]
            if state and hr < HR_DN:
                state = False
            elif (not state) and hr > HR_UP:
                state = True
            reg[k] = state
        cs = 0
        nxt = 2
        for i in range(1, N + 1):
            if nxt <= nst and st[nxt] == i:
                cs += 1
                nxt += 1
            fast[i] = reg[min(cs + 1, nr)]
    for i in range(1, N + 1):
        mask[i] = m_fast[i] if fast[i] else m_slow[i]

    # candidates: maximum of each region
    cl = np.zeros(N + 1, np.int64)
    ca = np.zeros(N + 1)
    nc = 0
    for i in range(1, N + 1):
        if mask[i] and (i == 1 or not mask[i - 1]):
            e = i
            while e + 1 <= N and mask[e + 1]:
                e += 1
            im = i
            for k in range(i + 1, e + 1):
                if s[k] > s[im]:
                    im = k
            nc += 1
            cl[nc] = im
            ca[nc] = s[im]
    if nc == 0:
        return 0

    win_len = min(N, int(_cround(58 * fs)))
    base = 0.001 * _prctile(s, 1 + (N - win_len), win_len, 71.0)
    nv = 0
    for k in range(1, nc + 1):
        if ca[k] > base:
            nv += 1
            cl[nv] = cl[k]
            ca[nv] = ca[k]
    nc = nv
    if nc == 0:
        return 0

    # RR-adaptive acceptance with the dicrotic contest
    min_dist = 1
    rr_tol = 0.123
    low_f = 0.366
    high_f = 1.220
    MIN_RR_FLOOR = 0.35 * fs
    cap_q = nc + 4
    qi = np.zeros(cap_q + 1, np.int64)
    qa = np.zeros(cap_q + 1)
    acc = 0
    rr_hist = np.zeros(11)
    amp_hist = np.zeros(11)
    rr_cnt = 0
    rr_p = 0
    amp_cnt = 0
    amp_p = 0
    last_rr_added = False
    n_gate_miss = 0
    dev = 0.0
    med_rr = 0.0
    rr_dirty = True
    cv_dirty = True
    amp_dirty = True
    rr_med = 0.0
    cv_rr = 0.0
    amp_med = 0.0
    dvv = np.empty(10)

    for i in range(1, nc + 1):
        cur_t = cl[i]
        cur_a = ca[i]
        cf = fast[cur_t]
        have_rr = acc >= 2 and rr_cnt >= 1
        relax = 0.0
        if have_rr and rr_dirty:
            rr_med = _median(rr_hist, 1, rr_cnt)
            rr_dirty = False
        if have_rr and rr_cnt >= 5 and not cf:
            if cv_dirty:
                for k in range(rr_cnt):
                    dvv[k] = abs(rr_hist[k + 1] - rr_med)
                rr_mad = 1.4826 * _median(dvv, 0, rr_cnt)
                cv_rr = rr_mad / max(rr_med, _EPS)
                cv_dirty = False
            relax = min(1.0, max(0.0, (cv_rr - 0.10) / 0.15))
        notch_thr = 0.60 - 0.25 * relax
        rr_dev = math.nan
        if have_rr:
            med_rr = rr_med
            rr_dev = abs(cur_t - (qi[acc] + med_rr)) / med_rr
        mult = low_f
        if (not math.isnan(rr_dev)) and rr_dev > rr_tol:
            mult = high_f
        if acc >= 1 and (cur_t - qi[acc]) < min_dist:
            continue
        if cur_a <= mult * base:
            continue

        if have_rr:
            dt = cur_t - qi[acc]
            if cf:
                lo = max(0.35 * med_rr, MIN_RR_FLOOR)
            else:
                lo = max(0.30 * med_rr, MIN_RR_FLOOR)
            hi = 0.70 * med_rr
            if dt >= lo and dt <= hi:
                if amp_dirty:
                    amp_med = _median(amp_hist, 1, amp_cnt)
                    amp_dirty = False
                ref_a = amp_med
                prev_t = qi[acc - 1]
                cv = 1.25 * dev / med_rr
                tw = min(1.0, max(0.0, (med_rr - 4) / 4)) * min(1.0, max(0.0, (0.25 - cv) / 0.15))
                w = AMP_W * tw + (1 - tw)
                cap = AMP_CAP * tw + 10 * (1 - tw)
                sg = max(1.0, 0.2 * med_rr)
                dl = (qi[acc] - prev_t - med_rr) / sg
                dc = (cur_t - prev_t - med_rr) / sg
                s_last = _score(dl, tw, qa[acc] / ref_a, cap, w)
                s_cur = _score(dc, tw, cur_a / ref_a, cap, w)
                if s_cur > s_last:
                    qi[acc] = cur_t
                    qa[acc] = cur_a
                    if last_rr_added:
                        rr_hist[rr_p] = cur_t - prev_t
                        rr_dirty = True
                        cv_dirty = True
                    amp_hist[amp_p] = cur_a
                    amp_dirty = True
                    continue
                if cur_a / ref_a < notch_thr:
                    continue

        # accept
        acc += 1
        qi[acc] = cur_t
        qa[acc] = cur_a
        amp_p = amp_p % 10 + 1
        amp_hist[amp_p] = cur_a
        amp_cnt = min(amp_cnt + 1, 10)
        amp_dirty = True
        last_rr_added = False
        if acc >= 2:
            new_rr = float(qi[acc] - qi[acc - 1])
            ok = True
            if rr_cnt >= 3:
                ok = new_rr >= RR_G1 * med_rr and new_rr <= RR_G2 * med_rr
                if ok:
                    n_gate_miss = 0
                else:
                    n_gate_miss += 1
                    if n_gate_miss >= GATE_ESCAPE:
                        rr_cnt = 0
                        rr_p = 0
                        n_gate_miss = 0
                        ok = True
                        rr_dirty = True
                        cv_dirty = True
            if ok:
                if rr_cnt == 0:
                    dev = 0.15 * new_rr
                else:
                    dev = 0.8 * dev + 0.2 * abs(new_rr - med_rr)
                rr_p = rr_p % 10 + 1
                rr_hist[rr_p] = new_rr
                rr_cnt = min(rr_cnt + 1, 10)
                last_rr_added = True
                rr_dirty = True
                cv_dirty = True

    # searchback: recover missed beats in long gaps
    if acc >= 2:
        rr_all = np.zeros(cap_q + 1)
        nra = acc - 1
        for k in range(1, nra + 1):
            rr_all[k] = qi[k + 1] - qi[k]
        s0 = max(1, nra - 9)
        mrr = _median(rr_all, s0, nra - s0 + 1)
        ref_a = _median(qa, 1, acc)
        m_all = _median(rr_all, 1, nra)
        dv = np.empty(nra)
        for k in range(nra):
            dv[k] = abs(rr_all[k + 1] - m_all)
        cv_g = 1.4826 * _median(dv, 0, nra) / max(m_all, _EPS)
        idx = 2
        while idx <= acc:
            a_ = qi[idx - 1]
            b_ = qi[idx]
            mlt = 1.8 if fast[a_] else 1.5
            if b_ - a_ > mlt * mrr:
                tw = min(1.0, max(0.0, (mrr - 4) / 4)) * min(1.0, max(0.0, (0.25 - cv_g) / 0.15))
                w = AMP_W * tw + (1 - tw)
                cap = AMP_CAP * tw + 10 * (1 - tw)
                sg = max(1.0, 0.2 * mrr)
                best = 0
                bsc = -math.inf
                for k in range(1, nc + 1):
                    if cl[k] >= a_ + min_dist and cl[k] <= b_ - min_dist:
                        z = (cl[k] - a_ - mrr) / sg
                        sc = _score(z, tw, ca[k] / ref_a, cap, w)
                        if best == 0 or sc > bsc:
                            best = k
                            bsc = sc
                if best != 0 and ca[best] > 0.5 * base:
                    if acc + 1 > cap_q:
                        cap_q *= 2
                        qi2 = np.zeros(cap_q + 1, np.int64)
                        qa2 = np.zeros(cap_q + 1)
                        ra2 = np.zeros(cap_q + 1)
                        qi2[:acc + 1] = qi[:acc + 1]
                        qa2[:acc + 1] = qa[:acc + 1]
                        qi = qi2
                        qa = qa2
                        rr_all = ra2
                    for k in range(acc, idx - 1, -1):
                        qi[k + 1] = qi[k]
                        qa[k + 1] = qa[k]
                    qi[idx] = cl[best]
                    qa[idx] = ca[best]
                    acc += 1
                    nra = acc - 1
                    for k in range(1, nra + 1):
                        rr_all[k] = qi[k + 1] - qi[k]
                    s0 = max(1, nra - 9)
                    mrr = _median(rr_all, s0, nra - s0 + 1)
                    continue
            idx += 1

    # final close-pair resolution
    if acc >= 3:
        nra = acc - 1
        rr_all = np.zeros(nra + 1)
        for k in range(1, nra + 1):
            rr_all[k] = qi[k + 1] - qi[k]
        mrr = _median(rr_all, 1, nra)
        rf = max(int(_cround(0.25 * fs)), int(_cround(0.35 * mrr)))
        rs = max(int(_cround(0.30 * fs)), int(_cround(0.40 * mrr)))
        ref_a = _median(qa, 1, acc)
        dv = np.empty(nra)
        for k in range(nra):
            dv[k] = abs(rr_all[k + 1] - mrr)
        cv_g = 1.4826 * _median(dv, 0, nra) / max(mrr, _EPS)
        tw = min(1.0, max(0.0, (mrr - 4) / 4)) * min(1.0, max(0.0, (0.25 - cv_g) / 0.15))
        w = AMP_W * tw + (1 - tw)
        cap = AMP_CAP * tw + 10 * (1 - tw)
        sg = max(1.0, 0.2 * mrr)
        nq = acc
        i = 2
        while i <= nq:
            refrac = rf if fast[qi[i]] else rs
            if qi[i] - qi[i - 1] < refrac:
                if i > 2:
                    anc = qi[i - 2]
                    d1 = (qi[i - 1] - anc - mrr) / sg
                    d2 = (qi[i] - anc - mrr) / sg
                    sc1 = _score(d1, tw, qa[i - 1] / ref_a, cap, w)
                    sc2 = _score(d2, tw, qa[i] / ref_a, cap, w)
                    drop_second = sc2 < sc1
                else:
                    drop_second = qa[i] < qa[i - 1]
                dl_ = i if drop_second else i - 1
                for k in range(dl_, nq):
                    qi[k] = qi[k + 1]
                    qa[k] = qa[k + 1]
                nq -= 1
                if (not drop_second) and i > 2:
                    i -= 1
            else:
                i += 1
        acc = nq
    for k in range(1, acc + 1):
        out[k - 1] = qi[k]
    return acc


# --------------------------------------------------------------------------
# adaptive refractory blanking
# --------------------------------------------------------------------------
@njit(cache=True)
def _blank_refractory(cand, n, sidx, sval, ns, fs):
    """cand[0:n] sorted 1-based sample indices; keeps accepted ones in place
    and returns their count."""
    SWAP_RATIO = 1.5
    c = np.zeros(n + 1, np.int64)
    amp = np.zeros(n + 1)
    m = 0
    for i in range(n):
        p = _find_pos(sidx, ns, cand[i])
        if p:
            m += 1
            c[m] = cand[i]
            amp[m] = sval[p - 1]
    if m == 0:
        return 0
    MIN_RR = max(2, int(_cround(0.27 * fs)))
    MAX_REFR = int(_cround(1.00 * fs))
    MIN_RR_FLOOR = int(_cround(0.35 * fs))
    ADAPT = 0.45
    MUST = 1.10
    PLO = 0.40
    PHI = 0.65
    AMPR = 0.40
    AMP_MINB = 5
    RW = 8
    rr_hist = np.zeros(8)
    amp_hist = np.zeros(8)
    rr_count = 0
    amp_count = 1
    amp_hist[0] = amp[1]
    accd = np.zeros(m + 1, np.bool_)
    accd[1] = True
    last_i = 1
    prev_peak = -1
    have_prev = False
    rr_dirty = True
    amp_dirty = True
    rr_med = 0.0
    amp_med = 0.0
    for i in range(2, m + 1):
        dt = c[i] - c[last_i]
        if rr_count > 0 and rr_dirty:
            rr_med = _median(rr_hist, 0, rr_count)
            rr_dirty = False
        med_rr = 2.0 * MIN_RR if rr_count == 0 else rr_med
        rej = dt < MIN_RR
        if (not rej) and dt <= MUST * med_rr:
            refr = min(MAX_REFR, max(MIN_RR, int(_cround(ADAPT * med_rr))))
            if dt < refr:
                rej = True
            elif amp_count >= AMP_MINB:
                if amp_dirty:
                    amp_med = _median(amp_hist, 0, amp_count)
                    amp_dirty = False
                med_amp = amp_med
                lo = max(PLO * med_rr, float(MIN_RR_FLOOR))
                hi = PHI * med_rr
                if med_amp > 0 and dt >= lo and dt <= hi and amp[i] < AMPR * med_amp:
                    rej = True
        if rej and amp[i] > SWAP_RATIO * amp[last_i]:
            if (not have_prev) or (c[i] - prev_peak) >= MIN_RR:
                accd[last_i] = False
                accd[i] = True
                if have_prev and rr_count > 0:
                    rr_hist[rr_count - 1] = c[i] - prev_peak
                    rr_dirty = True
                if amp_count > 0:
                    amp_hist[amp_count - 1] = amp[i]
                    amp_dirty = True
                last_i = i
                continue
        if rej:
            continue
        accd[i] = True
        prev_peak = c[last_i]
        have_prev = True
        if rr_count < RW:
            rr_hist[rr_count] = dt
            rr_count += 1
        else:
            for k in range(RW - 1):
                rr_hist[k] = rr_hist[k + 1]
            rr_hist[RW - 1] = dt
        if amp_count < RW:
            amp_hist[amp_count] = amp[i]
            amp_count += 1
        else:
            for k in range(RW - 1):
                amp_hist[k] = amp_hist[k + 1]
            amp_hist[RW - 1] = amp[i]
        rr_dirty = True
        amp_dirty = True
        last_i = i
    k = 0
    for i in range(1, m + 1):
        if accd[i]:
            cand[k] = c[i]
            k += 1
    return k


# --------------------------------------------------------------------------
# slope and amplitude quality gate
# --------------------------------------------------------------------------
@njit(cache=True)
def _quality_gate(cand, n, sidx, sval, ns, fs):
    if n == 0:
        return 0
    slopes = np.empty(n)
    mad = np.empty(n)
    pos = np.empty(n, np.int64)
    for k in range(n):
        p = _find_pos(sidx, ns, cand[k])
        pos[k] = p
        if p > 1:
            a = sval[p - 1] - sval[p - 2]
            dt = (sidx[p - 1] - sidx[p - 2]) / fs
            slopes[k] = max(0.0, a / dt)
        else:
            slopes[k] = abs(sval[p - 1] - sval[p]) / ((sidx[p] - sidx[p - 1]) / fs)
    m = 0
    if n >= 30:
        _movmad30_sliding(slopes, n, mad)
        for k in range(n):
            md = 1e-6 if mad[k] < 1e-6 else mad[k]
            sqi = min(1.0, slopes[k] / (4 * md))
            if sqi >= 0.025:
                cand[m] = cand[k]
                pos[m] = pos[k]
                m += 1
    else:
        med = _median(slopes, 0, n)
        dv = np.empty(n)
        for k in range(n):
            dv[k] = abs(slopes[k] - med)
        md = _median(dv, 0, n)
        if md < 1e-6:
            md = 1e-6
        for k in range(n):
            sqi = min(1.0, slopes[k] / (4 * md))
            if sqi >= 0.025:
                cand[m] = cand[k]
                pos[m] = pos[k]
                m += 1
    if m > 0:
        h = np.empty(m)
        for k in range(m):
            h[k] = sval[pos[k] - 1]
        thr = 0.025 * _prctile(h, 0, m, 70.0)
        q = 0
        for k in range(m):
            if h[k] >= thr:
                cand[q] = cand[k]
                q += 1
        m = q
    return m


# --------------------------------------------------------------------------
# full pipeline
# --------------------------------------------------------------------------
@njit(cache=True)
def _sparse_stream(ppg, fs, D):
    """Steps 1-3: decimate, difference, band-pass, block extrema.
    Returns (d, sidx, sval) with 1-based sidx; empty arrays if too short."""
    n = ppg.shape[0]
    fsu = fs / D
    nd = (n + D - 1) // D
    dx = np.empty(nd)
    d = np.empty(nd)
    prev = ppg[0] if math.isfinite(ppg[0]) else 0.0
    dx[0] = 0.0
    for i in range(1, nd):
        v = ppg[i * D]
        if not math.isfinite(v):
            v = 0.0
        dx[i] = v - prev
        prev = v
    b, a = _bandpass_coeffs(fsu)
    T = 10
    integer_rate = fsu == _cround(fsu)
    FsI = int(_cround(fsu))
    if integer_rate:
        nblk = int(math.floor(nd * T / (2.0 * FsI)))
    else:
        nblk = int(math.floor(nd * T / (2.0 * fsu)))
    if nblk < 20:
        return d, np.zeros(0, np.int64), np.zeros(0)
    e = np.empty(nblk + 1, np.int64)
    cblk = 2.0 * fsu / T
    for j in range(nblk + 1):
        if integer_rate:
            if (2 * FsI) % T == 0:
                e[j] = j * ((2 * FsI) // T)
            else:
                e[j] = int(math.floor((4.0 * j * FsI + T) / (2.0 * T)))
        else:
            e[j] = int(_cround(j * cblk))
    imn = np.zeros(nblk, np.int64)
    imx = np.zeros(nblk, np.int64)
    if _filtfilt3_extrema(b, a, dx, nd, d, e, nblk, imn, imx) != 0:
        return d, np.zeros(0, np.int64), np.zeros(0)
    ns = 2 * nblk
    sidx = np.empty(ns, np.int64)
    sval = np.empty(ns)
    for j in range(nblk):
        lo = min(imn[j], imx[j])
        hi = max(imn[j], imx[j])
        sidx[2 * j] = lo
        sidx[2 * j + 1] = hi
        sval[2 * j] = d[lo - 1]
        sval[2 * j + 1] = d[hi - 1]
    return d, sidx, sval


@njit(cache=True)
def _minel_ppg(ppg, fs, fs_min):
    """Returns 1-based native beat indices (MATLAB convention), sorted, unique."""
    D = int(math.floor(fs / fs_min))
    if D < 1:
        D = 1
    d, sidx, sval = _sparse_stream(ppg, fs, D)
    ns = sidx.shape[0]
    if ns == 0:
        return np.zeros(0, np.int64)
    fsu = fs / D
    nd = d.shape[0]
    pos = np.zeros(ns + 1, np.int64)
    np_ = _detect_beats(sval, ns, 10.0, pos)
    cand = np.empty(np_ + 1, np.int64)
    for k in range(np_):
        cand[k] = sidx[pos[k] - 1]
    cand[:np_] = np.sort(cand[:np_])
    np_ = _blank_refractory(cand, np_, sidx, sval, ns, fsu)
    np_ = _quality_gate(cand, np_, sidx, sval, ns, fsu)
    beats = np.empty(np_, np.int64)
    for k in range(np_):
        kk = cand[k]
        pkf = float(kk)
        if kk > 1 and kk < nd:
            ym = d[kk - 2]
            y0 = d[kk - 1]
            yp = d[kk]
            den = ym - 2 * y0 + yp
            delta = 0.0
            if den < 0:
                delta = 0.5 * (ym - yp) / den
            pkf = kk + max(-0.5, min(0.5, delta))
        beats[k] = int(_cround(D * (pkf - 1) + 1))
    return np.unique(beats)
