# SPDX-License-Identifier: GPL-3.0-or-later
"""Numba port of c/msptd_pb.c: MSPTDfast v2 as the ppg-beats benchmark runs it.

LICENSE: GPL-3.0-or-later (not Apache-2.0 like minel_ppg).
This file translates code from the ppg-beats toolbox by Peter H. Charlton:
  msptdfastv2_beat_detector.m (MIT, Copyright (c) 2022, 2024 Peter H. Charlton)
  preprocess_ppg_signal.m, detect_ppg_beats.m, tidy_beats.m
  (GPL-3.0, Copyright (c) 2022 Peter H. Charlton)
via the repository's C port, c/msptd_pb.c. As a translation of GPL-3.0 code,
it is distributed under the GNU General Public License v3.0 or later, WITHOUT
ANY WARRANTY; see LICENSE.

  1. pre-filter (preprocess_ppg_signal.m): Kaiser-window FIR low-pass
     (stop 6.93 Hz, pass 10 Hz), then baseline removal by subtracting a
     low-pass (stop 0.6 Hz, pass 1.02 Hz) of the Tukey-windowed signal, both
     zero-phase; designed as MATLAB kaiserord + fir1(..., 'scale')
  2. msptdfastv2_beat_detector.m: 6 s windows (20% overlap), decimation to
     about 20 Hz, linear detrend, multi-scale local maxima/minima over scales
     covering heart rates >= 30 bpm, refinement at the native rate
  3. detect_ppg_beats.m: tidy_peaks_and_onsets and calc_mid_amp_points (the
     mid-amplitude fiducial the benchmark scores)

Indices are 1-based sample indices (MATLAB convention) throughout; the public
wrappers convert to 0-based. Arithmetic follows the C code's order, without
fused multiply-add, so beat indices match it exactly.
"""
import math

import numpy as np
from numba import njit


# --------------------------------------------------------------------------
# helpers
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
def _push(a, n, x):
    """Append x to a[0:n], growing a; returns (a, n + 1)."""
    if n == a.shape[0]:
        b = np.empty(max(64, 2 * a.shape[0]), np.int64)
        b[:n] = a[:n]
        a = b
    a[n] = x
    return a, n + 1


@njit(cache=True)
def _unique_sorted(a, n):
    """Sort a[0:n] and remove duplicates in place; returns the new length."""
    if n <= 0:
        return 0
    a[:n] = np.sort(a[:n])
    m = 1
    for i in range(1, n):
        if a[i] != a[m - 1]:
            a[m] = a[i]
            m += 1
    return m


# --------------------------------------------------------------------------
# 1. pre-filter
# --------------------------------------------------------------------------
@njit(cache=True)
def _bessel_i0(x):
    s = 1.0
    term = 1.0
    q = x * x / 4.0
    for k in range(1, 200):
        term *= q / (float(k) * k)
        s += term
        if term < 1e-17 * s:
            break
    return s


@njit(cache=True)
def _kaiser_lpf(Fstop, Fpass, fs):
    """MATLAB: [N,Wn,beta,type] = kaiserord([Fstop Fpass]/(fs/2), [1 0], [0.01 0.05]);
               b = fir1(N, Wn, type, kaiser(N+1, beta), 'scale')."""
    A = -20.0 * math.log10(0.01)
    if A > 50:
        beta = 0.1102 * (A - 8.7)
    elif A >= 21:
        beta = 0.5842 * math.pow(A - 21, 0.4) + 0.07886 * (A - 21)
    else:
        beta = 0.0
    df = (Fpass - Fstop) / fs
    N = int(math.ceil((A - 7.95) / (2 * math.pi * 2.285 * df)))
    Wn = (Fstop + Fpass) / fs
    b = np.empty(N + 1)
    s = 0.0
    i0b = _bessel_i0(beta)
    for k in range(N + 1):
        m = k - N / 2.0
        if m == 0:
            h = Wn
        else:
            h = math.sin(math.pi * Wn * m) / (math.pi * m)
        r = 0.0 if N == 0 else 2.0 * k / N - 1.0
        w = _bessel_i0(beta * math.sqrt(max(0.0, 1.0 - r * r))) / i0b
        b[k] = h * w
        s += b[k]
    for k in range(N + 1):
        b[k] /= s
    return b


@njit(cache=True)
def _filter_fir(b, nc, x, n, y, zi):
    """FIR filter() in the DF2T arithmetic order of numerics.c (unrolled)."""
    ns = nc - 1
    for t in range(n):
        if t < ns:
            acc = zi[t]
            jstart = t
        else:
            acc = b[ns] * x[t - ns] - 0.0
            jstart = ns - 1
        for j in range(jstart, 0, -1):
            acc = acc - 0.0 + b[j] * x[t - j]
        y[t] = acc + b[0] * x[t]


@njit(cache=True)
def _filtfilt_fir(b, x, n, out):
    """filtfilt(b, 1, x) as MATLAB: odd reflection of 3*(nc-1) samples at each
    end, steady-state initial conditions. Returns -1 if x is too short."""
    nc = b.shape[0]
    lr = 3 * (nc - 1)
    if n <= lr:
        return -1
    a = np.zeros(nc)
    a[0] = 1.0
    sb = 0.0
    sa = 0.0
    for j in range(nc):
        sb += b[j]
        sa += a[j]
    kdc = sb / sa
    si = np.empty(nc)
    c = 0.0
    for j in range(nc - 1, -1, -1):
        c = c + (b[j] - kdc * a[j])
        si[j] = c
    nv = n + 2 * lr
    v = np.empty(nv)
    w = np.empty(nv)
    z = np.empty(nc)
    for i in range(lr):
        v[i] = 2 * x[0] - x[lr - i]
    v[lr:lr + n] = x[:n]
    for i in range(lr):
        v[lr + n + i] = 2 * x[n - 1] - x[n - 2 - i]
    for m in range(nc - 1):
        z[m] = si[m + 1] * v[0]
    _filter_fir(b, nc, v, nv, w, z)
    w[:] = w[::-1].copy()
    for m in range(nc - 1):
        z[m] = si[m + 1] * w[0]
    _filter_fir(b, nc, w, nv, v, z)
    for i in range(n):
        out[i] = v[nv - 1 - lr - i]
    return 0


@njit(cache=True)
def _charlton_filter(x, n, fs, bh, bl):
    """preprocess_ppg_signal.m: elim_vhfs3 + elim_vlfs."""
    y = x[:n].copy()
    t = np.empty(n)
    nh = bh.shape[0]
    nl = bl.shape[0]
    if n > 3 * (nh - 1):
        _filtfilt_fir(bh, y, n, t)
        y[:] = t
    if n > 3 * (nl - 1):
        u = np.empty(n)
        r = 0.5 * 2 / ((n - 1) / fs)               # tukeywin(n, r): 0.5 s tapers
        if r > 1:
            r = 1.0
        tl = int(math.floor(r * (n - 1) / 2)) + 1
        for i in range(n):
            w = 1.0
            if r > 0:
                j = i if i < n - 1 - i else n - 1 - i
                if j < tl:
                    tt = j * (1.0 / (n - 1))
                    w = (1 + math.cos(math.pi * (2 * tt / r - 1))) / 2
            u[i] = y[i] * w
        _filtfilt_fir(bl, u, n, t)
        for i in range(n):
            y[i] = y[i] - t[i]
    return y


# --------------------------------------------------------------------------
# 2. MSPTDfast v2
# --------------------------------------------------------------------------
@njit(cache=True)
def _msptd_scalogram(x0, N, fs, p, t):
    """detect_peaks_and_onsets_using_msptd (lms_calc_method 1, reduced scales).
    Returns (p, np_, t, nt) with 1-based positions."""
    np_ = 0
    nt = 0
    L = int(math.ceil(N / 2.0)) - 1
    if L < 1:
        return p, np_, t, nt
    durn = N / fs
    first = 0
    max_scale = 0
    for k in range(1, L + 1):
        if float(L) / k / durn >= 30.0 / 60.0:
            if first == 0:
                first = k
            max_scale = k
    if max_scale == 0:
        return p, np_, t, nt

    x = np.empty(N + 1)
    tb = (N + 1) / 2.0
    xb = 0.0
    sxt = 0.0
    stt = 0.0
    for i in range(1, N + 1):
        xb += x0[i - 1]
    xb /= N
    for i in range(1, N + 1):
        sxt += (i - tb) * (x0[i - 1] - xb)
        stt += (i - tb) * (i - tb)
    slope = sxt / stt
    for i in range(1, N + 1):
        x[i] = x0[i - 1] - (xb + slope * (i - tb))

    lam_max = 1
    lam_min = 1
    gmax_best = -1
    gmin_best = -1
    for k in range(1, max_scale + 1):
        gmx = 0
        gmn = 0
        for q in range(k + 1, N - k + 1):
            if x[q] > x[q - k] and x[q] > x[q + k]:
                gmx += 1
            if x[q] < x[q - k] and x[q] < x[q + k]:
                gmn += 1
        if gmx > gmax_best:
            gmax_best = gmx
            lam_max = k
        if gmn > gmin_best:
            gmin_best = gmn
            lam_min = k
    for q in range(1, N + 1):
        okp = lam_max >= first
        okt = lam_min >= first
        k = first
        while k <= lam_max and okp:
            okp = (q - k >= 1 and q + k <= N) and x[q] > x[q - k] and x[q] > x[q + k]
            k += 1
        k = first
        while k <= lam_min and okt:
            okt = (q - k >= 1 and q + k <= N) and x[q] < x[q - k] and x[q] < x[q + k]
            k += 1
        if okp:
            p, np_ = _push(p, np_, q)
        if okt:
            t, nt = _push(t, nt, q)
    return p, np_, t, nt


@njit(cache=True)
def _msptdfastv2(sig, n, fs):
    """msptdpcref_beat_detector with the msptdfastv2 options.
    Returns (peaks, n_peaks, onsets, n_onsets), 1-based, sorted, unique."""
    no = 6.0 * fs
    ws = np.empty(64, np.int64)
    we = np.empty(64, np.int64)
    nw = 0
    nw2 = 0
    if n <= no:
        ws, nw = _push(ws, nw, 1)
        we, nw2 = _push(we, nw2, n)
    else:
        off = int(_cround(no * (1 - 0.2)))
        s = 1.0
        while s <= n - no:
            ws, nw = _push(ws, nw, int(s))
            we, nw2 = _push(we, nw2, int(s + no))
            s += off
        if we[nw2 - 1] < n:
            ws, nw = _push(ws, nw, int(n - no))
            we, nw2 = _push(we, nw2, n)
    ds = 1
    rel_fs = fs
    if fs > 20:
        ds = int(math.floor(fs / 20))
        rel_fs = fs / ds
    if rel_fs < 10:
        tol_durn = 0.2
    elif rel_fs < 20:
        tol_durn = 0.1
    else:
        tol_durn = 0.05
    tol = int(math.ceil(fs * tol_durn))

    peaks = np.empty(256, np.int64)
    onsets = np.empty(256, np.int64)
    npk = 0
    non = 0
    p = np.empty(64, np.int64)
    t = np.empty(64, np.int64)
    rel = np.empty(n // ds + 2)
    for w in range(nw):
        w0 = ws[w] - 1
        W = we[w] - ws[w] + 1
        Nr = 0
        i = 0
        while i < W:
            rel[Nr] = sig[w0 + i]
            Nr += 1
            i += ds
        p, np_, t, nt = _msptd_scalogram(rel, Nr, rel_fs, p, t)
        for k in range(np_):
            c = p[k] * ds
            lo = c - tol
            hi = c + tol
            if lo < 1 or hi > W:
                lo = max(lo, 1)
                hi = min(hi, W)
            best = lo
            for i in range(lo + 1, hi + 1):
                if sig[w0 + i - 1] > sig[w0 + best - 1]:
                    best = i
            peaks, npk = _push(peaks, npk, best + ws[w] - 1)
        for k in range(nt):
            c = t[k] * ds
            lo = c - tol
            hi = c + tol
            if lo < 1 or hi > W:
                lo = max(lo, 1)
                hi = min(hi, W)
            best = lo
            for i in range(lo + 1, hi + 1):
                if sig[w0 + i - 1] < sig[w0 + best - 1]:
                    best = i
            onsets, non = _push(onsets, non, best + ws[w] - 1)
    npk = _unique_sorted(peaks, npk)
    non = _unique_sorted(onsets, non)
    return peaks, npk, onsets, non


# --------------------------------------------------------------------------
# 3. detect_ppg_beats.m post-processing
# --------------------------------------------------------------------------
@njit(cache=True)
def _remove_repeated(pk, npk, on, non):
    """remove_repeated_peaks_and_onsets (both sorted, unique)."""
    i = 0
    j = 0
    a = 0
    b = 0
    while i < npk or j < non:
        if j >= non or (i < npk and pk[i] < on[j]):
            pk[a] = pk[i]
            a += 1
            i += 1
        elif i >= npk or on[j] < pk[i]:
            on[b] = on[j]
            b += 1
            j += 1
        else:
            i += 1
            j += 1
    return a, b


@njit(cache=True)
def _ensure_extremum_between(sig, n, other, no, is_pk):
    """ensure_at_least_one_extremum_between_other_type_of_extremum."""
    P = np.zeros(n + 1, np.int64)
    for i in range(1, n + 1):
        e = 0
        if i > 1 and i < n:
            if is_pk:
                e = 1 if (sig[i - 1] < sig[i - 2] and sig[i - 1] < sig[i]) else 0
            else:
                e = 1 if (sig[i - 1] > sig[i - 2] and sig[i - 1] > sig[i]) else 0
        P[i] = P[i - 1] + e
    rm = np.zeros(no + 1, np.bool_)
    while True:
        rm[:] = False
        anyrm = False
        for k in range(no - 1):
            a = other[k]
            b = other[k + 1]
            cnt = P[b - 1] - P[a] if b - 1 >= a + 1 else 0
            if cnt == 0:
                va = sig[a - 1]
                vb = sig[b - 1]
                if is_pk:
                    e = 0 if va <= vb else 1
                else:
                    e = 0 if va >= vb else 1
                rm[k + e] = True
                anyrm = True
        if not anyrm:
            break
        m = 0
        for k in range(no):
            if not rm[k]:
                other[m] = other[k]
                m += 1
        no = m
    return no


@njit(cache=True)
def _insert_extremum_between(sig, extrema, ne, other, no, is_pk):
    """insert_extremum_between_other_type_of_extremum. Returns (extrema, ne, no)."""
    tot = no + ne
    if tot < 2:
        return extrema, ne, no
    els = np.empty(tot, np.int64)
    olog = np.zeros(tot, np.bool_)
    i = 0
    j = 0
    k = 0
    while i < no or j < ne:
        if j >= ne or (i < no and other[i] <= extrema[j]):
            els[k] = other[i]
            olog[k] = True
            i += 1
        else:
            els[k] = extrema[j]
            olog[k] = False
            j += 1
        k += 1
    for q in range(tot - 1):
        if not (olog[q] and olog[q + 1]):
            continue
        c1 = els[q]
        c2 = els[q + 1]
        ln = c2 - c1 + 1
        temp = 1
        a = sig[c1 - 1]
        b = sig[c2 - 1]
        delta = (b - a) / (ln - 1)
        best = 0.0
        for r in range(ln):
            line = b if r == ln - 1 else a + r * delta
            v = sig[c1 - 1 + r] - line
            if r == 0 or (v < best if is_pk else v > best):
                best = v
                temp = r + 1
        if temp == 1 or temp == ln:
            m = 0
            for z in range(no):
                if other[z] != c1:
                    other[m] = other[z]
                    m += 1
            no = m
        else:
            nv = c1 - 1 + temp
            pos = ne
            extrema, ne = _push(extrema, ne, nv)
            while pos > 0 and extrema[pos - 1] > nv:
                extrema[pos] = extrema[pos - 1]
                pos -= 1
            extrema[pos] = nv
    return extrema, ne, no


@njit(cache=True)
def _postprocess(sig, n, pk, npk, on, non):
    npk, non = _remove_repeated(pk, npk, on, non)
    npk = _ensure_extremum_between(sig, n, pk, npk, True)
    non = _ensure_extremum_between(sig, n, on, non, False)
    on, non, npk = _insert_extremum_between(sig, on, non, pk, npk, True)
    pk, npk, non = _insert_extremum_between(sig, pk, npk, on, non, False)
    # ensure_starts_with_onset_ends_with_peak
    while non > 0 and npk > 0 and on[0] > pk[0]:
        for z in range(npk - 1):
            pk[z] = pk[z + 1]
        npk -= 1
    while npk > 0 and non > 0 and pk[npk - 1] < on[non - 1]:
        non -= 1
    # ensure_same_no_peaks_onsets
    if npk == 0:
        non = 0
    if non == 0:
        npk = 0
    # calc_mid_amp_points
    nw = min(non, npk)
    mid = np.empty(max(nw, 1), np.int64)
    m = 0
    for w in range(nw):
        o = on[w]
        p = pk[w]
        if p < o:
            continue
        des = (sig[o - 1] + sig[p - 1]) / 2
        best = 0.0
        bi = o
        for i in range(o, p + 1):
            v = abs(sig[i - 1] - des)
            if i == o or v < best:
                best = v
                bi = i
        mid[m] = bi
        m += 1
    m = _unique_sorted(mid, m)
    return mid[:m].copy()


# --------------------------------------------------------------------------
# entry points (1-based output)
# --------------------------------------------------------------------------
@njit(cache=True)
def _msptd_nofilt(sig, fs):
    n = sig.shape[0]
    pk, npk, on, non = _msptdfastv2(sig, n, fs)
    return _postprocess(sig, n, pk, npk, on, non)


@njit(cache=True)
def _msptd_pb(ppg, fs, bh, bl):
    n = ppg.shape[0]
    y = _charlton_filter(ppg, n, fs, bh, bl)
    return _msptd_nofilt(y, fs)
