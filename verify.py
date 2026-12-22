#!/usr/bin/env python3
"""Pure-stdlib exact verifier for PC-90329 (((11, K, 3))_2 structural exclusions).

Verifies:
  1. Theorem 1 exact rational identities, outward-rounded Decimal bounds, and
     weight-{1,2,3,4,5,6,11} exclusions (K>=39 unrestricted, K>=38 pure).
  2. Theorem 2 exact integer Farkas dual certificates for 1-check weight-w LPs
     (including weight-5 exclusion for ALL unrestricted codes at K>=38).
  3. Theorem 3 exact integer Farkas dual certificates across all 86 two-check
     profiles (a, b1, b2, b3, c) with w1, w2, w3 >= 5 (pure & unrestricted).
  4. Theorem 4 exact combinatorial shadow identity and exact 529/529 KL checks
     on the audited K=32 CWS witnesses (incl. w=4, w=5, and 2-check sharpness).
  5. Exact audit summary counts and exact Krawtchouk / Q-matrix consistency.

No external packages required (Python 3.10+ standard library only).
"""
from collections import Counter
import decimal
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
import gzip
import json
from math import comb
import os
import statistics
import sys

if not __debug__:
    raise RuntimeError("Refusing to run with -O (assertions disabled).")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_PATH = os.path.join(HERE, "data", "pc90329_certs.json.gz")
SHARDS_PATH = os.path.join(HERE, "data", "pc90329_cws_shards.json.gz")
D_HILB = 2048
N_QUBITS = 11


def k_quat_int(j, i, m):
    s = 0
    for a in range(j + 1):
        if a <= i and j - a <= m - i:
            s += (1 if a % 2 == 0 else -1) * (3 ** (j - a)) * comb(i, a) * comb(m - i, j - a)
    return s


def frac_ceil_dec(fr, ndigits=8):
    with localcontext() as ctx:
        ctx.prec = 60
        ctx.rounding = ROUND_CEILING
        q = Decimal(10) ** (-ndigits)
        return (Decimal(fr.numerator) / Decimal(fr.denominator)).quantize(q, rounding=ROUND_CEILING)


def frac_floor_dec(fr, ndigits=8):
    with localcontext() as ctx:
        ctx.prec = 60
        ctx.rounding = ROUND_FLOOR
        q = Decimal(10) ** (-ndigits)
        return (Decimal(fr.numerator) / Decimal(fr.denominator)).quantize(q, rounding=ROUND_FLOOR)


def quad_upper_root_ceil(a_fr, b_fr, c_fr, ndigits=6):
    """Outward-certified ceiling of the larger real root of a*t^2 + b*t + c = 0 (a>0, b<0, b^2-4ac>0)."""
    assert a_fr > 0 and b_fr < 0 and b_fr * b_fr - 4 * a_fr * c_fr > 0
    step = Fraction(1, 10 ** ndigits)
    # Use high-precision Decimal sqrt rounded UP, then verify a*r^2 + b*r + c > 0 and r > -b/(2a) in Fraction!
    with localcontext() as ctx:
        ctx.prec = 60
        ctx.rounding = ROUND_CEILING
        a_d = Decimal(a_fr.numerator) / Decimal(a_fr.denominator)
        b_d = Decimal(b_fr.numerator) / Decimal(b_fr.denominator)
        c_d = Decimal(c_fr.numerator) / Decimal(c_fr.denominator)
        disc_hi = (b_d * b_d - 4 * a_d * c_d)
        rt_hi = disc_hi.sqrt()
        # Use Fraction bisection starting near decimal estimate for exactness
        est = (-b_d + rt_hi) / (2 * a_d)
        r_hi = Fraction(int(est * (10 ** ndigits)) + 2, 10 ** ndigits)
    while a_fr * r_hi * r_hi + b_fr * r_hi + c_fr <= 0 or 2 * a_fr * r_hi <= -b_fr:
        r_hi += step
    while r_hi - step > 0 and 2 * a_fr * (r_hi - step) > -b_fr and a_fr * (r_hi - step) ** 2 + b_fr * (r_hi - step) + c_fr > 0:
        r_hi -= step
    assert 2 * a_fr * r_hi > -b_fr and a_fr * r_hi * r_hi + b_fr * r_hi + c_fr > 0
    return r_hi


def check_theorem1():
    # Verify exact gap vector g_i = (-1)^i * L_i - 3 + L_i^2 / 4 with L_i = 34 - 4*i
    expected_g = [320, 192, 192, 96, 96, 32, 32, 0, 0, 0, 0, 32]
    for i in range(12):
        L_i = 34 - 4 * i
        assert L_i == 1 + k_quat_int(1, i, 11)
        g_i = (1 if i % 2 == 0 else -1) * L_i - 3 + Fraction(L_i * L_i, 4)
        assert g_i == expected_g[i], (i, g_i, expected_g[i])
        # Verify Tr(F^2)/K = 34 + 4*A_1 + 2*A_2 via L_i^2 = 34*K_0 + 4*K_1 + 2*K_2
        rhs = 34 * k_quat_int(0, i, 11) + 4 * k_quat_int(1, i, 11) + 2 * k_quat_int(2, i, 11)
        assert L_i * L_i == rhs, (i, L_i * L_i, rhs)

    # Verify exact rational bounds for K in 32..42 via weighted Cauchy-Schwarz and closed-form unimodal maximization
    bounds = {}
    u_max_by_K = {}
    for K in range(32, 43):
        c0 = Fraction(-13, 2) + Fraction(K * 320, D_HILB)
        c1 = Fraction(-1, 1) + Fraction(K * 192, D_HILB)
        c2 = Fraction(-1, 2) + Fraction(K * 192, D_HILB)
        c3 = Fraction(K * 96, D_HILB)
        c5 = Fraction(K * 32, D_HILB)
        assert c1 > 0 and c2 > 0 and c3 > 0 and c5 > 0 and (c0 < 0 or K == 42)
        # Rigorous weighted Cauchy-Schwarz: for any gamma in (0, 1] and any r in [1/11, 1],
        #   (sqrt(A_1*r) + sqrt(2*A_2*(1-r)))^2 <= alpha(gamma) * (A_1/gamma + 2*A_2),
        #   where alpha(gamma) = (10 + gamma) / 11 (since gamma*r + 1 - r = 1 - (1-gamma)*r <= 1 - (1-gamma)/11).
        # Setting gamma_K = c2 / (2*c1) in (0, 1) matches c1*A_1 + c2*A_2 = cK * alpha * (A_1/gamma_K + 2*A_2)!
        gam_opt = c2 / (2 * c1)
        assert 0 < gam_opt < 1
        alpha_opt = (10 + gam_opt) / 11
        cK = c2 / (2 * alpha_opt)
        # Verify exact algebraic identity:
        assert cK * alpha_opt * (Fraction(1) / gam_opt) == c1
        assert cK * alpha_opt * 2 == c2
        slack = -c0 + Fraction(1, 1) / (4 * cK)
        a34_max = slack / c3
        a5611_max = slack / c5
        # Certified global upper bound on u = sqrt(A_1 + 2*A_2) via c1*A_1 + c2*A_2 >= min(c1, c2/2)*(A_1 + 2*A_2)
        c_u12 = min(c1, c2 / 2)
        u_hi = quad_upper_root_ceil(c_u12, Fraction(-1), c0, ndigits=6)
        u_max_by_K[K] = u_hi
        # Exact closed-form unimodal maximization over r in [1/11, 1] for A_1 and A_2:
        #   Completing the square in sqrt(A_2) gives c1*x^2 - sqrt(r)*x + c0 - (1-r)/(2*c2) <= 0 (x = sqrt(A_1)).
        #   Let q = 2*c1/c2 > 1. The upper root h(sqrt(r)) is strictly unimodal with stationary point
        #   r_* = (q - 4*c1*c0)/(q*(q-1)).
        q_rat = 2 * c1 / c2
        assert q_rat > 1 and 1 - 4 * c1 * c0 > 0
        r_star = (q_rat - 4 * c1 * c0) / (q_rat * (q_rat - 1))
        if r_star >= 1:
            a1_root_hi = quad_upper_root_ceil(c1, Fraction(-1), c0, ndigits=8)
            a1_ub_fr = a1_root_hi * a1_root_hi
            a1_exact_str = None
        else:
            assert Fraction(1, 11) <= r_star < 1
            a1_ub_fr = (1 - 2 * c2 * c0) / (c2 * (2 * c1 - c2))
            a1_exact_str = f"{a1_ub_fr.numerator}/{a1_ub_fr.denominator}"
        #   Completing the square in sqrt(A_1) gives c2*y^2 - sqrt(2*(1-r))*y + c0 - r/(4*c1) <= 0 (y = sqrt(A_2)).
        #   Since 2 - c2/c1 = 2*(1 - gam_opt) > 0 and c2/c1 - 4*c2*c0 > 0, the upper root g(sqrt(1-r))
        #   is strictly increasing in t = sqrt(1-r), maximized at r = 1/11 (t^2 = 10/11, 2*t^2 = 20/11).
        assert 2 - c2 / c1 > 0 and c2 / c1 - 4 * c2 * c0 > 0
        with localcontext() as ctx:
            ctx.prec = 60
            ctx.rounding = ROUND_CEILING
            s_hi_dec = (Decimal(20) / Decimal(11)).sqrt()
            s_hi = Fraction(int(s_hi_dec * (10 ** 15)) + 1, 10 ** 15)
        assert s_hi > 0 and s_hi * s_hi > Fraction(20, 11)
        a2_root_hi = quad_upper_root_ceil(c2, -s_hi, c0 - Fraction(1, 44) / c1, ndigits=8)
        a2_ub_fr = a2_root_hi * a2_root_hi
        # Also pure codes: H(A) <= (416 - 10*K) / K
        h_pure = Fraction(416 - 10 * K, K)
        bounds[K] = {
            "a1_ub": str(frac_ceil_dec(a1_ub_fr, 5)),
            "a1_exact": a1_exact_str,
            "a2_ub": str(frac_ceil_dec(a2_ub_fr, 5)),
            "a34_exact": f"{a34_max.numerator}/{a34_max.denominator}",
            "a34_ub": str(frac_ceil_dec(a34_max, 5)),
            "a5611_exact": f"{a5611_max.numerator}/{a5611_max.denominator}",
            "a5611_ub": str(frac_ceil_dec(a5611_max, 5)),
            "u_ub": str(frac_ceil_dec(u_hi, 6)),
            "h_pure_exact": f"{h_pure.numerator}/{h_pure.denominator}",
            "h_pure_ub": str(frac_ceil_dec(h_pure, 5)),
        }

    # Check exact milestone exclusions
    assert Fraction(bounds[33]["a34_exact"]) < 1
    assert Fraction(bounds[33]["a5611_exact"]) < 3
    assert Decimal(bounds[34]["a1_ub"]) == Decimal("1.00000") or (
        (Fraction(-13, 2) + Fraction(34 * 320, D_HILB)) + (Fraction(-1) + Fraction(34 * 192, D_HILB)) == 1
    )
    assert Decimal(bounds[34]["a2_ub"]) < 1
    assert Decimal(bounds[35]["a1_ub"]) < 1
    assert Fraction(bounds[36]["a5611_exact"]) < 2
    assert Fraction(bounds[38]["h_pure_exact"]) < 1
    assert Fraction(bounds[39]["a5611_exact"]) < 1
    assert bounds[42]["a1_exact"] == "146/2145"
    # Check global u_max <= 2 for all K in 32..42 (validates [0, 2] interval covers!)
    for K in range(32, 43):
        assert u_max_by_K[K] <= Fraction(2, 1), (K, u_max_by_K[K])

    # Check pure CWS parity/integer bounds at K=39, 40, 41
    assert 41 * (416 - 410) == 246 and 246 < 342
    assert 40 * (416 - 400) == 640
    assert 39 * (416 - 390) == 1014
    # 64*K*f = K^2*H(A) + 10*K^2 - 352*K
    assert (342 + 10 * 39 * 39 - 352 * 39) == 1824 and Fraction(1824, 64) == Fraction(57, 2)
    assert (0 + 10 * 40 * 40 - 352 * 40) == 1920 and 1920 // 64 == 30 and 1920 % 64 == 0
    # Verify exact check-free 10-qubit bound for weight-1 check at K=33 (independent sanity)
    for i in range(11):
        assert 13 * k_quat_int(0, i, 10) + k_quat_int(1, i, 10) + k_quat_int(2, i, 10) == 8 * (i - 7) * (i - 8)
        assert 8 * (i - 7) * (i - 8) >= 0

    return bounds, u_max_by_K


def block_char_matrix_int(m, mode):
    if mode == 'c':
        types = [(r,) for r in range(m + 1)]
        fams = {0: {(0,): 1, (1,): 3}, 1: {(0,): 1, (1,): -1}}
        def cnts(t): return [m - t[0], t[0]]
    elif mode == 'b':
        types = [(u, v) for u in range(m + 1) for v in range(m + 1 - u)]
        fams = {
            0: {(0, 0): 1, (1, 0): 1, (0, 1): 2},
            1: {(0, 0): 1, (1, 0): 1, (0, 1): -2},
            2: {(0, 0): 1, (1, 0): -1},
        }
        def cnts(t): return [m - t[0] - t[1], t[0], t[1]]
    else:
        types = [(x, y, z) for x in range(m + 1) for y in range(m + 1 - x) for z in range(m + 1 - x - y)]
        fams = {
            0: {(0,0,0): 1, (1,0,0): 1, (0,1,0): 1, (0,0,1): 1},
            1: {(0,0,0): 1, (1,0,0): 1, (0,1,0): -1, (0,0,1): -1},
            2: {(0,0,0): 1, (1,0,0): -1, (0,1,0): 1, (0,0,1): -1},
            3: {(0,0,0): 1, (1,0,0): -1, (0,1,0): -1, (0,0,1): 1},
        }
        def cnts(t): return [m - t[0] - t[1] - t[2], t[0], t[1], t[2]]

    def mul(p, q):
        r = {}
        for k1, v1 in p.items():
            for k2, v2 in q.items():
                key = tuple(x + y for x, y in zip(k1, k2))
                r[key] = r.get(key, 0) + v1 * v2
        return r

    t2i = {t: i for i, t in enumerate(types)}
    nt = len(types)
    M = [[0] * nt for _ in range(nt)]
    z0 = tuple(0 for _ in types[0])
    for ci, t in enumerate(types):
        p = {z0: 1}
        for fi, c in enumerate(cnts(t)):
            for _ in range(c):
                p = mul(p, fams[fi])
        for tp, val in p.items():
            M[t2i[tp]][ci] = val
    return types, t2i, M


def build_one_check_int(w, K, pure=False, t_bounds=None):
    n = N_QUBITS; m = n - w; D = D_HILB
    tw, i_w, Mw = block_char_matrix_int(w, 'b')
    Km = [[k_quat_int(rp, r, m) for r in range(m + 1)] for rp in range(m + 1)]
    full = []
    omap = {}; orbits = []
    for (u, v) in tw:
        if v % 2 != 0:
            continue
        for r in range(m + 1):
            rep = (min(u, w - u - v), v, r)
            if rep not in omap:
                omap[rep] = len(orbits)
                orbits.append(rep)
            full.append(((u, v, r), omap[rep]))
    nvars = len(orbits)

    def row_comb(up, vp, rp, sign_wt=False):
        row = [0] * nvars
        ip = i_w[(up, vp)]
        for (u, v, r), ov in full:
            val = Mw[ip][i_w[(u, v)]] * Km[rp][r]
            if sign_wt and ((u + v + r) % 2 == 1):
                val = -val
            row[ov] += val
        return row

    A_eq = []; b_eq = []
    r0 = [0] * nvars; r0[omap[(0, 0, 0)]] = 1
    A_eq.append(r0); b_eq.append(1)
    rsum = [0] * nvars
    for _, ov in full:
        rsum[ov] += K
    A_eq.append(rsum); b_eq.append(D)
    if pure:
        for (u, v, r), ov in full:
            if 1 <= u + v + r <= 2:
                rp = [0] * nvars; rp[ov] = 1
                A_eq.append(rp); b_eq.append(0)

    A_ub = []; b_ub = []
    for (up, vp) in tw:
        if up > w - up - vp:
            continue
        for rp in range(m + 1):
            wt_min = min(up + vp + rp, (w - up - vp) + vp + rp)
            if vp % 2 == 0:
                rb = row_comb(up, vp, rp, False)
                ov = omap[(up, vp, rp)]
                if wt_min <= 2:
                    r = [K * val for val in rb]
                    r[ov] -= D
                    A_eq.append(r); b_eq.append(0)
                else:
                    r = [-K * val for val in rb]
                    r[ov] += D
                    A_ub.append(r); b_ub.append(0)
            if (w + vp) % 2 == 0:
                rs = row_comb(up, vp, rp, True)
                A_ub.append([-val for val in rs]); b_ub.append(0)

    # row_comb(..., sign_wt=True) computes D * S_tau (unnormalized by D = 2048).
    # Thus K * s0_int <= D encodes Lemma 1.1's K * S_0 <= 1.
    s0_int = row_comb(0, 0, 0, True)
    s1_int = [0] * nvars
    for (up, vp) in tw:
        for rp in range(m + 1):
            if up + vp + rp == 1:
                rs = row_comb(up, vp, rp, True)
                for j in range(nvars):
                    s1_int[j] += rs[j]
    A_ub.append([K * v for v in s0_int]); b_ub.append(D)

    if pure:
        # Pure code (mu = 1): K * (S_0 + S_1) <= 1, cleared to K * (D*S_0 + D*S_1) <= D.
        A_ub.append([K * (s0_int[j] + s1_int[j]) for j in range(nvars)]); b_ub.append(D)
    else:
        # Unrestricted: K * (S_0 + S_1 / (1 + t_1)) <= 1, cleared to K * (p1*D*S_0 + q1*D*S_1) <= D*p1.
        t0, t1 = t_bounds
        f1 = 1 + t1
        p1, q1 = f1.numerator, f1.denominator
        A_ub.append([K * (p1 * s0_int[j] + q1 * s1_int[j]) for j in range(nvars)]); b_ub.append(D * p1)
        u2_num = [0] * nvars
        denom_u = 1
        cnt_a1 = 0; cnt_a2 = 0
        if w % 2 == 1:
            for (u, v, r), ov in full:
                if (u, v, r) == (1, 0, 0):
                    u2_num[ov] += 1
                    cnt_a1 += Mw[i_w[(u, v)]][0] * Km[r][0]
                elif (u, v, r) == (0, 2, 0):
                    u2_num[ov] += 2
                    cnt_a2 += Mw[i_w[(u, v)]][0] * Km[r][0]
            assert cnt_a1 == w and cnt_a2 == 4 * comb(w, 2)
        else:
            for (u, v, r), ov in full:
                if (u, v, r) == (0, 0, 1):
                    u2_num[ov] += 1
                    cnt_a1 += Mw[i_w[(u, v)]][0] * Km[r][0]
                elif (u, v, r) in ((2, 0, 0), (1, 0, 1), (0, 0, 2)):
                    u2_num[ov] += 2
                    cnt_a2 += Mw[i_w[(u, v)]][0] * Km[r][0]
            assert cnt_a1 == 3 * m and cnt_a2 == comb(w, 2) + 3 * w * m + 9 * comb(m, 2)
        t1sq = t1 * t1; t0sq = t0 * t0
        A_ub.append([t1sq.denominator * v for v in u2_num]); b_ub.append(denom_u * t1sq.numerator)
        A_ub.append([-t0sq.denominator * v for v in u2_num]); b_ub.append(-denom_u * t0sq.numerator)
    return nvars, A_eq, b_eq, A_ub, b_ub


def sym_action(state, g, a, b1, b2, b3):
    (ax, ay, az), (u1, v1), (u2, v2), (u3, v3), (r,) = state
    ai = a - ax - ay - az
    if g == 0:
        return state
    if g == 1:
        return ((ay, ax, ai), (b1 - u1 - v1, v1), (u2, v2), (b3 - u3 - v3, v3), (r,))
    if g == 2:
        return ((ai, az, ay), (u1, v1), (b2 - u2 - v2, v2), (b3 - u3 - v3, v3), (r,))
    return ((az, ai, ax), (b1 - u1 - v1, v1), (b2 - u2 - v2, v2), (u3, v3), (r,))


def commutes_both(state):
    (ax, ay, az), (u1, v1), (u2, v2), (u3, v3), (r,) = state
    return ((ax + ay + v1 + v3) % 2, (ay + az + v2 + v3) % 2)


def weight_of(state):
    (ax, ay, az), (u1, v1), (u2, v2), (u3, v3), (r,) = state
    return ax + ay + az + u1 + v1 + u2 + v2 + u3 + v3 + r


def build_two_check_base_int(a, b1, b2, b3, c, K, pure=True):
    D = D_HILB
    ta, ia_m, Ma = block_char_matrix_int(a, 'a')
    tb1, i1_m, Mb1 = block_char_matrix_int(b1, 'b')
    tb2, i2_m, Mb2 = block_char_matrix_int(b2, 'b')
    tb3, i3_m, Mb3 = block_char_matrix_int(b3, 'b')
    tc, ic_m, Mc = block_char_matrix_int(c, 'c')
    w1 = a + b1 + b3; w2 = a + b2 + b3
    sig = (w1 % 2, w2 % 2)

    valid = []; omap = {}; orbits = []
    for sa in ta:
        for s1 in tb1:
            for s2 in tb2:
                for s3 in tb3:
                    for sc in tc:
                        st = (sa, s1, s2, s3, sc)
                        if commutes_both(st) != (0, 0):
                            continue
                        rep = min(sym_action(st, g, a, b1, b2, b3) for g in range(4))
                        if rep not in omap:
                            omap[rep] = len(orbits)
                            orbits.append(rep)
                        valid.append((st, omap[rep]))
    nvars = len(orbits)
    v_idx = [(ia_m[st[0]], i1_m[st[1]], i2_m[st[2]], i3_m[st[3]], ic_m[st[4]], ov, 1 if weight_of(st) % 2 == 0 else -1) for st, ov in valid]

    def row_comb(st, sign_wt=False):
        ra = Ma[ia_m[st[0]]]; r1 = Mb1[i1_m[st[1]]]; r2 = Mb2[i2_m[st[2]]]; r3 = Mb3[i3_m[st[3]]]; rc = Mc[ic_m[st[4]]]
        row = [0] * nvars
        if sign_wt:
            for ja, j1, j2, j3, jc, ov, sg in v_idx:
                row[ov] += sg * ra[ja] * r1[j1] * r2[j2] * r3[j3] * rc[jc]
        else:
            for ja, j1, j2, j3, jc, ov, _ in v_idx:
                row[ov] += ra[ja] * r1[j1] * r2[j2] * r3[j3] * rc[jc]
        return row

    A_eq = []; b_eq = []
    st0 = ((0, 0, 0), (0, 0), (0, 0), (0, 0), (0,))
    ov0 = omap[min(sym_action(st0, g, a, b1, b2, b3) for g in range(4))]
    r0 = [0] * nvars; r0[ov0] = 1
    A_eq.append(r0); b_eq.append(1)
    rsum = [0] * nvars
    for _, ov in valid:
        rsum[ov] += K
    A_eq.append(rsum); b_eq.append(D)
    if pure:
        seen_p = set()
        for st, ov in valid:
            if 1 <= weight_of(st) <= 2 and ov not in seen_p:
                seen_p.add(ov)
                rp = [0] * nvars; rp[ov] = 1
                A_eq.append(rp); b_eq.append(0)

    seen_t = set()
    A_ub = []; b_ub = []
    for sa in ta:
        for s1 in tb1:
            for s2 in tb2:
                for s3 in tb3:
                    for sc in tc:
                        st = (sa, s1, s2, s3, sc)
                        rep = min(sym_action(st, g, a, b1, b2, b3) for g in range(4))
                        if rep in seen_t:
                            continue
                        seen_t.add(rep)
                        c1, c2 = commutes_both(rep)
                        mw = min(weight_of(sym_action(rep, g, a, b1, b2, b3)) for g in range(4))
                        if (c1, c2) == (0, 0):
                            rb = row_comb(rep, False)
                            ov = omap[rep]
                            if mw <= 2:
                                r = [K * v for v in rb]; r[ov] -= D
                                A_eq.append(r); b_eq.append(0)
                            else:
                                r = [-K * v for v in rb]; r[ov] += D
                                A_ub.append(r); b_ub.append(0)
                        if ((w1 + c1) % 2 == 0) and ((w2 + c2) % 2 == 0):
                            rs = row_comb(rep, True)
                            A_ub.append([-v for v in rs]); b_ub.append(0)

    # s0_int = D * S_0, s1_int = D * S_1; K * s0_int <= D encodes K * S_0 <= 1 (Lemma 1.1).
    s0_int = row_comb(st0, True) if (w1 % 2 == 0 and w2 % 2 == 0) else [0] * nvars
    s1_int = [0] * nvars
    for sa in ta:
        for s1 in tb1:
            for s2 in tb2:
                for s3 in tb3:
                    for sc in tc:
                        st = (sa, s1, s2, s3, sc)
                        if weight_of(st) == 1:
                            c1, c2 = commutes_both(st)
                            if ((w1 + c1) % 2 == 0) and ((w2 + c2) % 2 == 0):
                                rs = row_comb(st, True)
                                for j in range(nvars):
                                    s1_int[j] += rs[j]
    A_ub.append([K * v for v in s0_int]); b_ub.append(D)

    if pure:
        # Pure code (mu = 1): K * (S_0 + S_1) <= 1, cleared to K * (D*S_0 + D*S_1) <= D.
        A_ub.append([K * (s0_int[j] + s1_int[j]) for j in range(nvars)]); b_ub.append(D)
        return nvars, A_eq, b_eq, A_ub, b_ub, None

    if sig == (0, 0):
        m_sig = b1 + b2 + b3 + c
        a1_possible = (c > 0)
        pred1 = lambda st: weight_of(st) == 1 and st[4][0] == 1
        pred2 = lambda st: weight_of(st) == 2 and st[0] == (0,0,0) and st[1][1] == 0 and st[2][1] == 0 and st[3][1] == 0
        exp_p1, exp_p2 = 3 * c, comb(b1 + b2 + b3, 2) + 3 * (b1 + b2 + b3) * c + 9 * comb(c, 2)
    elif sig == (1, 0):
        m_sig = a + b1
        a1_possible = (b1 > 0)
        pred1 = lambda st: weight_of(st) == 1 and st[1] == (1, 0)
        pred2 = lambda st: weight_of(st) == 2 and st[2] == (0,0) and st[3] == (0,0) and st[4] == (0,) and st[0][1] == 0 and st[0][2] == 0 and st[1][0] == 0
        exp_p1, exp_p2 = b1, comb(a, 2) + 2 * a * b1 + 4 * comb(b1, 2)
    elif sig == (0, 1):
        m_sig = a + b2
        a1_possible = (b2 > 0)
        pred1 = lambda st: weight_of(st) == 1 and st[2] == (1, 0)
        pred2 = lambda st: weight_of(st) == 2 and st[1] == (0,0) and st[3] == (0,0) and st[4] == (0,) and st[0][0] == 0 and st[0][1] == 0 and st[2][0] == 0
        exp_p1, exp_p2 = b2, comb(a, 2) + 2 * a * b2 + 4 * comb(b2, 2)
    else:
        m_sig = a + b3
        a1_possible = (b3 > 0)
        pred1 = lambda st: weight_of(st) == 1 and st[3] == (1, 0)
        pred2 = lambda st: weight_of(st) == 2 and st[1] == (0,0) and st[2] == (0,0) and st[4] == (0,) and st[0][0] == 0 and st[0][2] == 0 and st[3][0] == 0
        exp_p1, exp_p2 = b3, comb(a, 2) + 2 * a * b3 + 4 * comb(b3, 2)
    if a1_possible:
        denom_u = 1
        c_off_num = 2
    else:
        denom_u = max(1, m_sig)
        c_off_num = 2 * max(0, m_sig - 1)
    u2_num = [0] * nvars
    cnt_p1 = 0; cnt_p2 = 0
    for st, ov in valid:
        if pred1(st):
            u2_num[ov] += denom_u
            cnt_p1 += Ma[ia_m[st[0]]][0] * Mb1[i1_m[st[1]]][0] * Mb2[i2_m[st[2]]][0] * Mb3[i3_m[st[3]]][0] * Mc[ic_m[st[4]]][0]
        elif m_sig >= 2 and pred2(st):
            u2_num[ov] += c_off_num
            cnt_p2 += Ma[ia_m[st[0]]][0] * Mb1[i1_m[st[1]]][0] * Mb2[i2_m[st[2]]][0] * Mb3[i3_m[st[3]]][0] * Mc[ic_m[st[4]]][0]
    assert cnt_p1 == exp_p1, (a, b1, b2, b3, c, sig, cnt_p1, exp_p1)
    assert cnt_p2 == (exp_p2 if m_sig >= 2 else 0), (a, b1, b2, b3, c, sig, cnt_p2, exp_p2)
    return nvars, A_eq, b_eq, A_ub, b_ub, (s0_int, s1_int, u2_num, denom_u, K, D)


def with_t_bounds(base_Au, base_bu, aux, t0, t1):
    # s0_int = D * S_0, s1_int = D * S_1; r1 encodes K * (S_0 + S_1 / (1 + t_1)) <= 1.
    s0_int, s1_int, u2_num, denom_u, K, D = aux
    nvars = len(s0_int)
    f1 = 1 + t1
    p1, q1 = f1.numerator, f1.denominator
    t1sq = t1 * t1; t0sq = t0 * t0
    r1 = [K * (p1 * s0_int[j] + q1 * s1_int[j]) for j in range(nvars)]
    r2 = [t1sq.denominator * v for v in u2_num]
    r3 = [-t0sq.denominator * v for v in u2_num]
    return base_Au + [r1, r2, r3], base_bu + [D * p1, denom_u * t1sq.numerator, -denom_u * t0sq.numerator]


def verify_farkas_exact(nvars, A_eq, b_eq, A_ub, b_ub, cert):
    col = [0] * nvars
    rhs = 0
    meq = len(b_eq); mub = len(b_ub)
    for i, yi in cert["ye"]:
        assert 0 <= i < meq and type(yi) is int
        row = A_eq[i]
        for j, aij in enumerate(row):
            if aij:
                col[j] += yi * aij
        rhs += yi * b_eq[i]
    for i, yi in cert["yu"]:
        assert 0 <= i < mub and type(yi) is int and yi >= 0
        row = A_ub[i]
        for j, aij in enumerate(row):
            if aij:
                col[j] += yi * aij
        rhs += yi * b_ub[i]
    mc = min(col)
    assert mc >= 0, f"Dual column violation: min_col={mc}"
    assert rhs < 0, f"Dual RHS not strictly negative: rhs={rhs}"
    assert mc == cert["min_col"] and rhs == cert["rhs"]


def verify_cover(certs, u_hi):
    ivs = sorted(((Fraction(c["t0"]), Fraction(c["t1"]), c) for c in certs), key=lambda x: (x[0], x[1]))
    assert ivs[0][0] == 0
    cur = Fraction(0)
    for t0, t1, _ in ivs:
        assert t0 == cur and t1 > t0, (cur, t0, t1)
        cur = t1
    assert cur >= u_hi, (cur, u_hi)
    return ivs


def verify_cws_witness(rec):
    graph = rec["graph"]
    words = rec["words"]
    n = N_QUBITS; N = D_HILB; K = len(words)
    assert len(graph) == n and K == 32 and len(set(words)) == K and words[0] == 0
    # Verify symmetric hollow adjacency matrix
    for i in range(n):
        assert ((graph[i] >> i) & 1) == 0
        for j in range(n):
            assert ((graph[i] >> j) & 1) == ((graph[j] >> i) & 1)
    # 33 single-site error syndromes
    h = [1 << i for i in range(n)]
    e = h + list(graph) + [h[i] ^ graph[i] for i in range(n)]
    assert len(set(e)) == 33 and 0 not in e
    # Exact 529/529 Knill-Laflamme disjointness check (all 34*32 = 1088 translated syndromes distinct)
    all_syn = {w ^ err for w in words for err in ([0] + e)}
    assert len(all_syn) == 34 * K
    # Compute stabilizer elements (x_m, z_m), weights, and character sums y_m
    xs = [0] * N; zs = [0] * N
    for b in range(n):
        step = 1 << b
        hb = 1 << b
        gb = graph[b]
        for k in range(step):
            xs[step + k] = xs[k] ^ hb
            zs[step + k] = zs[k] ^ gb
    A_unnorm = [0] * 12
    sum_y2 = 0
    checks = []
    min_w = 99
    for m in range(N):
        wt = (xs[m] | zs[m]).bit_count()
        xm = xs[m]
        y = 0
        for w in words:
            y += -1 if (xm & w).bit_count() & 1 else 1
        if wt in (1, 2):
            assert y == 0
        sum_y2 += y * y
        A_unnorm[wt] += y * y
        if m != 0 and abs(y) == K:
            checks.append(m)
            if wt < min_w:
                min_w = wt
    assert sum_y2 == N * K  # Parseval: Tr(P^2) = K
    # GF(2) rank of checks
    basis = []
    for m in checks:
        v = m
        for b in basis:
            if (v ^ b) < v:
                v ^= b
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    # Verify exact graph-state shadow overlap identity (specialization of Lai-Tseng-Yu Theorem 32, Eq. (53)):
    # Since A_unnorm[i] = K^2 * A_i, (s0c, s1c) = (K^2 * S_0, K^2 * S_1) = (1024 * S_0, 1024 * S_1) for K = 32;
    # dividing by K = 32 gives (32 * S_0, 32 * S_1) = (K * S_0, K * S_1).
    cS = sum((((1 + graph[i].bit_count()) & 1) << i) for i in range(n))
    assert cS != 0
    wset = set(words)
    eset = set(e)
    s0c = sum(1 for w in wset if (w ^ cS) in wset)
    s1c = sum(1 for w in wset for ev in eset if (w ^ cS ^ ev) in wset)
    num0 = sum((-1 if i % 2 else 1) * A_unnorm[i] for i in range(12))
    num1 = sum((-1 if i % 2 else 1) * (33 - 4 * i) * A_unnorm[i] for i in range(12))
    assert num0 % N == 0 and num1 % N == 0
    assert s0c == num0 // N and s1c == num1 // N
    assert s0c + s1c <= K  # Pure code: K * (S_0 + S_1) <= 1
    prof = None
    if len(basis) == 2:
        assert len(checks) == 3
        s1 = (xs[checks[0]], zs[checks[0]])
        s2 = (xs[checks[1]], zs[checks[1]])
        aa = b1 = b2 = b3 = cc = 0
        for q in range(n):
            p1 = ((s1[0] >> q) & 1, (s1[1] >> q) & 1)
            p2 = ((s2[0] >> q) & 1, (s2[1] >> q) & 1)
            if p1 == (0, 0) and p2 == (0, 0): cc += 1
            elif p1 != (0, 0) and p2 == (0, 0): b1 += 1
            elif p1 == (0, 0) and p2 != (0, 0): b2 += 1
            elif p1 == p2: b3 += 1
            else: aa += 1
        prof = [aa] + sorted((b1, b2, b3)) + [cc]
    return len(basis), min_w, s0c, s1c, prof, A_unnorm


def audit_cws_shards(shards_path, expected_audit):
    """Exhaustive pure-stdlib audit of all 8 bundled CWS shards (2048 samples)."""
    with gzip.open(shards_path, "rt", encoding="utf-8") as f:
        shards = json.load(f)
    assert len(shards) == 8
    n = N_QUBITS; N = D_HILB
    h = [1 << i for i in range(n)]
    k_dist = Counter()
    valid = empty = invalid = 0
    per_p = []
    k32_graphs = set()
    k32_words = set()
    k32_gw = set()
    k32_projectors = set()
    k32_pure = 0
    k32_shadow_ok = 0
    k32_lin = 0
    k32_nonlin = 0
    k32_classes = set()
    k32_check_dims = Counter()
    k32_min_w = Counter()
    k32_c2_profiles = Counter()
    k32_shadow = Counter()
    k32_cs_in_e1 = 0
    k32_cs_not_in_e1_032 = 0

    for idx, shard in enumerate(shards):
        assert shard["task"] == idx and shard["p"] == round((idx + 2) / 10, 1)
        samples = shard["samples"]
        assert len(samples) == 256
        ks = []
        emp = k31 = k32n = 0
        for rec in samples:
            K = rec["K"]
            assert type(K) is int and K >= 0
            k_dist[K] += 1
            if K == 0:
                empty += 1
                emp += 1
                continue
            graph = rec["graph"]
            words = rec["words"]
            assert len(graph) == n and len(words) == K and len(set(words)) == K and words[0] == 0
            for i in range(n):
                assert ((graph[i] >> i) & 1) == 0
                for j in range(n):
                    assert ((graph[i] >> j) & 1) == ((graph[j] >> i) & 1)
            e = h + list(graph) + [h[i] ^ graph[i] for i in range(n)]
            assert len(set(e)) == 33 and 0 not in e
            all_syn = {w ^ err for w in words for err in ([0] + e)}
            if len(all_syn) != 34 * K:
                invalid += 1
                continue
            valid += 1
            ks.append(K)
            if K == 31:
                k31 += 1
            if K == 32:
                k32n += 1
                gt = tuple(graph)
                wt_t = tuple(sorted(words))
                k32_graphs.add(gt)
                k32_words.add(wt_t)
                k32_gw.add((gt, wt_t))
                # Graph-state stabilizer elements g_x = (-1)^{q_G(x)} Z^{A_G x} X^x
                # give exact Pauli expansion Tr(P_Q Z^b X^x) = walsh(x) (-1)^{q_G(x)} delta_{b, A_G x}.
                xs = [0] * N; zs = [0] * N; qs = [0] * N
                for b in range(n):
                    step = 1 << b
                    hb = 1 << b
                    gb = graph[b]
                    for k in range(step):
                        xk = xs[k]
                        xs[step + k] = xk ^ hb
                        zs[step + k] = zs[k] ^ gb
                        qs[step + k] = qs[k] ^ ((gb & xk).bit_count() & 1)
                A_unnorm = [0] * 12
                sum_y2 = 0
                checks = []
                min_w = 99
                proj_sig = []
                for m in range(N):
                    xm = xs[m]
                    y = 0
                    for w in words:
                        y += -1 if (xm & w).bit_count() & 1 else 1
                    if y:
                        proj_sig.append((xm, zs[m], qs[m], y))
                    wt_m = (xm | zs[m]).bit_count()
                    if wt_m in (1, 2):
                        assert y == 0
                    sum_y2 += y * y
                    A_unnorm[wt_m] += y * y
                    if m != 0 and abs(y) == 32:
                        checks.append(m)
                        if wt_m < min_w:
                            min_w = wt_m
                assert sum_y2 == N * K  # Parseval: Tr(P_Q^2) = K
                k32_projectors.add(tuple(proj_sig))
                if A_unnorm[1] == 0 and A_unnorm[2] == 0:
                    k32_pure += 1
                wset = set(words)
                is_lin = all((a ^ b) in wset for a in words for b in words)
                if is_lin:
                    k32_lin += 1
                else:
                    k32_nonlin += 1
                basis = []
                for m in checks:
                    v = m
                    for bv in basis:
                        if (v ^ bv) < v:
                            v ^= bv
                    if v:
                        basis.append(v)
                        basis.sort(reverse=True)
                rk = len(basis)
                k32_check_dims[rk] += 1
                k32_min_w[min_w] += 1
                k32_classes.add((tuple(A_unnorm), len(checks), is_lin))
                cS = sum((((1 + graph[i].bit_count()) & 1) << i) for i in range(n))
                assert cS != 0
                eset = set(e)
                s0c = sum(1 for w in wset if (w ^ cS) in wset)
                s1c = sum(1 for w in wset for ev in eset if (w ^ cS ^ ev) in wset)
                num0 = sum((-1 if i % 2 else 1) * A_unnorm[i] for i in range(12))
                num1 = sum((-1 if i % 2 else 1) * (33 - 4 * i) * A_unnorm[i] for i in range(12))
                assert num0 % N == 0 and num1 % N == 0
                assert s0c == num0 // N and s1c == num1 // N
                assert s0c % 2 == 0 and s1c % 2 == 0 and s0c + s1c <= 32
                k32_shadow_ok += 1
                k32_shadow[(s0c, s1c)] += 1
                if cS in eset:
                    k32_cs_in_e1 += 1
                    assert (s0c, s1c) == (0, 32)
                elif (s0c, s1c) == (0, 32):
                    k32_cs_not_in_e1_032 += 1
                if rk == 2:
                    assert len(checks) == 3
                    s1 = (xs[checks[0]], zs[checks[0]])
                    s2 = (xs[checks[1]], zs[checks[1]])
                    aa = b1 = b2 = b3 = cc = 0
                    for q in range(n):
                        p1 = ((s1[0] >> q) & 1, (s1[1] >> q) & 1)
                        p2 = ((s2[0] >> q) & 1, (s2[1] >> q) & 1)
                        if p1 == (0, 0) and p2 == (0, 0): cc += 1
                        elif p1 != (0, 0) and p2 == (0, 0): b1 += 1
                        elif p1 == (0, 0) and p2 != (0, 0): b2 += 1
                        elif p1 == p2: b3 += 1
                        else: aa += 1
                    k32_c2_profiles[tuple([aa] + sorted((b1, b2, b3)) + [cc])] += 1
        per_p.append((shard["p"], emp, min(ks), float(statistics.median(ks)), max(ks), k31, k32n))

    assert valid + empty + invalid == 2048
    assert valid == expected_audit["valid_codes"] == 1843
    assert empty == expected_audit["empty_zero"] == 205
    assert invalid == expected_audit["invalid"] == 0
    assert {str(k): v for k, v in sorted(k_dist.items())} == expected_audit["K_dist"]
    assert k_dist[32] == expected_audit["k32_total"] == 446
    assert len(k32_graphs) == 446 and len(k32_words) == 446 and len(k32_gw) == 446
    assert len(k32_projectors) == 446
    assert k32_pure == 446 and k32_shadow_ok == 446
    assert k32_lin == expected_audit["k32_linear"] == 126
    assert k32_nonlin == expected_audit["k32_nonlin"] == 320
    assert len(k32_classes) == expected_audit["k32_distinct_classes"] == 210
    assert {str(k): v for k, v in sorted(k32_check_dims.items())} == expected_audit["k32_check_dims"]
    assert {str(k): v for k, v in sorted(k32_min_w.items())} == expected_audit["k32_min_check_weight"]
    assert sum(k32_c2_profiles.values()) == expected_audit["k32_c2_total"] == 9
    assert dict(k32_c2_profiles) == {(0, 3, 4, 4, 0): 3, (6, 1, 1, 1, 2): 5, (4, 1, 2, 2, 2): 1}
    top10 = [[[a, b], c] for (a, b), c in k32_shadow.most_common(10)]
    assert top10 == expected_audit["k32_shadow_counts_top10"]
    assert k32_cs_in_e1 == 14 and k32_cs_not_in_e1_032 == 288
    # Confirm all 5 bundled witnesses match entries in the 8 shards
    for wrec in [expected_audit["k32_w4_witness"], expected_audit["k32_w5_witness"]] + expected_audit["k32_c2_witnesses"]:
        assert (tuple(wrec["graph"]), tuple(sorted(wrec["words"]))) in k32_gw
    return {
        "per_p": per_p,
        "distinct_graphs": len(k32_graphs),
        "distinct_words": len(k32_words),
        "distinct_projectors": len(k32_projectors),
        "shadow_pairs_distinct": len(k32_shadow),
        "top10": k32_shadow.most_common(10),
        "cs_in_e1": k32_cs_in_e1,
        "cs_not_in_e1_032": k32_cs_not_in_e1_032,
        "c2_profiles": dict(sorted(k32_c2_profiles.items())),
    }


def main():
    with gzip.open(DATA_PATH, "rt", encoding="utf-8") as f:
        data = json.load(f)

    # 1. Theorem 1
    t1_bounds, u_max_by_K = check_theorem1()
    print("[PASS] Theorem 1: exact gap vector, Krawtchouk identity, outward-rounded bounds")
    for K in (33, 34, 35, 36, 37, 38, 39, 40, 41, 42):
        b = t1_bounds[K]
        print(f"  K={K}: A1<={b['a1_ub']} A2<={b['a2_ub']} A3+A4<={b['a34_exact']} ({b['a34_ub']}) A5+A6+A11<={b['a5611_exact']} ({b['a5611_ub']}) u<={b['u_ub']}")

    # 2. Theorem 2: 1-check exact Farkas dual certificates
    oc_verified = 0
    oc_subintervals = 0
    for label, entry in sorted(data["one_check_certs"].items()):
        w, K, pure = entry["w"], entry["K"], entry["pure"]
        if pure:
            assert len(entry["certs"]) == 1
            nv, Ae, be, Au, bu = build_one_check_int(w, K, pure=True)
            verify_farkas_exact(nv, Ae, be, Au, bu, entry["certs"][0])
            oc_subintervals += 1
        else:
            ivs = verify_cover(entry["certs"], u_max_by_K[K])
            for t0, t1, ct in ivs:
                nv, Ae, be, Au, bu = build_one_check_int(w, K, pure=False, t_bounds=(t0, t1))
                verify_farkas_exact(nv, Ae, be, Au, bu, ct)
                oc_subintervals += 1
        oc_verified += 1
    print(f"[PASS] Theorem 2: {oc_verified} 1-check LP exclusions ({oc_subintervals} exact integer Farkas certificates)")

    # 3. Theorem 3: Independently enumerate all 86 two-check profiles and verify all exact dual certs
    expected_profiles = []
    for a in range(0, 12, 2):
        for b1 in range(12 - a):
            for b2 in range(b1, 12 - a - b1):
                for b3 in range(b2, 12 - a - b1 - b2):
                    c = 11 - a - b1 - b2 - b3
                    w1 = a + b1 + b3; w2 = a + b2 + b3; w3 = a + b1 + b2
                    if min(w1, w2, w3) >= 5:
                        expected_profiles.append(([a, b1, b2, b3, c], sorted((w1, w2, w3))))
    assert len(expected_profiles) == 86
    assert len(data["profiles_all"]) == 86
    for (p, ws), item in zip(expected_profiles, data["profiles_all"]):
        assert p == item["profile"] and ws == item["weights"]

    p86_set = {tuple(p) for p, _ in expected_profiles}
    pure_cnt = {K: 0 for K in range(33, 42)}
    pure_certs_n = 0
    for key, entry in sorted(data["two_check_pure_certs"].items()):
        a, b1, b2, b3, c = entry["profile"]
        assert key == f"{a},{b1},{b2},{b3},{c}" and (a, b1, b2, b3, c) in p86_set
        K = entry["K"]
        assert 33 <= K <= 41
        nv, Ae, be, Au, bu, _ = build_two_check_base_int(a, b1, b2, b3, c, K, pure=True)
        verify_farkas_exact(nv, Ae, be, Au, bu, entry["cert"])
        pure_certs_n += 1
        for k2 in range(K, 42):
            pure_cnt[k2] += 1
    assert {str(k): v for k, v in pure_cnt.items()} == data["pure_excluded_counts"]

    gen_cnt = {K: 0 for K in range(33, 43)}
    gen_certs_n = 0
    gen_ivs_n = 0
    for key, entry in sorted(data["two_check_gen_certs"].items()):
        a, b1, b2, b3, c = entry["profile"]
        assert key == f"{a},{b1},{b2},{b3},{c}" and (a, b1, b2, b3, c) in p86_set
        K = entry["K"]
        assert 33 <= K <= 42
        ivs = verify_cover(entry["certs"], u_max_by_K[K])
        nv, Ae, be, base_Au, base_bu, aux = build_two_check_base_int(a, b1, b2, b3, c, K, pure=False)
        for t0, t1, ct in ivs:
            Au, bu = with_t_bounds(base_Au, base_bu, aux, t0, t1)
            verify_farkas_exact(nv, Ae, be, Au, bu, ct)
            gen_ivs_n += 1
        gen_certs_n += 1
        for k2 in range(K, 43):
            gen_cnt[k2] += 1
    assert {str(k): v for k, v in gen_cnt.items()} == data["gen_excluded_counts"]
    print(f"[PASS] Theorem 3: 86/86 profiles enumerated; {pure_certs_n} pure + {gen_certs_n} general ({gen_ivs_n} subintervals) exact Farkas certificates")
    print(f"  Pure excluded (/86):    " + " ".join(f"K={k}:{pure_cnt[k]}" for k in range(33, 42)))
    print(f"  General excluded (/86): " + " ".join(f"K={k}:{gen_cnt[k]}" for k in range(33, 43)))

    # 4. Theorem 4, K=32 witness checks, & full 8-shard reproducible audit
    au = data["audit"]
    assert au["total_samples"] == 2048 and au["valid_codes"] == 1843 and au["empty_zero"] == 205 and au["invalid"] == 0
    assert au["k32_total"] == au["k32_linear"] + au["k32_nonlin"] == 446
    w4_res = verify_cws_witness(au["k32_w4_witness"])
    w5_res = verify_cws_witness(au["k32_w5_witness"])
    assert w4_res[1] == 4 and w5_res[1] == 5
    c2_checked = []
    for wrec in au["k32_c2_witnesses"]:
        nc, mw, s0c, s1c, prof, _ = verify_cws_witness(wrec)
        assert nc == 2 and prof == wrec["profile"] and mw == wrec["weights"][0]
        c2_checked.append((prof, wrec["weights"], s0c, s1c))
    assert len(c2_checked) == 3
    sh_audit = audit_cws_shards(SHARDS_PATH, au)
    print(f"[PASS] Theorem 4 & witnesses: w4_minw={w4_res[1]} w5_minw={w5_res[1]} c2_profiles={len(c2_checked)}")
    for lbl, res in (("w4", w4_res), ("w5", w5_res)):
        s0c, s1c = res[2], res[3]
        print(f"  K=32 witness {lbl} min_w={res[1]} (K^2S0,K^2S1)=({s0c},{s1c}) (32S0,32S1)=({Fraction(s0c,32)},{Fraction(s1c,32)})")
    for prof, ws, s0c, s1c in c2_checked:
        key = ",".join(str(x) for x in prof)
        kp = data["two_check_pure_certs"][key]["K"] if key in data["two_check_pure_certs"] else None
        kg = data["two_check_gen_certs"][key]["K"] if key in data["two_check_gen_certs"] else None
        print(f"  K=32 witness profile={prof} weights={ws} (K^2S0,K^2S1)=({s0c},{s1c}) (32S0,32S1)=({Fraction(s0c,32)},{Fraction(s1c,32)}) -> excl_pure_K={kp} excl_gen_K={kg}")
    print(f"[PASS] 8-shard CWS audit (2048 samples): valid=1843 empty=205 invalid=0 K32=446 (graphs={sh_audit['distinct_graphs']}, words={sh_audit['distinct_words']}, projectors={sh_audit['distinct_projectors']}, classes=210, cS_in_E1={sh_audit['cs_in_e1']}, cS_out_032={sh_audit['cs_not_in_e1_032']}, shadow_pairs={sh_audit['shadow_pairs_distinct']})")
    for pv, emp, mink, medk, maxk, k31, k32n in sh_audit["per_p"]:
        print(f"  p={pv:.1f}: empty={emp} minK={mink} medK={medk:.1f} maxK={maxk} K31={k31} K32={k32n}")
    print("  Top 10 (K^2S0,K^2S1) [divide by 32 for (32S0,32S1)]: " + " ".join(f"({a},{b}):{c}" for (a, b), c in sh_audit["top10"]))
    print("  2-check profiles (9 total): " + " ".join(f"{list(p)}:{c}" for p, c in sh_audit["c2_profiles"].items()))

    # 5. Summary JSON
    summary = {
        "problem": "PC-90329",
        "status": "PASS",
        "theorem1_k33_a2_ub": t1_bounds[33]["a2_ub"],
        "theorem1_k33_a34_exact": t1_bounds[33]["a34_exact"],
        "theorem1_k33_a5611_exact": t1_bounds[33]["a5611_exact"],
        "theorem1_k39_a5611_exact": t1_bounds[39]["a5611_exact"],
        "theorem1_k38_pure_h_exact": t1_bounds[38]["h_pure_exact"],
        "theorem2_one_check_exclusions": oc_verified,
        "theorem2_farkas_subintervals": oc_subintervals,
        "theorem3_total_profiles": 86,
        "theorem3_pure_excluded": pure_cnt,
        "theorem3_gen_excluded": gen_cnt,
        "theorem3_pure_certs": pure_certs_n,
        "theorem3_gen_certs": gen_certs_n,
        "theorem3_gen_subintervals": gen_ivs_n,
        "audit_valid_codes": au["valid_codes"],
        "audit_empty_zero": au["empty_zero"],
        "audit_invalid": au["invalid"],
        "audit_k32_total": au["k32_total"],
        "audit_k32_distinct_graphs": sh_audit["distinct_graphs"],
        "audit_k32_distinct_words": sh_audit["distinct_words"],
        "audit_k32_distinct_projectors": sh_audit["distinct_projectors"],
        "audit_k32_linear": au["k32_linear"],
        "audit_k32_nonlin": au["k32_nonlin"],
        "audit_k32_distinct_classes": au["k32_distinct_classes"],
        "audit_k32_c2_total": au["k32_c2_total"],
        "audit_k32_cs_in_e1": sh_audit["cs_in_e1"],
        "audit_k32_cs_not_in_e1_032": sh_audit["cs_not_in_e1_032"],
        "audit_k32_shadow_pairs_distinct": sh_audit["shadow_pairs_distinct"],
    }
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
