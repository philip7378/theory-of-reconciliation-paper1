#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""t10b_lib.py -- Task 10b shared library (v2, Q(sqrt2)-exact VBS).

The VBS kernel K_ell = ker M_ell has an exact representation in the ring
Q(sqrt2): the triplet site map 2*V9 = V0 + V1*sqrt2 and the doubled singlet
2*sing = 0 + [0,1,-1,0]*sqrt2 have INTEGER components, and the resulting
two-component basis W~ = W0 + W1*sqrt2 equals 2^(2*ell-1) * W_true -- a PURE
SCALAR multiple of the true (irrational) VBS basis.  Hence the kernel
property holds EXACTLY as the pair of integer equations  M W0 = 0,
M W1 = 0, and the span is K_ell.  (A naive all-integer VBS fails: any
config-dependent rescaling destroys the kernel; V1 caught exactly that.)

Pieces (each gated against a frozen artifact in t10b_validate.py):
  vbs2(ell)             -> (W0, W1) int64 (3^ell x 4), = 2^(2ell-1) * true VBS
  check_vbs2(ell)       -> M_ell W0 == 0, M_ell W1 == 0 (int64), rank 4
  M_apply_int(W, N)     -> exact integer M_N W for N up to 14 (no place())
  T2/G2/S2              -> two-component exact Gram/compression tensors
  a16_spectrum(la,lb)   -> exact rational eigenvalues with multiplicities,
                           trace (ring-exact), rank/nullity, via float-eig
                           reconstruction + integer-determinant certificates
  restricted_index(N)   -> task5 Sz-preserving index convention, any N
  build_LHd/build_LJd   -> restricted superoperators, direct transition-COO
  r40_jumps()           -> certified 2-jump family (verbatim fork semantics)
  observables           -> float projectors, sector decomposition helpers

Conventions (frozen): site 0 = most significant digit; pair code s*D + s';
row-major vec (kron(L, L.conj()) for L rho L^dag); P6_9 = 6 P^(2).
"""
import os
from fractions import Fraction

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CK = os.path.join(HERE, ".task10b_ck")

# ---------------------------------------------------------------- substrate
M3 = np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]], dtype=np.int64)   # S_+/sqrt2
SZ3 = np.array([[1, 0, 0], [0, 0, 0], [0, 0, -1]], dtype=np.int64)
HB = np.kron(M3, M3.T) + np.kron(M3.T, M3)
SDS = HB + np.kron(SZ3, SZ3)                        # = S1 . S2 exactly
P6_9 = SDS @ SDS + 3 * SDS + 2 * np.eye(9, dtype=np.int64)   # = 6 P^(2)
XY9 = HB.astype(np.float64)                         # SxSx + SySy
P4 = P6_9.reshape(3, 3, 3, 3)                       # P4[aL,aR,bL,bR]

# two-component (a + b*sqrt2) site map = 2*V9 and singlet = 2*sing
V2_0 = np.array([[2, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 2]], dtype=np.int64)
V2_1 = np.array([[0, 0, 0, 0], [0, 1, 1, 0], [0, 0, 0, 0]], dtype=np.int64)
SI_0 = np.zeros((2, 2), dtype=np.int64)
SI_1 = np.array([[0, 1], [-1, 0]], dtype=np.int64)


def place(n, b, op9):
    pre = np.eye(3 ** b, dtype=np.int64)
    post = np.eye(3 ** (n - b - 2), dtype=np.int64)
    return np.kron(np.kron(pre, op9), post)


def iprod(A, B):
    Af = A.astype(np.float64)
    Bf = B.astype(np.float64)
    if np.abs(Af).max() * np.abs(Bf).max() * max(A.shape[0], 1) > 2 ** 50:
        raise ArithmeticError("iprod magnitude guard")
    C = Af @ Bf
    Cr = np.rint(C)
    if not np.all(np.abs(C - Cr) < 1e-6):
        raise ArithmeticError("iprod non-integral")
    return Cr.astype(np.int64)


# ------------------------------------------------------- Q(sqrt2) VBS basis
def vbs2(ell):
    """(W0, W1): integer two-component basis of K_ell; W0 + W1*sqrt2 =
    2^(2*ell-1) * (true VBS isometry).  Columns (alpha,omega) in the fork's
    Vmat order; site 0 = most significant digit."""
    A0 = V2_0.reshape(3, 2, 2).copy()
    A1 = V2_1.reshape(3, 2, 2).copy()
    for _ in range(1, ell):
        # ring-multiply by the singlet: M = A * SI
        M0 = 2 * np.einsum("cab,bd->cad", A1, SI_1)
        M1 = np.einsum("cab,bd->cad", A0, SI_1)
        # ring-multiply by the site map: A' = M * V2  (on the new site)
        V0r = V2_0.reshape(3, 2, 2)
        V1r = V2_1.reshape(3, 2, 2)
        B0 = (np.einsum("cax,sxy->csay", M0, V0r)
              + 2 * np.einsum("cax,sxy->csay", M1, V1r))
        B1 = (np.einsum("cax,sxy->csay", M0, V1r)
              + np.einsum("cax,sxy->csay", M1, V0r))
        A0 = B0.reshape(-1, 2, 2)
        A1 = B1.reshape(-1, 2, 2)
    return A0.reshape(3 ** ell, 4), A1.reshape(3 ** ell, 4)


def M_bonds_int(ell):
    Mb = np.zeros((3 ** ell, 3 ** ell), dtype=np.int64)
    for b in range(ell - 1):
        Mb += place(ell, b, P6_9)
    return Mb


def check_vbs2(ell):
    """M_ell W0 == 0 and M_ell W1 == 0 (int64 exact), rank(W0+sqrt2 W1)=4."""
    W0, W1 = vbs2(ell)
    Mb = M_bonds_int(ell)
    r0 = int(np.abs(Mb @ W0).max())
    r1 = int(np.abs(Mb @ W1).max())
    rk = int(np.linalg.matrix_rank(
        W0.astype(np.float64) + np.sqrt(2.0) * W1.astype(np.float64)))
    return (r0 == 0 and r1 == 0 and rk == 4), dict(
        mw0_zero=r0 == 0, mw1_zero=r1 == 0, rank=rk,
        max_entry=int(max(np.abs(W0).max(), np.abs(W1).max())),
        scale_note=f"W~ = 2^{2 * ell - 1} * W_true")


def _m_apply(W, N):
    """exact integer M_N W (no place() built); int64-safe for N <= 14."""
    k = W.shape[1]
    out = np.zeros_like(W)
    for b in range(N - 1):
        Wv = W.reshape(3 ** b, 9, 3 ** (N - 2 - b), k)
        out += np.einsum("ij,xjyk->xiyk", P6_9, Wv).reshape(-1, k)
    return out


def check_vbs2_combined(N):
    """certificate for the COMBINED chain (N up to 14): M_N W == 0 in both
    components (int64 exact) and rank 4."""
    W0, W1 = vbs2(N)
    r0 = int(np.abs(_m_apply(W0, N)).max())
    r1 = int(np.abs(_m_apply(W1, N)).max())
    rk = int(np.linalg.matrix_rank(
        W0.astype(np.float64) + np.sqrt(2.0) * W1.astype(np.float64)))
    return (r0 == 0 and r1 == 0 and rk == 4), dict(
        mw0_zero=r0 == 0, mw1_zero=r1 == 0, rank=rk,
        max_entry=int(max(np.abs(W0).max(), np.abs(W1).max())))


# --------------------------------------------------- ring tensors for A16
def _int64_safe(*mats):
    """True iff every product pair in the upcoming contraction stays
    comfortably below 2^63-1 (fast path guard; object path is exact at any
    size).  INFRA-04 fix: the ring contractions are promoted to
    arbitrary-precision Python integers whenever the guard fails -- the
    int64 kron of the two half-Grams wraps SILENTLY from ell=9 on (ell=8
    tops out near 7e18, just under int64 max)."""
    m = max(int(np.abs(M).max()) for M in mats if M.size)
    return m * m * 3 ** max((M.shape[0] for M in mats), default=1) < 2 ** 61


def T2_tensor(ell, side):
    """two-component T[a,b,i,j] = sum_rest W[rest,a,i] W[rest,b,j].
    side='L': cut site = LAST digit; side='R': cut site = FIRST digit.

    INFRA-04 fix (2026-11-10): einsums promoted to object dtype (Python
    big ints) when the int64 guard fails; results bit-identical for ell<=8
    where int64 is exact."""
    W0, W1 = vbs2(ell)
    if side == "L":
        shp = (3 ** (ell - 1), 3, 4)
    else:
        shp = (3, 3 ** (ell - 1), 4)
    X0 = W0.reshape(shp)
    X1 = W1.reshape(shp)
    ax = "rai,rbj->abij" if side == "L" else "ari,brj->abij"
    if _int64_safe(W0, W1):
        T0 = (np.einsum(ax, X0, X0).astype(object)
              + 2 * np.einsum(ax, X1, X1).astype(object))
        T1 = (np.einsum(ax, X0, X1).astype(object)
              + np.einsum(ax, X1, X0).astype(object))
    else:
        X0o, X1o = X0.astype(object), X1.astype(object)
        T0 = (np.einsum(ax, X0o, X0o)
              + 2 * np.einsum(ax, X1o, X1o))
        T1 = (np.einsum(ax, X0o, X1o)
              + np.einsum(ax, X1o, X0o))
    return T0, T1          # object dtype (exact at any ell)


def G2_mat(ell):
    """two-component Gram (4x4).  INFRA-04 fix (2026-11-10): object-dtype
    matmuls when the int64 guard fails (bit-identical where int64 is exact)."""
    W0, W1 = vbs2(ell)
    if _int64_safe(W0, W1):
        G0 = (W0.T @ W0 + 2 * (W1.T @ W1)).astype(object)
        G1 = (W0.T @ W1 + W1.T @ W0).astype(object)
    else:
        W0o, W1o = W0.astype(object), W1.astype(object)
        G0 = W0o.T @ W0o + 2 * (W1o.T @ W1o)
        G1 = W0o.T @ W1o + W1o.T @ W0o
    return G0, G1


def S2_mat(la, lb):
    """two-component S (16x16) as PYTHON ints (arbitrary precision).
    S[(i,i'),(j,j')] = sum TL[aL,bL,i,j] P4[aL,aR,bL,bR] TR[aR,bR,i',j']."""
    TL0, TL1 = T2_tensor(la, "L")
    TR0, TR1 = T2_tensor(lb, "R")
    n = 16
    S0 = np.zeros((n, n), dtype=object)
    S1 = np.zeros((n, n), dtype=object)
    for i in range(4):
        for k in range(4):
            for j in range(4):
                for l in range(4):          # rows (i,k), cols (j,l)
                    acc0 = 0
                    acc1 = 0
                    for aL in range(3):
                        for bL in range(3):
                            tl0 = int(TL0[aL, bL, i, j])
                            tl1 = int(TL1[aL, bL, i, j])
                            if tl0 == 0 and tl1 == 0:
                                continue
                            for aR in range(3):
                                for bR in range(3):
                                    p = int(P4[aL, aR, bL, bR])
                                    if p == 0:
                                        continue
                                    tr0 = int(TR0[aR, bR, k, l])
                                    tr1 = int(TR1[aR, bR, k, l])
                                    if tr0 == 0 and tr1 == 0:
                                        continue
                                    acc0 += p * (tl0 * tr0 + 2 * tl1 * tr1)
                                    acc1 += p * (tl0 * tr1 + tl1 * tr0)
                    S0[4 * i + k, 4 * j + l] = acc0
                    S1[4 * i + k, 4 * j + l] = acc1
    return S0, S1


def _ring_matmul(A0, A1, B0, B1):
    """(A0+A1 s)(B0+B1 s) with integer object arrays."""
    return (A0 @ B0 + 2 * (A1 @ B1), A0 @ B1 + A1 @ B0)


def ring_solve_trace(G0, G1, S0, S1):
    """exact Tr(G^{-1} S) in Q(sqrt2) via ring RREF on [G | S]; returns
    (trace_real_part, trace_sqrt2_part) as Fractions; asserts the sqrt2 part
    of the SOLUTION structure is consistent (returned, not asserted)."""
    n = len(G0)
    # ring Fractions
    Gf = [[(Fraction(int(G0[i, j])), Fraction(int(G1[i, j])))
           for j in range(n)] for i in range(n)]
    Sf = [[(Fraction(int(S0[i, j])), Fraction(int(S1[i, j])))
           for j in range(n)] for i in range(n)]
    aug = [Gf[i][:] + Sf[i][:] for i in range(n)]

    def rr(x, y):            # ring multiply
        return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def rsub(x, y):           # ring subtract
        return (x[0] - y[0], x[1] - y[1])

    def rd(x, y):            # ring divide
        num = rr(x, (y[0], -y[1]))
        den = y[0] * y[0] - 2 * y[1] * y[1]
        return (num[0] / den, num[1] / den)

    piv, r = [], 0
    m = 2 * n
    for c in range(n):
        p = None
        for i in range(r, n):
            if aug[i][c] != (Fraction(0), Fraction(0)):
                p = i
                break
        if p is None:
            raise ArithmeticError("singular G")
        aug[r], aug[p] = aug[p], aug[r]
        pv = aug[r][c]
        aug[r] = [rd(x, pv) for x in aug[r]]
        for i in range(n):
            if i != r and aug[i][c] != (Fraction(0), Fraction(0)):
                f = aug[i][c]
                aug[i] = [rsub(a, rr(f, b)) for a, b in zip(aug[i], aug[r])]
        piv.append(c)
        r += 1
    X = [row[n:] for row in aug[:n]]
    tr = (Fraction(0), Fraction(0))
    for i in range(n):
        tr = (tr[0] + X[i][i][0], tr[1] + X[i][i][1])
    return tr


def int_det_bareiss(M):
    """exact determinant of an integer (object) matrix via fraction-free
    Bareiss."""
    a = [[int(x) for x in row] for row in M]
    n = len(a)
    if n == 0:
        return 1
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = None
            for i in range(k + 1, n):
                if a[i][k] != 0:
                    swap = i
                    break
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
    return sign * a[n - 1][n - 1]


def frac_rank_rows(rows):
    """exact rank over Q of Fraction rows."""
    m = [row[:] for row in rows]
    nr, nc = len(m), len(m[0])
    piv, r = [], 0
    for c in range(nc):
        p = None
        for i in range(r, nr):
            if m[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        pv = m[r][c]
        m[r] = [x / pv for x in m[r]]
        for i in range(nr):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        piv.append(c)
        r += 1
        if r == nr:
            break
    return len(piv)


def a16_spectrum(la, lb):
    """full exact A16 certificate for the (la,lb) cut.

    Route: exact charpoly by Lagrange interpolation of
        p(x) = det(xG - S/6)/det(G) = det(6xG - S) / (6^16 det G)
    at 17 integer points (ring Bareiss determinants), verified at 3 extra
    points; then exact root identification (rational roots by synthetic
    division guided by float eigenvalues; a residual sextic must be a
    perfect cube of a rational quadratic -- the asymmetric-cut J=1 pair is
    generically IRRATIONAL (conjugate pair with rational sum/product)).
    Returns dict with trace (ring-exact), roots, the J=1 quadratic (if
    irrational), rank/nullity cross-checks, float eigenvalues.
    """
    GL0, GL1 = G2_mat(la)
    GR0, GR1 = G2_mat(lb)
    # INFRA-04 fix: the int64 kron of the two half-Grams wraps silently
    # from ell=9 on; object kron is exact at any size.
    G0 = np.kron(GL0.astype(object), GR0.astype(object))
    G1 = np.kron(GL1.astype(object), GR1.astype(object))
    S0, S1 = S2_mat(la, lb)
    n = 16
    # exact trace in the ring
    tr_pair = ring_solve_trace(G0, G1, S0, S1)
    trace = (tr_pair[0] / 6, tr_pair[1] / 6)

    # ---- exact charpoly by interpolation --------------------------------
    detG = _ring_det(G0, G1)
    den_ring = (6 ** 16 * detG[0], 6 ** 16 * detG[1])   # 6^16 * detG

    def p_at(x):
        E0 = 6 * x * G0 - S0
        E1 = 6 * x * G1 - S1
        f = _ring_det(E0, E1)
        # ring divide f / den_ring
        num = (f[0] * den_ring[0] - 2 * f[1] * den_ring[1],
               f[1] * den_ring[0] - f[0] * den_ring[1])
        den = den_ring[0] ** 2 - 2 * den_ring[1] ** 2
        if den == 0:
            raise ArithmeticError("zero norm denominator")
        assert num[1] % den == 0, "p(x) sqrt2 part not rational!"
        return Fraction(num[0], den)      # the sqrt2 part MUST vanish

    xs = list(range(-8, 9))               # 17 integer points
    ys = [p_at(x) for x in xs]
    cp = _lagrange_int(xs, ys)            # monic-ish degree <= 16 over Q
    # verify at extra points
    for x in (101, -57, 1234):
        if _poly_eval_frac(cp, Fraction(x)) != p_at(x):
            raise ArithmeticError("charpoly interpolation failed verify")

    # ---- float eigenvalues ----------------------------------------------
    Gf = G0 + np.sqrt(2.0) * G1
    Sf = S0 + np.sqrt(2.0) * S1
    ev = float_eigs(Gf, Sf)

    # ---- exact root identification on cp --------------------------------
    rem = [Fraction(c) for c in cp]
    roots = {}
    for x in ev:
        if len(rem) <= 1:
            break
        got = None
        tried = set()
        for den in [int(10 ** 4 * 1.5 ** k) for k in range(26)]:
            f = Fraction(float(x)).limit_denominator(den)
            if f in tried or f in roots:
                continue
            tried.add(f)
            if _poly_eval_frac(rem, f) == 0:
                got = f
                break
        if got is None:
            continue
        cnt = 0
        r = rem
        while True:
            if _poly_eval_frac(r, got) != 0:
                break
            q = [r[0]]
            for c in r[1:]:
                q.append(q[-1] * got + c)
            if q[-1] != 0:
                break
            r = q[:-1]
            cnt += 1
            if cnt > 16:
                break
        if cnt:
            roots[str(got)] = cnt
            rem = r
    # residual handling: degree 0 done; degree 6 = irrational J=1 cube;
    # degree 1 or 2 = missed RATIONAL roots -- extract exactly
    quad = None
    deg = len(rem) - 1
    if deg == 6:
        quad = _cube_of_quadratic(rem)
        if quad is None:
            raise ArithmeticError(
                "residual sextic is not a cube of a rational quadratic: "
                + str(rem))
    elif deg in (1, 2):
        # exact rational roots of the residual
        if deg == 1:
            cands = [-rem[1] / rem[0]]
        else:
            a, b, c = rem[0], rem[1], rem[2]
            disc = b * b - 4 * a * c
            if disc < 0:
                raise ArithmeticError("residual quadratic has no real root")
            from math import isqrt
            num, den = disc.numerator, disc.denominator
            r = isqrt(num)
            s = isqrt(den)
            if r * r != num or s * s != den:
                raise ArithmeticError(
                    "residual quadratic roots irrational (unexpected here): "
                    + str(rem))
            sq = Fraction(r, s)
            cands = [(-b + sq) / (2 * a), (-b - sq) / (2 * a)]
        for f in cands:
            cnt = 0
            r = rem
            while _poly_eval_frac(r, f) == 0:
                q = [r[0]]
                for cc in r[1:]:
                    q.append(q[-1] * f + cc)
                if q[-1] != 0:
                    break
                r = q[:-1]
                cnt += 1
            if cnt:
                roots[str(f)] = roots.get(str(f), 0) + cnt
                rem = r
        deg = len(rem) - 1
    if not (deg == 0 or (deg == 6 and quad is not None)):
        raise ArithmeticError(f"unexpected residual degree {deg}: {rem}")
    # trace cross-check from charpoly: coeff of x^15 = -trace
    tr_cp = -cp[1] if len(cp) == 17 else None
    return dict(trace_real=trace[0], trace_sqrt2=trace[1],
                trace_from_charpoly=tr_cp,
                charpoly=[str(c) for c in cp],
                roots=roots, quad_J1=(str(quad[0]), str(quad[1]))
                if quad else None,
                residual_degree=len(rem) - 1,
                ev_float=ev.tolist(),
                G0=G0, G1=G1, S0=S0, S1=S1)


def _lagrange(xs, ys):
    """exact interpolation over Q; returns MONIC HIGH-to-LOW coefficients
    [1, c_{n-1}, ..., c_0] (standard charpoly ordering)."""
    n = len(xs)
    # Newton divided differences (exact Fractions)
    xsq = [Fraction(x) for x in xs]
    coef = [Fraction(y) for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xsq[i] - xsq[i - j])
    # Newton form -> standard powers (low-to-high)
    poly = [Fraction(0)] * n
    basis = [Fraction(1)]
    for j in range(n):
        for k, b in enumerate(basis):
            poly[k] += coef[j] * b
        if j < n - 1:
            nb = [Fraction(0)] * (len(basis) + 1)
            for k, b in enumerate(basis):
                nb[k + 1] += b
                nb[k] -= b * xsq[j]
            basis = nb
    lead = poly[-1]
    assert lead != 0, "charpoly degree < n"
    hi = [c / lead for c in reversed(poly)]
    return hi          # high-to-low, monic


def _lagrange_int(xs, ys):
    return _lagrange(xs, ys)


def _poly_eval_frac_low(coeffs_low, x):
    acc = Fraction(0)
    for c in reversed(coeffs_low):
        acc = acc * x + c
    return acc


def _poly_eval_frac(coeffs_high, x):
    acc = Fraction(0)
    for c in coeffs_high:
        acc = acc * x + c
    return acc


def _cube_of_quadratic(sextic_high):
    """if sextic (high-to-low coeffs, degree 6) == (x^2 + a x + b)^3 (monic),
    return (a, b) as Fractions; else None."""
    c = [Fraction(x) for x in sextic_high]     # c[0] x^6 + ... + c[6]
    if c[0] != 1:
        return None
    a = c[1] / 3
    b = (c[2] - 3 * a * a) / 3
    # verify full expansion
    q = [Fraction(1), a, b]
    qq = [q[0] * q[0], q[0] * q[1] + q[1] * q[0],
          q[0] * q[2] + q[1] * q[1] + q[2] * q[0],
          q[1] * q[2] + q[2] * q[1], q[2] * q[2]]
    cube = [Fraction(0)] * 7
    for i, x in enumerate(qq):
        for j, y in enumerate(q):
            cube[i + j] += x * y
    return (a, b) if cube == c else None


def _pencil_zero(G0, G1, S0, S1, lam):
    """det(S - 6 lam G) == 0 exactly in Q(sqrt2); lam = p/q rational:
    multiply through by q: det(qS - 6p G) as a ring determinant == 0 iff both
    component determinants vanish... NO: ring det zero iff NORM zero; we test
    det == (0,0) componentwise is wrong.  Instead: the ring det is a ring
    element (d0,d1); the real determinant is d0 + d1 sqrt2; zero iff
    d0 == 0 and d1 == 0?  A real number a+b sqrt2 = 0 iff a=b=0 (sqrt2
    irrational) -- YES for the VALUE.  But det(ring matrix) computed
    componentwise: the ring det as ring element: compute via Bareiss over the
    ring?  Simpler: the real matrix (S0 + sqrt2 S1) - 6 lam (G0 + sqrt2 G1)
    has rational-irrational split: det = D0 + D1 sqrt2 with D0, D1 integers
    (up to q scaling); zero iff both zero.  Computing D0, D1 exactly:
    det of the 16x16 with entries (a_ij, b_ij): use the ring Bareiss with
    Python-int ring arithmetic.
    """
    n = len(G0)
    p, q = lam.numerator, lam.denominator
    # ring entries: q*S - 6p*G  (ring: (q S0 - 6p G0) + (q S1 - 6p G1) s)
    E0 = q * S0 - 6 * p * G0
    E1 = q * S1 - 6 * p * G1
    d0, d1 = _ring_det(E0, E1)
    return d0 == 0 and d1 == 0


def _ring_det(E0, E1):
    """determinant of a matrix over Z[sqrt2], entries int objects; returns
    ring pair (d0, d1) as Python ints."""
    n = len(E0)
    a0 = [[int(x) for x in row] for row in E0]
    a1 = [[int(x) for x in row] for row in E1]
    if n == 0:
        return (1, 0)
    sign = 1
    prev0, prev1 = 1, 0
    for k in range(n - 1):
        if a0[k][k] == 0 and a1[k][k] == 0:
            swap = None
            for i in range(k + 1, n):
                if a0[i][k] != 0 or a1[i][k] != 0:
                    swap = i
                    break
            if swap is None:
                return (0, 0)
            a0[k], a0[swap] = a0[swap], a0[k]
            a1[k], a1[swap] = a1[swap], a1[k]
            sign = -sign
        pk0, pk1 = a0[k][k], a1[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                # e_ij = (e_ij * p_k - e_ik * p_kj) / prev   (ring ops)
                x0, x1 = a0[i][j], a1[i][j]
                y0, y1 = a0[i][k], a1[i][k]
                z0, z1 = a0[k][j], a1[k][j]
                # x*p
                xp0 = x0 * pk0 + 2 * x1 * pk1
                xp1 = x0 * pk1 + x1 * pk0
                # y*z
                yz0 = y0 * z0 + 2 * y1 * z1
                yz1 = y0 * z1 + y1 * z0
                n0 = xp0 - yz0
                n1 = xp1 - yz1
                if prev0 == 0 and prev1 == 0:
                    a0[i][j], a1[i][j] = n0, n1
                else:
                    # divide by prev (exact in the ring via norm)
                    num0 = n0 * prev0 - 2 * n1 * prev1
                    num1 = n1 * prev0 - n0 * prev1
                    den = prev0 * prev0 - 2 * prev1 * prev1
                    if den == 0:
                        raise ArithmeticError("ring div by zero-norm")
                    if num0 % den != 0 or num1 % den != 0:
                        raise ArithmeticError("ring Bareiss non-exact")
                    a0[i][j] = num0 // den
                    a1[i][j] = num1 // den
        prev0, prev1 = pk0, pk1
    return (sign * a0[n - 1][n - 1], sign * a1[n - 1][n - 1])


def _pencil_mult(G0, G1, S0, S1, lam):
    """geometric multiplicity of lam = nullity of (S - 6 lam G) over the
    field Q(sqrt2), computed exactly (== algebraic multiplicity for the
    G-self-adjoint diagonalizable problem)."""
    n = len(G0)
    p, q = lam.numerator, lam.denominator
    E0 = q * S0 - 6 * p * G0
    E1 = q * S1 - 6 * p * G1
    # solve (E0 + E1 s)(x0 + x1 s) = 0 over Q(sqrt2):
    # stacked Q-system like in a16_spectrum
    top = np.block([[E0.astype(object), (2 * E1).astype(object)]])
    bot = np.block([[E1.astype(object), E0.astype(object)]])
    rows = [[Fraction(int(top[i, j])) for j in range(2 * n)]
            for i in range(n)] + \
           [[Fraction(int(bot[i, j])) for j in range(2 * n)]
            for i in range(n)]
    rk = frac_rank_rows(rows)
    return (2 * n - rk) // 2


def float_eigs(Gf, Sf):
    """real eigenvalues of G^{-1} S / 6 (float)."""
    G = np.asarray(Gf, dtype=np.float64)
    S = np.asarray(Sf, dtype=np.float64) / 6.0
    Lc = np.linalg.cholesky(G)
    Li = np.linalg.inv(Lc)
    He = Li @ S @ Li.T
    He = 0.5 * (He + He.T)
    return np.sort(np.linalg.eigvalsh(He))


# ------------------------------------------------------- restricted index
def restricted_index(N):
    os.makedirs(CK, exist_ok=True)
    p = os.path.join(CK, f"index_N{N}.npz")
    if os.path.exists(p):
        z = np.load(p)
        return {k: z[k] for k in z.files}
    D = 3 ** N
    digs = np.empty((D, N), dtype=np.int64)
    idx = np.arange(D)
    for k in range(N):
        digs[:, k] = (idx // (3 ** (N - 1 - k))) % 3
    mz = (digs == 0).sum(axis=1) - (digs == 2).sum(axis=1)
    mask = mz[:, None] == mz[None, :]
    PR = np.flatnonzero(mask.ravel()).astype(np.int64)
    pos = -np.ones(D * D, dtype=np.int64)
    pos[PR] = np.arange(len(PR))
    pi, pj = PR // D, PR % D
    sw = pos[pj * D + pi]
    tix = pos[np.arange(D) * (D + 1)]
    np.savez(p, PR=PR, pos=pos, pi=pi, pj=pj, sw=sw, tix=tix, mz=mz)
    return dict(PR=PR, pos=pos, pi=pi, pj=pj, sw=sw, tix=tix, mz=mz)


# ---------------------------------------------- transition-COO superoperator
def _bond_groups(pi, pj, w):
    sig_r = (pi // w) % 9
    sig_c = (pj // w) % 9
    key = sig_r * 9 + sig_c
    order = np.argsort(key, kind="stable")
    sk = key[order]
    bounds = np.searchsorted(sk, np.arange(82))
    groups = [(k // 9, k % 9, order[bounds[k]:bounds[k + 1]])
              for k in range(81) if bounds[k + 1] > bounds[k]]
    by_r, by_c = {}, {}
    for gr, gc, idx in groups:
        by_r.setdefault(gr, []).append((gc, idx))
        by_c.setdefault(gc, []).append((gr, idx))
    return groups, by_r, by_c


class _COO:
    def __init__(self):
        self.r, self.c, self.v = [], [], []

    def add(self, rows, cols, val):
        if len(rows):
            self.r.append(rows)
            self.c.append(cols)
            self.v.append(np.full(len(rows), val, dtype=complex))

    def tocsr(self, dim):
        if not self.r:
            return sp.csr_matrix((dim, dim), dtype=complex)
        r = np.concatenate(self.r)
        c = np.concatenate(self.c)
        v = np.concatenate(self.v)
        self.r = self.c = self.v = None
        m = sp.coo_matrix((v, (r, c)), shape=(dim, dim)).tocsr()
        m.sum_duplicates()
        m.eliminate_zeros()
        return m


def build_restricted(N, ix, terms):
    """Restricted (Delta=0) superoperator by direct transition enumeration.

    terms: ('left', A9, scale)  -> scale * (A (x) I)   [row-side transition]
           ('right', A9, scale) -> scale * (I (x) A.T) [col-side]
           ('jump', L9, scale)  -> scale * (L (x) conj(L)); real L asserted.
    """
    D = 3 ** N
    dim = len(ix["PR"])
    pos, pi, pj = ix["pos"], ix["pi"], ix["pj"]
    acc = sp.csr_matrix((dim, dim), dtype=complex)
    for b in range(N - 1):
        w = 3 ** (N - 2 - b)
        groups, by_r, by_c = _bond_groups(pi, pj, w)
        coo = _COO()
        for kind, A9, scale in terms:
            A9 = np.asarray(A9)
            if kind == "left":
                nzr, nzc = np.nonzero(A9)
                for tr, sr in zip(nzr, nzc):
                    a = complex(scale) * complex(A9[tr, sr])
                    for gc, gidx in by_r.get(int(sr), ()):
                        newpi = pi[gidx] + (int(tr) - int(sr)) * w
                        out = pos[newpi * D + pj[gidx]]
                        m = out >= 0
                        if m.any():
                            coo.add(out[m], gidx[m], a)
            elif kind == "right":
                nzr, nzc = np.nonzero(A9)
                for tr, sr in zip(nzr, nzc):
                    a = complex(scale) * complex(A9[tr, sr])
                    for gr, gidx in by_c.get(int(sr), ()):
                        newpj = pj[gidx] + (int(tr) - int(sr)) * w
                        out = pos[pi[gidx] * D + newpj]
                        m = out >= 0
                        if m.any():
                            coo.add(out[m], gidx[m], a)
            elif kind == "jump":
                if np.abs(np.asarray(A9).imag).max() > 1e-12:
                    raise ValueError("jump must be real")
                nzr, nzc = np.nonzero(A9)
                for gr, gc, gidx in groups:
                    rowsL = np.nonzero(A9[:, gr])[0]   # unique row indices
                    colsL = np.nonzero(A9[:, gc])[0]
                    for tr in rowsL:
                        aL = A9[tr, gr]
                        newpi = pi[gidx] + (int(tr) - int(gr)) * w
                        for trp in colsL:
                            a = complex(scale) * complex(aL * A9[trp, gc])
                            if a == 0:
                                continue
                            newpj = pj[gidx] + (int(trp) - int(gc)) * w
                            out = pos[newpi * D + newpj]
                            m = out >= 0
                            if m.any():
                                coo.add(out[m], gidx[m], a)
            else:
                raise ValueError(kind)
        acc = acc + coo.tocsr(dim)
    return acc


def r40_jumps():
    """certified r40 2-jump family at gamma=1 (verbatim fork semantics)."""
    mm = {1: 0, 0: 1, -1: 2}

    def v9(terms):
        v = np.zeros(9)
        for m1, m2, c in terms:
            v[3 * mm[m1] + mm[m2]] += c
        return v

    CG = {
        (2, 2): v9([(1, 1, 1.0)]),
        (2, 1): v9([(1, 0, 1 / np.sqrt(2)), (0, 1, 1 / np.sqrt(2))]),
        (2, 0): v9([(1, -1, 1 / np.sqrt(6)), (-1, 1, 1 / np.sqrt(6)),
                    (0, 0, 2 / np.sqrt(6))]),
        (2, -1): v9([(-1, 0, 1 / np.sqrt(2)), (0, -1, 1 / np.sqrt(2))]),
        (2, -2): v9([(-1, -1, 1.0)]),
        (1, 1): v9([(0, 1, 1 / np.sqrt(2)), (1, 0, -1 / np.sqrt(2))]),
        (1, 0): v9([(1, -1, 1 / np.sqrt(2)), (-1, 1, -1 / np.sqrt(2))]),
        (1, -1): v9([(-1, 0, 1 / np.sqrt(2)), (0, -1, -1 / np.sqrt(2))]),
        (0, 0): v9([(1, -1, 1 / np.sqrt(3)), (-1, 1, 1 / np.sqrt(3)),
                    (0, 0, -1 / np.sqrt(3))]),
    }
    L1 = np.zeros((9, 9))
    for M in (-1, 0, 1):
        L1 += np.outer(CG[(1, M)], CG[(2, M)])
    L2 = (np.outer(CG[(1, -1)], CG[(2, -2)])
          + np.outer(CG[(1, 1)], CG[(2, 2)]))
    return [L1, L2]


def build_LHd(N, ix):
    return build_restricted(N, ix, [("left", XY9, -1j),
                                     ("right", XY9.T, +1j)])


def build_LJd_r40(N, ix):
    terms = []
    for L in r40_jumps():
        LL = L.T @ L
        terms += [("jump", L, 1.0), ("left", LL, -0.5), ("right", LL.T, -0.5)]
    return build_restricted(N, ix, terms)


# ------------------------------------------------------------ observables
def vbs_float(ell):
    """float ON basis (3^ell x 4) of K_ell from the exact two-component VBS."""
    W0, W1 = vbs2(ell)
    W = W0.astype(np.float64) + np.sqrt(2.0) * W1.astype(np.float64)
    Q, _ = np.linalg.qr(W)
    return Q


def cone_projector(N, start, ell):
    """P_{K_ell} on sites [start, start+ell), identity elsewhere (float)."""
    Q = vbs_float(ell)
    Pk = Q @ Q.T
    pre = np.eye(3 ** start)
    post = np.eye(3 ** (N - start - ell))
    return np.kron(np.kron(pre, Pk), post)
