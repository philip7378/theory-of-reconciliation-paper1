#!/usr/bin/env python3
"""r3.3 independent verification battery (no token, pure math).

Re-runs and adjudicates the disputed r3.2 items:
  Phase A  bond-level Eq.(4) split: J_q (Jordan part, Hermitian),
           Lambda_q (Lie part, anti-Hermitian), L = (J-Lambda)/sqrt2,
           arrow-commutator  sum(L^dag L - L L^dag) = P2 - (5/3)P1 = -sum[J,Lambda],
           K-agreement (J-Lambda vanishes on ker P2, each part alone does not).
  Phase B  T-MISMATCH + mu_min(N) for N=3..8 in the S^z=0 sector
           (valid: H_XXX and M-hat are SU(2) scalars, so every multiplet
           intersects S^z=0 and <M> is m-independent within a multiplet):
             leak(N)  = min over psi in K_N of ||(1-P_K) H psi||  (min singular value)
             mu_min(N)= min_{E in spec(H)} lambda_min(P_{V_E} M P_{V_E})
  Phase C  on-K closed forms lambda_{J0/J1}(N), x=(-3)^N, N=2..8,
           plus ||[H_XXX, P_K]||_F = 2.25 at N=4 (full space).
Prints a PASS/FAIL table vs the expected values from the session logs and
dumps repos/r33_results/r33_verify.json.
"""
import json
import os

import numpy as np
from scipy import sparse
from scipy.linalg import eigvalsh, svd

SQ2 = np.sqrt(2.0)
SX = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=float) / SQ2
SY = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], dtype=complex) / SQ2
SZ = np.diag([1.0, 0.0, -1.0])
I3 = np.eye(3)

OUT = {}
RESULTS = []


def check(name, value, expected=None, tol=1e-9):
    if expected is None:
        ok = np.isfinite(value)
    else:
        ok = abs(value - expected) <= tol
    status = "PASS" if ok else ("INFO" if expected is None else "FAIL")
    RESULTS.append((name, value, expected, status))
    return ok


# ---------------- Phase A: bond algebra (two sites, 9x9) ----------------
# J^2 = Jx^2 + Jy^2 + Jz^2 with J_a = S_b,a + S_{b+1},a
Jtot = {q: np.kron(S, I3) + np.kron(I3, S) for q, S in zip("xyz", (SX, SY, SZ))}
Jsq = sum(A @ A for A in Jtot.values())
Jsq = (Jsq + Jsq.conj().T) / 2
# P0/P1/P2 by projecting on J^2 eigenvalues 0/2/6 (J=0,1,2)
wJ, vJ = np.linalg.eigh(Jsq)
P0 = np.zeros((9, 9), dtype=complex)
P1 = np.zeros((9, 9), dtype=complex)
P2x = np.zeros((9, 9), dtype=complex)
for i, w in enumerate(wJ):
    v = vJ[:, i:i + 1]
    proj = v @ v.conj().T
    if abs(w - 0) < 1e-9:
        P0 += proj
    elif abs(w - 2) < 1e-9:
        P1 += proj
    elif abs(w - 6) < 1e-9:  # J=2 -> J(J+1)=6
        P2x += proj
    else:
        raise AssertionError(f"unexpected J^2 eigenvalue {w}")
P2 = P2x
check("A: P2 idempotent residual", np.linalg.norm(P2 @ P2 - P2), 0.0, 1e-14)
check("A: P2 trace", np.trace(P2).real, 5.0, 1e-12)
check("A: P1 trace", np.trace(P1).real, 3.0, 1e-12)
check("A: C_b = (1/24)J^2(J^2-2) equals P2", np.linalg.norm(P2 - (Jsq @ (Jsq - 2 * np.eye(9))) / 24.0), 0.0, 1e-12)

# Jordan/Lie parts of Eq. (4): X_q = (S_b - S_{b+1})_q
arrow_res = []
for S in (SX, SY, SZ):
    X = np.kron(S, I3) - np.kron(I3, S)
    Jq = 0.5 * (P2 @ X + X @ P2) - P2 @ X @ P2   # Jordan part (Hermitian)
    Lq = 0.5 * (P2 @ X - X @ P2)                  # Lie part (anti-Hermitian)
    L = (np.eye(9) - P2) @ X @ P2 / SQ2           # cov3 jump
    arrow_res.append((Jq, Lq, L))

r_herm = max(np.linalg.norm(Jq - Jq.conj().T) for Jq, _, _ in arrow_res)
r_anti = max(np.linalg.norm(Lq + Lq.conj().T) for _, Lq, _ in arrow_res)
r_split = max(np.linalg.norm((Jq - Lq) / SQ2 - L) for Jq, Lq, L in arrow_res)
check("A: J_q Hermitian", r_herm, 0.0, 1e-14)
check("A: Lambda_q anti-Hermitian", r_anti, 0.0, 1e-14)
check("A: (J-Lambda)/sqrt2 = L^cov3", r_split, 0.0, 1e-14)

sumLL = sum(Jq @ Lq.conj().T - Lq @ Jq.conj().T for Jq, Lq, L in arrow_res) \
        if False else sum(L.conj().T @ L - L @ L.conj().T for _, _, L in arrow_res)
rhs = P2 - (5.0 / 3.0) * P1
check("A: sum(L^dag L - L L^dag) = P2 - (5/3)P1", np.linalg.norm(sumLL - rhs), 0.0, 1e-14)
comm = sum(Jq @ Lq - Lq @ Jq for Jq, Lq, L in arrow_res)
check("A: arrow = -sum[J_q, Lambda_q]", np.linalg.norm(sumLL + comm), 0.0, 1e-13)

# each part alone balanced (structural)
r_bal = max(max(np.linalg.norm(Jq.conj().T @ Jq - Jq @ Jq.conj().T),
                 np.linalg.norm(Lq.conj().T @ Lq - Lq @ Lq.conj().T))
            for Jq, Lq, L in arrow_res)
check("A: each part alone norm-balanced", r_bal, 0.0, 1e-14)

# K-agreement: (J - Lambda) vanishes on ker P2, each part alone does not
kerP = np.eye(9) - P2
r_agree = max(np.linalg.norm((Jq - Lq) @ kerP) for Jq, Lq, L in arrow_res)
check("A: (J-Lambda)|_ker = 0", r_agree, 0.0, 1e-14)
nJ = np.linalg.norm(arrow_res[2][0] @ kerP)  # J_z on ker, Frobenius
nL = np.linalg.norm(arrow_res[2][1] @ kerP)
check("A: ||J_z|_ker||_F = sqrt(5/6)", nJ, np.sqrt(5.0 / 6.0), 1e-12)
check("A: ||Lambda_z|_ker||_F = sqrt(5/6)", nL, np.sqrt(5.0 / 6.0), 1e-12)
sn = np.linalg.norm(arrow_res[2][0] @ kerP, 2)
check("A: spectral ||J_z|_ker||_2 = 1/sqrt3", sn, 1.0 / np.sqrt(3.0), 1e-12)

# ---------------- helpers for the chain ----------------
def bond_P2():
    return P2


def embed2(op2, b, N):
    """Embed a 9x9 dense operator on sites (b, b+1) of an N-site chain."""
    left = sparse.identity(3 ** b, format="csr")
    right = sparse.identity(3 ** (N - b - 2), format="csr")
    return sparse.kron(sparse.kron(left, sparse.csr_matrix(op2)), right, format="csr")


def sz0_basis(N):
    """Indices of product states with total m_z = 0 (base-3 digits m+1)."""
    idxs = []
    # enumerate via recursion over m_i
    def rec(i, s, idx):
        if i == N:
            if s == 0:
                idxs.append(idx)
            return
        for m in (1, 0, -1):
            rec(i + 1, s + m, idx * 3 + (m + 1))
    rec(0, 0, 0)
    return np.array(sorted(idxs), dtype=int)


def chain_ops(N):
    """H_XXX and M in the S^z=0 sector (dense, real)."""
    H = sparse.csr_matrix((3 ** N, 3 ** N))
    for q in (SX, SY, SZ):
        op2 = np.kron(np.real(q) if q is SY else q, np.eye(3))
        # build S_b . S_{b+1} bond term for one component
        for b in range(N - 1):
            if q is SY:
                # S_y x S_y is real: (iA)(iA)/2 = -(A x A)/2 with A real part
                A = np.array([[0, -1, 0], [1, 0, -1], [0, 1, 0]], dtype=float) / SQ2
                op2 = -(np.kron(A, A))
                H = H + embed2(op2, b, N)
            else:
                op2 = np.kron(q, q)
                H = H + embed2(np.real(op2), b, N)
    M = sparse.csr_matrix((3 ** N, 3 ** N))
    for b in range(N - 1):
        M = M + embed2(np.real(P2), b, N)
    basis = sz0_basis(N)
    Hs = H[basis][:, basis].toarray()
    Ms = M[basis][:, basis].toarray()
    return Hs, Ms, basis


def cluster_spectrum(w, tol=1e-6):
    """Group sorted eigenvalues into clusters separated by > tol."""
    groups = []
    start = 0
    for i in range(1, len(w)):
        if w[i] - w[i - 1] > tol:
            groups.append((start, i))
            start = i
    groups.append((start, len(w)))
    return groups


# ---------------- Phase B + C over N ----------------
expected = {
    "dim_sz0": {3: 7, 4: 19, 5: 51, 6: 141, 7: 393, 8: 1107},
    "mu": {3: 0.0, 4: 0.067739, 5: 0.032621, 6: 0.146651, 7: 0.108984, 8: 0.219907},
    "leak": {3: 0.0, 4: 0.70, 5: 0.60, 6: 0.998610, 7: 1.068819, 8: 1.234384},  # r10.2.1: true sqrt(Var) values (sec10_claims.tex:74)
}
# r10.2.1 (H5): the r3.3/r3.5 historical tail 0.8221 / 1.1408 is STRUCK (sec10_claims.tex:74).
# It is no longer an expected value; the script instead certifies that the struck values are refuted.
STRUCK_LEAK = {7: 0.8221, 8: 1.1408}
ladder = {}
for N in range(2, 9):
    Hs, Ms, basis = chain_ops(N)
    dim = len(basis)
    if N >= 3:
        check(f"B: dim S^z=0 (N={N})", dim, expected["dim_sz0"][N], 0)
    # kernel of M in sector -> K cap S^z=0 (should be 2-dim for N >= 2)
    wM, vM = eigvalsh(Ms), None
    vM = np.linalg.eigh(Ms)[1]
    null_mask = wM < 1e-9
    kdim = int(null_mask.sum())
    Kb = vM[:, null_mask]
    if N >= 3:
        check(f"B: dim K cap S^z=0 (N={N})", kdim, 2, 0)
    # T-MISMATCH leak, two criteria:
    #   (a) eigenvector criterion (the registered one): min over eigvecs psi_a of
    #       P_K H P_K of ||(1-P_K) H psi_a||; K cap S^z=0 is 2-dim, spanned by
    #       the two on-K eigenvectors of the 2x2 compression.
    #   (b) subspace criterion (min singular value of (1-P_K) H restricted to K).
    if kdim == 2:
        HK = Kb.T @ Hs @ Kb
        cw, cv = np.linalg.eigh(HK)
        # lift the 2 compression eigenvectors back to sector coordinates
        psi = [Kb @ cv[:, a] for a in range(2)]
        leaks = [np.linalg.norm(Hs @ psi[a] - Kb @ (Kb.T @ (Hs @ psi[a])))
                 for a in range(2)]
        leak_ev = float(min(leaks))
        Lk = Hs @ Kb - (Kb @ (Kb.T @ (Hs @ Kb)))
        sig = svd(Lk, compute_uv=False)
        leak_sv = float(sig.min())
        ladder.setdefault(N, {})["leak_singular_values"] = [float(s) for s in sig]
        ladder[N]["leak_ev_criterion"] = leak_ev
        ladder[N]["leak_subspace_min_sv"] = leak_sv
        # report the registered (eigenvector) criterion against the log's numbers
        leak = leak_ev
        if N >= 3:
            check(f"B: T-MISMATCH leak eigvec criterion (N={N})", leak, expected["leak"][N], 5e-3)
            if N in STRUCK_LEAK:
                refuted = abs(leak - STRUCK_LEAK[N]) > 5e-3
                RESULTS.append((f"B: struck r3.3/r3.5 leak {STRUCK_LEAK[N]} refuted (N={N})",
                                leak, STRUCK_LEAK[N], "STRUCK" if refuted else "FAIL"))
    # mu_min over H eigenstates
    wH, vH = np.linalg.eigh(Hs)
    groups = cluster_spectrum(wH)
    mu = np.inf
    mu_detail = []
    for (a, bnd) in groups:
        V = vH[:, a:bnd]
        W = V.T @ Ms @ V
        W = (W + W.T) / 2
        lam = eigvalsh(W)
        if lam[0] < mu:
            mu = lam[0]
        mu_detail.append((float(wH[a]), int(bnd - a), float(lam[0])))
    ladder.setdefault(N, {})["mu_min"] = float(mu)
    ladder[N]["mu_detail_worst"] = sorted(mu_detail, key=lambda t: t[2])[:3]
    if N >= 3:
        check(f"B: mu_min (N={N})", float(mu), expected["mu"][N], 2e-4)
    # on-K closed forms via 2x2 compression
    C = Kb.T @ Hs @ Kb
    cw = eigvalsh(C)
    x = (-3.0) ** N
    lamJ0 = 2 * (N - 1) / 3 * (x - 9) / (x + 3) - 2 * (N - 1)
    lamJ1 = 2 * (N - 1) / 3 * (x + 3) / (x - 1) - 2 * (N - 1)
    got = sorted(cw.tolist())
    exp = sorted([lamJ0, lamJ1])
    check(f"C: on-K closed forms (N={N})", max(abs(got[0] - exp[0]), abs(got[1] - exp[1])), 0.0, 1e-9)
    ladder[N]["onK_compression"] = got
    ladder[N]["onK_closed_form"] = exp

# full-space N=4 checks (81-dim): ||[H, P_K]||_F = 2.25, L annihilates K
N = 4
H = sparse.csr_matrix((81, 81))
for q in (SX, SY, SZ):
    for b in range(N - 1):
        if q is SY:
            A = np.array([[0, -1, 0], [1, 0, -1], [0, 1, 0]], dtype=float) / SQ2
            H = H + embed2(-(np.kron(A, A)), b, N)
        else:
            H = H + embed2(np.real(np.kron(q, q)), b, N)
M = sparse.csr_matrix((81, 81))
for b in range(N - 1):
    M = M + embed2(np.real(P2), b, N)
Hd, Md = H.toarray(), M.toarray()
wM, vM = np.linalg.eigh(Md)
Kb4 = vM[:, wM < 1e-9]
check("B: dim K_N full space (N=4)", Kb4.shape[1], 4, 0)
PK = Kb4 @ Kb4.T
commF = np.linalg.norm(Hd @ PK - PK @ Hd, "fro")
check("B: ||[H_XXX, P_K]||_F = 2.25 (N=4)", commF, 2.25, 1e-4)
# L annihilates K at chain level
resL = 0.0
for b in range(N - 1):
    for S in (SX, SY, SZ):
        X = np.kron(S, I3) - np.kron(I3, S)
        Lop = embed2((np.eye(9) - np.real(P2)) @ X @ np.real(P2) / SQ2, b, N).toarray()
        resL = max(resL, np.linalg.norm(Lop @ Kb4))
check("B: L annihilates K_N (N=4)", resL, 0.0, 1e-13)

OUT["phaseA"] = {
    "arrow_identity_residual": float(np.linalg.norm(sumLL + comm)),
    "split_residual": float(r_split),
    "J_on_ker_norm": float(nJ),
    "Lambda_on_ker_norm": float(nL),
}
OUT["ladder"] = {str(k): v for k, v in ladder.items()}
OUT["results"] = [
    {"name": n, "value": float(v) if np.isscalar(v) or np.ndim(v) == 0 else str(v),
     "expected": None if e is None else float(e), "status": s}
    for (n, v, e, s) in RESULTS
]

data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
os.makedirs(data_dir, exist_ok=True)
with open(os.path.join(data_dir, "r33_verify.json"), "w") as f:
    json.dump(OUT, f, indent=1)

print(f"{'check':55s} {'value':>14s} {'expected':>12s}  status")
for (n, v, e, s) in RESULTS:
    vv = f"{v:.6g}" if isinstance(v, (int, float, np.floating)) else str(v)
    ee = "" if e is None else f"{e:.6g}"
    print(f"{n:55s} {vv:>14s} {ee:>12s}  {s}")
fails = [r for r in RESULTS if r[3] == "FAIL"]
print(f"\n{len(RESULTS)} checks, {len(fails)} FAIL")
if fails:
    for n, v, e, s in fails:
        print("  FAIL:", n, v, e)
    raise SystemExit(1)  # r10.2.1 (H5): nonzero exit on any genuine FAIL
