#!/usr/bin/env python3
"""Replicate the executor's exact T-MISMATCH criterion (4x4 compression of
P_K H P_K, eigenvector leak ||(1-P_K)H psi||, and the M-overlap they measured),
full space for N=2..7, S^z=0 sector for N=8.
This settles WHERE the executor's leak numbers came from and what the
M-overlap '0.033-0.147' actually is NOT (K compression vectors => 0 exactly)."""
import numpy as np

SQ2 = np.sqrt(2.0)
SX = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=float) / SQ2
SY = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], dtype=complex) / SQ2
SZ = np.diag([1.0, 0.0, -1.0])
I3 = np.eye(3)

Jsq = np.zeros((9, 9), dtype=complex)
for S in (SX, SY, SZ):
    Ja = np.kron(S, I3) + np.kron(I3, S)
    Jsq += Ja @ Ja
wJ, vJ = np.linalg.eigh(Jsq)
P2 = np.zeros((9, 9), dtype=complex)
for i, w in enumerate(wJ):
    if abs(w - 6) < 1e-9:
        v = vJ[:, i:i + 1]
        P2 += v @ v.conj().T
P2r = np.real(P2)
SS = np.kron(SX, SX) + np.kron(SY, SY) + np.kron(SZ, SZ)
SSr = np.real(SS)  # SS is real by construction (SySy product real)

assert np.trace(P2r).round(6) == 5.0, np.trace(P2r)


def place9(n, b, op9):
    pre = np.eye(3 ** b)
    post = np.eye(3 ** (n - b - 2))
    return np.kron(np.kron(pre, op9), post)


def build_full(N):
    H = np.zeros((3 ** N, 3 ** N))
    for b in range(N - 1):
        H += place9(N, b, SSr)
    M = np.zeros((3 ** N, 3 ** N))
    for b in range(N - 1):
        M += place9(N, b, P2r)
    return H, M


def sz0_basis(N):
    idxs = []

    def rec(i, s, idx):
        if i == N:
            if s == 0:
                idxs.append(idx)
            return
        for m in (1, 0, -1):
            rec(i + 1, s + m, idx * 3 + (m + 1))
    rec(0, 0, 0)
    return np.array(sorted(idxs), dtype=int)


print("Executor criterion replicated (4x4 compression eigenvectors):")
print(f"{'N':>2} {'onK eigs':>28} {'min leak':>9} {'n_dark':>6}  M-overlaps(4)")
rows = []
for N in range(2, 8):
    H, M = build_full(N)
    wM, vM = np.linalg.eigh(M)
    Q = vM[:, wM < 1e-9]
    assert Q.shape[1] == 4, (N, Q.shape)
    PK = Q @ Q.T
    Ac = (Q.T @ H @ Q)
    Ac = (Ac + Ac.T) / 2
    ev, V = np.linalg.eigh(Ac)
    leaks, ovl = [], []
    for a in range(4):
        psi = Q @ V[:, a]
        leaks.append(float(np.linalg.norm((np.eye(3 ** N) - PK) @ (H @ psi))))
        ovl.append(float(psi @ M @ psi))
    n_dark = sum(1 for l in leaks if l < 1e-9)
    rows.append((N, ev, leaks, ovl, n_dark))
    evs = ", ".join(f"{v:.4f}" for v in ev)
    print(f"{N:>2} {evs:>28} {min(leaks):>9.4f} {n_dark:>6}  {np.round(ovl,4).tolist()}")

# N=8 in S^z=0 sector (valid: H, M are SU(2) scalars; K cap S^z=0 is 2-dim,
# carrying the J=0 and J=1 m=0 representatives)
N = 8
basis = sz0_basis(N)
H = np.zeros((3 ** N, 3 ** N))
for b in range(N - 1):
    H += place9(N, b, SSr)
M = np.zeros((3 ** N, 3 ** N))
for b in range(N - 1):
    M += place9(N, b, P2r)
del H, M  # free; rebuild restricted directly with sparse rows
import scipy.sparse as sp
Hs = None
Hfull = sp.lil_matrix((3 ** N, 3 ** N))
for b in range(N - 1):
    op = sp.lil_matrix(SSr)
    pre = sp.identity(3 ** b, format="lil")
    post = sp.identity(3 ** (N - b - 2), format="lil")
    Hfull = Hfull + sp.kron(sp.kron(pre, op), post, format="lil")
Mfull = sp.lil_matrix((3 ** N, 3 ** N))
for b in range(N - 1):
    op = sp.lil_matrix(P2r)
    pre = sp.identity(3 ** b, format="lil")
    post = sp.identity(3 ** (N - b - 2), format="lil")
    Mfull = Mfull + sp.kron(sp.kron(pre, op), post, format="lil")
Hs = Hfull[basis][:, basis].toarray()
Ms = Mfull[basis][:, basis].toarray()
wM, vM = np.linalg.eigh(Ms)
Kb = vM[:, wM < 1e-9]
print(f"\nN=8 (S^z=0 sector, dim {len(basis)}): dim K cap S^z=0 = {Kb.shape[1]}")
Ac = Kb.T @ Hs @ Kb
Ac = (Ac + Ac.T) / 2
ev, V = np.linalg.eigh(Ac)
leaks, ovl = [], []
for a in range(2):
    psi = Kb @ V[:, a]
    Pkb = Kb @ Kb.T
    leaks.append(float(np.linalg.norm((np.eye(len(basis)) - Pkb) @ (Hs @ psi))))
    ovl.append(float(psi @ Ms @ psi))
n_dark = sum(1 for l in leaks if l < 1e-9)
print(f"   onK eigs {np.round(ev,4).tolist()}, leaks {np.round(leaks,4).tolist()}, "
      f"n_dark {n_dark}, M-overlaps {np.round(ovl,6).tolist()}")

# And the dual mu_min at N=8 (already verified in r33_verify; re-print for the table)
wH, vH = np.linalg.eigh(Hs)
groups = []
start = 0
for i in range(1, len(wH)):
    if wH[i] - wH[i - 1] > 1e-6:
        groups.append((start, i))
        start = i
groups.append((start, len(wH)))
mu = np.inf
for (a, bnd) in groups:
    Vg = vH[:, a:bnd]
    W = Vg.T @ Ms @ Vg
    W = (W + W.T) / 2
    lam = np.linalg.eigvalsh(W)
    mu = min(mu, lam[0])
print(f"   mu_min(N=8) = {mu:.6f}  (user's cited value 0.219907 / '0.220')")
print("\nSUMMARY: the executor's 'M-overlap 0.033-0.147' was computed on K-compression")
print("eigenvectors, where it is identically 0 (K is M's kernel). The intended quantity")
print("is mu_min(N) = min_E lambda_min(P_{V_E} M P_{V_E}) over H_XXX eigenstates --")
print("which is strictly positive at N=4..8 (basis-independent quantitative margin equivalent to T-MISMATCH; r3.4).")
