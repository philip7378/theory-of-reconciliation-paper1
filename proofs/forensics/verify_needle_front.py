#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_needle_front.py -- [HISTORICAL R2 FORENSIC EXHIBIT -- NOT A
CERTIFIED VERIFICATION SCRIPT]

IMPORTANT (r3.1 / Issue #2): This script is deliberately preserved verbatim in
its r2 jump-assembly form (`ssp.kron(L, L.getH())` instead of row-major
`L (x) conj(L)`, deviation 0.509 at N=3) as a forensic exhibit of the r2
conjugation defect documented in Paper I Sec. 2 / App. A and
PAPER_CLAIM_REGISTER.md. Certified r3 needle trajectories live in
`philip7378/artifacts-/r3_needle/results/`.

Original r2 pure-Link-1 needle tests: does a spillover front propagate under
D_cov3 ALONE (H_T = 0), and does its attenuation match the rate
ladder (kappa_past ~ 1/2)?

Three geometries (per the exchange):

A  POINT-DEFECT: bonds 1..N-2 in K_{N-1} (VBS kernel on sites
   1..N-1), bond 0 violated (P_0^(2) applied to the kernel state,
   renormalized).  Expect (if front picture holds): M_b(t) peaks
   sequentially in b; I_b = int M_b dt attenuates ~ 1/2 per bond.

B  DOMAIN WALL: left half in K_{N/2}, right half maximally mixed.
   The interesting propagation is INTO the reconciled half (the
   trap the exchange flags): M_{b_*-d}(t) > 0 arrives only via
   spillover.

C  MOVING NEEDLE: start unreconciled; at stage K activate bonds
   0..K-1 (bond K-1 = needle).  Travelling-wave profile at the
   needle; past-decay ratio M_0/M_1.

Engine: sparse Lindblad superoperator on vec(rho) (row-major; r2 forensic
`L (x) L^dag` assembly), evolution by expm_multiply; observables Tr(P_b rho).

N = 6 (729-dim vec: dense is fine), N = 7, 8 sparse.
gamma = 0.25 throughout (matching OUT['_meta']['gamma'] and
lindblad_superop default).  Outputs data/needle_front.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as ssp
import scipy.sparse.linalg as spla

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import t10b_lib as T10          # integer VBS bases (standalone in proofs/)

DATA = HERE.parent / "data"
DATA.mkdir(exist_ok=True)
OUT = {"_meta": {"purpose": "pure-Link-1 needle front tests",
                 "date": "2026-11-13", "H_T": 0, "gamma": 0.25}}

# ---- spin-1 machinery (float)
Sp = np.sqrt(2) * np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]],
                           dtype=complex)
Sm = Sp.T
Sx = (Sp + Sm) / 2
Sy = (Sp - Sm) / 2j
Sz = np.diag([1, 0, -1]).astype(complex)
I3 = np.eye(3, dtype=complex)
I9 = np.eye(9, dtype=complex)
# total bond spin Casimir J^2 = (S1 + S2)^2, eigs {0, 2, 6}
J2 = sum((np.kron(s, I3) + np.kron(I3, s)) @ (np.kron(s, I3) + np.kron(I3, s))
         for s in (Sx, Sy, Sz))
P2 = J2 @ (J2 - 2 * I9) / (6 * (6 - 2))     # J=2 projector (= C_b)
P1 = J2 @ (J2 - 6 * I9) / (2 * (2 - 6))     # J=1 projector
assert abs(np.trace(P2).real - 5) < 1e-12
assert abs(np.trace(P1).real - 3) < 1e-12
Xs = [np.kron(s, I3) - np.kron(I3, s) for s in (Sx, Sy, Sz)]
Ls9 = [(1 / np.sqrt(2)) * (I9 - P2) @ X @ P2 for X in Xs]


def emb(A, b, N):
    return np.kron(np.kron(np.eye(3 ** b, dtype=complex), A),
                   np.eye(3 ** (N - b - 2), dtype=complex))


_trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))


def lindblad_superop(N, bonds=None, gamma=0.25):
    """Sparse superoperator of sum_{b in bonds} D_cov3,b on vec(rho).

    Historical r2 forensic note (PAPER_CLAIM_REGISTER.md L345-L360,
    manuscript/sec10_claims.tex:64): ssp.kron(L, L.getH()) below is
    deliberately preserved so this r2 script reproduces data/needle_front_N6.json
    verbatim (row-major vec requires L.conj(), used in t10b_lib.py and r3_needle/).
    """
    if bonds is None:
        bonds = range(N - 1)
    D = 3 ** N
    DD = D * D
    I_D = ssp.identity(D, format="csr", dtype=complex)
    Lsup = ssp.csr_matrix((DD, DD), dtype=complex)
    for b in bonds:
        for L9 in Ls9:
            L = ssp.csr_matrix(emb(L9, b, N))
            LL = (L.getH() @ L).tocsr()
            Lsup = Lsup + gamma * (
                ssp.kron(L, L.getH(), format="csr")
                - 0.5 * ssp.kron(I_D, LL.T, format="csr")
                - 0.5 * ssp.kron(LL, I_D, format="csr"))
    return Lsup.tocsr()


def kernel_projector(ell, sites, N):
    """Dense projector onto K_ell = common kernel of P_b^(2) on the
    ell consecutive sites starting at 'sites', embedded in N.
    Built directly from the constraint nullspace (exact; no library
    basis needed)."""
    # local burden operator on the ell-site block
    Mb = np.zeros((3 ** ell, 3 ** ell), dtype=complex)
    I_ell = np.eye(3 ** ell, dtype=complex)
    for b in range(ell - 1):
        pre = np.eye(3 ** b, dtype=complex)
        post = np.eye(3 ** (ell - b - 2), dtype=complex)
        Mb += np.kron(np.kron(pre, P2), post)
    ev, V = np.linalg.eigh(Mb)
    Kloc = V[:, np.abs(ev) < 1e-10]
    pre = np.eye(3 ** sites, dtype=complex)
    post = np.eye(3 ** (N - sites - ell), dtype=complex)
    return np.kron(np.kron(pre, Kloc @ Kloc.conj().T), post)


_PROP_CACHE = {}


def propagator(Lsup, dt):
    """e^{dt*Lsup}: DENSE for vec-dim <= 20000 (N<=4: 6561, 215MB ok
    at N=5: 59049 dense is 27GB -- no), SPARSE for larger.  For
    sparse we return a callable stepping via expm_multiply on the
    plain sparse matrix (works: scipy's bug is only in the
    LinearOperator.H path)."""
    key = (id(Lsup), dt)
    if key not in _PROP_CACHE:
        n = Lsup.shape[0]
        if n <= 2000:
            import scipy.linalg as sla
            _PROP_CACHE[key] = sla.expm(dt * Lsup.toarray())
        else:
            _PROP_CACHE[key] = ("sparse", Lsup, dt)
    return _PROP_CACHE[key]


def _apply_prop(U, v):
    if isinstance(U, tuple) and U[0] == "sparse":
        _, A, dt = U
        return spla.expm_multiply(dt * A, v)
    return U @ v


def evolve(Lsup, rho0, tmax, dt=0.05, sample=None):
    """Yield (t, rho) pairs; step with e^{dt*L} via _apply_prop."""
    D = int(round(np.sqrt(Lsup.shape[0])))
    U = propagator(Lsup, dt)
    v = rho0.reshape(D * D)
    t = 0.0
    yield t, v.reshape(D, D)
    while t < tmax - 1e-12:
        v = _apply_prop(U, v)
        t += dt
        if t > tmax - 1e-12:
            t = tmax
        if sample is None or abs((t / sample) - round(t / sample)) < 1e-9 \
           or t >= tmax - 1e-12:
            yield t, v.reshape(D, D)


def bond_burdens(rho, N):
    return [float(np.real(np.trace(emb(P2, b, N) @ rho)))
            for b in range(N - 1)]


def run_A(N=6, tmax=120.0):
    """Point-defect needle: bonds 1..N-2 in K_{N-1} (sites 1..N-1),
    bond 0 violated."""
    print(f"--- A: point defect, N={N} ---")
    # kernel on sites 1..N-1
    Pk = kernel_projector(N - 1, 1, N)
    # violated state = measurement postulate: measure P_0^(2) on the
    # kernel state, postselect the violation outcome -> P0 Pk P0 / Tr
    P0 = emb(P2, 0, N)
    M = P0 @ Pk @ P0
    tr = float(np.trace(M).real)
    rho0 = M / tr
    b0 = bond_burdens(rho0, N)
    print(f"  initial burdens: {np.round(b0, 6)}")
    Lsup = lindblad_superop(N)
    # fine sampling for peaks; coarse for integral
    prof = []
    for t, rho in evolve(Lsup, rho0, tmax, dt=1.0, sample=2.0):
        prof.append((t, bond_burdens(rho, N)))
    ts = np.array([p[0] for p in prof])
    Bs = np.array([p[1] for p in prof])       # (T, N-1)
    # integrated burden per bond (trapezoid)
    I_b = _trapz(Bs, ts, axis=0)
    # peak arrival
    t_peak = [float(ts[np.argmax(Bs[:, b])]) for b in range(N - 1)]
    M_peak = [float(Bs[:, b].max()) for b in range(N - 1)]
    ratios = [float(I_b[b] / I_b[b - 1]) for b in range(1, N - 1)]
    delays = [float(t_peak[b] - t_peak[b - 1]) for b in range(1, N - 1)]
    print(f"  I_b: {np.round(I_b, 6)}")
    print(f"  step ratios: {np.round(ratios, 4)}")
    print(f"  peak times: {np.round(t_peak, 2)}, delays {np.round(delays, 2)}")
    OUT[f"A_point_defect_N{N}"] = {
        "initial_burdens": b0,
        "I_b": [float(x) for x in I_b],
        "step_ratios": ratios,
        "t_peak": t_peak, "delays": delays,
        "M_peak": M_peak,
        "M_final": [float(x) for x in Bs[-1]]}
    return ratios, delays


def run_B(N=6, tmax=120.0):
    """Domain wall: left half (sites 0..N/2-1) in K_{N/2}, right half
    maximally mixed.  Front propagates INTO the reconciled half."""
    print(f"--- B: domain wall, N={N} ---")
    h = N // 2
    Pk = kernel_projector(h, 0, N)
    # right half maximally mixed on sites h..N-1
    rhoR = np.eye(3 ** (N - h), dtype=complex) / (3 ** (N - h))
    # measurement-prepared: project the left half onto K_h
    rho0 = Pk @ np.kron(np.eye(3 ** h, dtype=complex), rhoR) @ Pk
    rho0 = 0.5 * (rho0 + rho0.conj().T)
    rho0 = rho0 / np.trace(rho0).real
    b0 = bond_burdens(rho0, N)
    print(f"  initial burdens: {np.round(b0, 6)}")
    Lsup = lindblad_superop(N)
    prof = []
    for t, rho in evolve(Lsup, rho0, tmax, dt=1.0, sample=2.0):
        prof.append((t, bond_burdens(rho, N)))
    ts = np.array([p[0] for p in prof])
    Bs = np.array([p[1] for p in prof])
    I_b = _trapz(Bs, ts, axis=0)
    bstar = h - 1        # interface bond
    # attenuation INTO the reconciled half: d = 1, 2, ...
    res_d = []
    for d in range(1, h):
        res_d.append({
            "d": d, "bond": bstar - d,
            "peak": float(Bs[:, bstar - d].max()),
            "t_peak": float(ts[np.argmax(Bs[:, bstar - d])]),
            "I": float(I_b[bstar - d])})
    print(f"  I_b: {np.round(I_b, 6)}")
    for r in res_d:
        print(f"  into-past d={r['d']}: peak {r['peak']:.6f} at "
              f"t={r['t_peak']:.2f}, I={r['I']:.6f}")
    OUT[f"B_domain_wall_N{N}"] = {
        "initial_burdens": b0,
        "interface_bond": bstar,
        "I_b": [float(x) for x in I_b],
        "into_past": res_d,
        "I_ratio_d1_d0": float(I_b[bstar - 1] / I_b[bstar]),
        "I_ratio_d2_d1": float(I_b[bstar - 2] / I_b[bstar - 1])
        if h >= 3 else None}


def run_C(N=6, t_feed=6.0):
    """Moving needle: stage K activates bonds 0..K-1."""
    print(f"--- C: moving needle, N={N} ---")
    D = 3 ** N
    rho = np.eye(D, dtype=complex) / D
    stages = []
    for K in range(1, N):
        Lsup = lindblad_superop(N, bonds=range(K))
        U = propagator(Lsup, 1.0)
        v = rho.reshape(D * D)
        t = 0.0
        while t < t_feed - 1e-12:
            v = _apply_prop(U, v)
            t += 0.25
        rho = v.reshape(D, D)
        rho = rho / np.trace(rho).real
        b = bond_burdens(rho, N)
        stages.append({"K": K, "profile": b})
        print(f"  stage K={K}: {np.round(b, 5)}")
    # past-decay ratios across stages
    ratios = [stages[k]["profile"][0] / stages[k]["profile"][1]
              for k in range(1, len(stages))
              if stages[k]["profile"][1] > 1e-12]
    OUT[f"C_moving_needle_N{N}"] = {
        "t_feed": t_feed, "stages": stages,
        "past_decay_M0_over_M1": [float(x) for x in ratios]}


def save(N):
    (DATA / f"needle_front_N{N}.json").write_text(
        json.dumps(OUT, indent=1))
    print(f"wrote data/needle_front_N{N}.json")


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    which = sys.argv[2] if len(sys.argv) > 2 else "ABC"
    if "A" in which:
        run_A(N); save(N)
    if "B" in which:
        run_B(N); save(N)
    if "C" in which:
        run_C(N); save(N)
