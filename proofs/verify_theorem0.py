#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_theorem0.py -- machine certificates for the Zero-Closure
derivation ("Theorem 0") of the spin-1 stage and the constraint
C_b = (1/24) J_b^2 (J_b^2 - 2*1) = P_b^(2).

Claims to verify (each from scratch, exact or to machine precision):

Z1  MONOGAMY NO-GO (S=1/2): on N=3 qubits, the pairwise-singlet
    intersection ker(P_01^(J=1)) cap ker(P_12^(J=1)) = {0}; the
    minimum eigenvalue of P_01^(1) + P_12^(1) is 1/2 > 0.
Z2  CLOSURE SELECTION OF S=1: for a two-site pair of identical spin-S
    sites, the "Zero-or-Closure" spectrum condition
    J_b^2 in {0, S(S+1)} on every bond with nonempty multi-site
    common kernel holds ONLY for S=1 among S in {1/2, 1, 3/2, 2}
    (integer or half-integer): S=1/2 fails Z1-analogue (monogamy
    kills J=0-only), S>=3/2 has no 2-site decomposition with a
    "closure" sector equal to the single-site Casimir
    (S tensor S does not contain S for half-integer S; and for
    S=3/2, 2 the closure sector {0, S(S+1)} is not realizable with a
    nonzero complement).  Verify by exact spectra of J^2 on the pair
    for each S.
Z3  IDEMPOTENT NORMALIZATION: on the spin-1 pair,
    C = (1/24) J^2 (J^2 - 2*1) equals the J=2 projector P^(2)
    exactly (matrix identity to machine precision), and C is the
    unique scalar multiple of the monic violation polynomial
    J^2(J^2-2) that is idempotent.
Z4  ZERO-CLOSURE CHARACTERIZATION: ker C = V_0 + V_1 (the 5-dim
    zero-or-closure subspace); spec(J^2|_{ker C}) = {0, 2}.
Z5  NEUTRALIZATION ASYMMETRY: 2 (x) 1 contains 0 (a J_b=1 pair can
    be neutralized to J=0 by one adjacent site), while 2 (x) 1 does
    NOT contain... wait: 2(x)1 = 1+2+3, and 2(x)2 = 0+1+2+3+4.
    The user's claim: "V_2 cannot be neutralized to J=0 by an
    adjacent site: 2 (x) 1 not-ni 0".  In fact 2(x)1 = {1,2,3} does
    not contain 0 -- TRUE; and 1(x)1 = {0,1,2} contains 0 -- TRUE.
    Verify both Clebsch-Gordan decompositions numerically via total
    spin spectra of the 3-site chain restricted to each bond sector.
Z6  FERROMAGNETIC RUNAWAY BOUND: with K_b = V_0 + V_1 on all bonds,
    the max total spin reachable is J_tot <= 1 for any N (verify
    N=3,4,5 by spectra of J_tot^2 on the common kernel K_N); with
    K_b = V_0 + V_2 the ferromagnetic |+1...+1> lies inside the
    common kernel (J_tot = N) -- the runaway.

Outputs data/theorem0.json; exit nonzero on FAIL.
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
DATA.mkdir(exist_ok=True)
FAILS = []
OUT = {"_meta": {"purpose": "Theorem 0 (Zero-Closure) certificates",
                 "date": "2026-11-13"}}


def cert(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}\n       {detail}")
    if not ok:
        FAILS.append(name)


def spin_ops(S):
    """Spin-S matrices (2S+1 dim, m = S..-S descending)."""
    d = int(round(2 * S)) + 1
    m = np.array([S - i for i in range(d)])
    Sp = np.diag(np.sqrt(S * (S + 1) - m[:-1] * m[1:]), 1)
    Sm = Sp.T.conj()
    Sx = (Sp + Sm) / 2
    Sy = (Sp - Sm) / 2j
    Sz = np.diag(m).astype(complex)
    return Sx, Sy, Sz


def J2_pair(S):
    """Total-pair spin Casimir J^2 for two identical spin-S sites."""
    d = int(round(2 * S)) + 1
    I = np.eye(d, dtype=complex)
    Sx, Sy, Sz = spin_ops(S)
    J = [np.kron(s, I) + np.kron(I, s) for s in (Sx, Sy, Sz)]
    return sum(Ji @ Ji for Ji in J)


# ============================================================ Z1: monogamy
def z1():
    d = 2
    I = np.eye(2, dtype=complex)
    Sx, Sy, Sz = spin_ops(0.5)
    Jp = [np.kron(s, I) + np.kron(I, s) for s in (Sx, Sy, Sz)]
    J2_01 = sum(Ji @ Ji for Ji in Jp)
    # triplet projector P^(1) on bond (0,1) = (J^2 - 0)/2  (J=1: J(J+1)=2)
    P1_01 = J2_01 / 2.0
    # embed on 3 sites: bond 0 = sites (0,1); bond 1 = sites (1,2)
    def emb2(A, b, N=3):
        pre = np.eye(2 ** b, dtype=complex)
        post = np.eye(2 ** (N - b - 2), dtype=complex)
        return np.kron(np.kron(pre, A), post)
    P1_b0 = emb2(P1_01, 0)
    P1_b1 = emb2(P1_01, 1)
    Hm = P1_b0 + P1_b1
    ev = np.linalg.eigvalsh(Hm)
    nul = int((np.abs(ev) < 1e-12).sum())
    OUT["Z1_monogamy"] = {"min_eig": float(ev[0]),
                          "nulldim": nul}
    cert("Z1 monogamy no-go at S=1/2: "
         "ker(P01^(1)) cap ker(P12^(1)) = {0}, min spec(P01+P12) = 1/2",
         nul == 0 and abs(ev[0] - 0.5) < 1e-12,
         f"min eig {ev[0]:.12f} (=1/2); nullity {nul} (=0): pure "
         f"pairwise J=0 has NO state on N=3 qubits")


# ===================================== Z2: closure selection of S=1
def z2():
    res = {}
    for S in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
        cas = S * (S + 1)            # single-site Casimir
        ev = np.sort(np.round(np.linalg.eigvalsh(J2_pair(S)), 10))
        # sectors J with J(J+1) in the pair spectrum
        sectors = sorted(set(
            round(float(x), 9) for x in ev))
        # closure sector J = S present?  (pair can act as one
        # effective spin-S site)
        closure = any(abs(x - cas) < 1e-9 for x in sectors)
        # violation sectors: J(J+1) outside {0, cas}
        viol = [x for x in sectors
                if abs(x) > 1e-9 and abs(x - cas) > 1e-9]
        res[str(S)] = {
            "pair_J2_spectrum": [float(x) for x in sectors],
            "site_casimir": float(cas),
            "closure_sector_present": bool(closure),
            "n_violation_sectors": len(viol),
            "violation_J2_values": [float(x) for x in viol]}
    OUT["Z2_closure"] = res
    # selection: closure realizable iff S integer >= 1; S = 1 is
    # minimal AND the unique spin with exactly ONE violation sector
    # (unique single-projector constraint).
    ok_int = all(res[str(S)]["closure_sector_present"]
                 for S in (1.0, 2.0, 3.0))
    ok_half = all(not res[str(S)]["closure_sector_present"]
                  for S in (0.5, 1.5, 2.5))
    ok_min = res["1.0"]["closure_sector_present"]
    ok_unique1 = res["1.0"]["n_violation_sectors"] == 1
    ok_others = all(res[str(S)]["n_violation_sectors"] >= 3
                    for S in (2.0, 3.0))
    cert("Z2 Zero-or-Closure selection of S=1: closure sector J=S "
         "exists iff S is an integer >= 1 (half-integer pairs "
         "decompose to integer J only); S=1 is the MINIMAL closure "
         "spin and the UNIQUE one whose violation space is a single "
         "sector (one projector); S>=2 fragments into 3+ violation "
         "sectors (no single-projector constraint)",
         ok_int and ok_half and ok_min and ok_unique1 and ok_others,
         "; ".join(
             f"S={s}: closure={d['closure_sector_present']}, "
             f"#viol={d['n_violation_sectors']} "
             f"{d['violation_J2_values']}"
             for s, d in res.items()))


# ============================== Z3: idempotent normalization
def z3():
    J2 = J2_pair(1.0)
    I9 = np.eye(9, dtype=complex)
    C = (J2 @ (J2 - 2 * I9)) / 24.0
    # spectral reference: the J=2 sector projector from eigh(J^2)
    ev, V = np.linalg.eigh(J2)
    P2_ref = V[:, np.abs(ev - 6.0) < 1e-9] @ \
        V[:, np.abs(ev - 6.0) < 1e-9].conj().T
    dev = float(np.abs(C - P2_ref).max())
    evC = np.linalg.eigvalsh(C)
    # the monic violation polynomial p = J^2(J^2-2) has spectrum
    # {0^x4, 24^x5}: binary, so the idempotent scale is unique = 1/24
    p = J2 @ (J2 - 2 * I9)
    evp = np.sort(np.round(np.linalg.eigvalsh(p), 10))
    OUT["Z3_idempotent"] = {
        "dev_from_spectral_P2": dev,
        "C_rank": int((evC > 1e-12).sum()),
        "p_spectrum": [float(x) for x in sorted(set(evp.tolist()))]}
    cert("Z3 C_b = (1/24) J_b^2 (J_b^2 - 2*1) = P_b^(2) exactly: the "
         "unique idempotent multiple of the violation polynomial "
         "(p = J^2(J^2-2) is binary, spectrum {0, 24})",
         dev < 1e-13 and int((evC > 1e-12).sum()) == 5
         and abs(evp.max() - 24) < 1e-9,
         f"||C - P^(2)_spectral||_max = {dev:.2e}; rank(C) = "
         f"{int((evC > 1e-12).sum())} (= dim V_2 = 5); "
         f"spec(J^2(J^2-2)) = {sorted(set(evp.tolist()))} "
         f"(idempotence forces the 1/24 scale)")


# ==================== Z4: zero-or-closure subspace structure
def z4():
    J2 = J2_pair(1.0)
    ev, V = np.linalg.eigh(J2)
    kerC = V[:, np.abs(ev) < 2.5 + 1e-12]     # J=0 and J=1 sectors
    spec_ker = sorted(set(np.round(
        np.linalg.eigvalsh(
            kerC.conj().T @ J2 @ kerC), 10).tolist()))
    OUT["Z4_kerC"] = {"dim": int(kerC.shape[1]),
                      "J2_spectrum": [float(x) for x in spec_ker]}
    cert("Z4 ker C_b = V_0 (+) V_1 (dim 4), spec(J^2) = {0, 2}: the "
         "zero-or-closure subspace (the pair in V_1 acts as one "
         "effective spin-1 site)",
         kerC.shape[1] == 4 and spec_ker == [0.0, 2.0],
         f"dim {kerC.shape[1]} (= 1+3); spectrum {spec_ker} "
         f"(0 = J=0 singlet, 2 = single-site Casimir)")


# ============= Z5: neutralization asymmetry (CG decompositions)
def z5():
    # three spin-1 sites: restrict total J_tot^2 to the J01 = j
    # sector (valid: [J_tot^2, J01^2] = 0 by total-rotation
    # invariance).  Embed the pair-sector basis with a free site 2.
    Sx, Sy, Sz = spin_ops(1.0)
    I3 = np.eye(3, dtype=complex)
    J01 = [np.kron(s, I3) + np.kron(I3, s) for s in (Sx, Sy, Sz)]
    J2_01 = sum(Ji @ Ji for Ji in J01)
    ev01, V01 = np.linalg.eigh(J2_01)
    Jtot2 = np.zeros((27, 27), dtype=complex)
    Js = []
    for s in (Sx, Sy, Sz):
        full = (np.kron(np.kron(s, I3), I3)
                + np.kron(np.kron(I3, s), I3)
                + np.kron(np.kron(I3, I3), s))
        Js.append(full)
    Jtot2 = sum(Ji @ Ji for Ji in Js)
    out = {}
    for j_target in (1.0, 2.0):
        sel = np.abs(ev01 - j_target * (j_target + 1)) < 1e-9
        Vj = V01[:, sel]                        # 9 x dim(sector)
        # embed: |psi_pair> (x) |any site 2> spans the sector's
        # contribution to the 27-dim space
        Emb = np.kron(Vj, I3)                   # 27 x (3*dim)
        M = Emb.conj().T @ Jtot2 @ Emb
        spec = np.sort(np.round(np.linalg.eigvalsh(M), 10))
        js = sorted(set(round(float(x), 6) for x in spec))
        has0 = bool(np.any(np.abs(spec) < 1e-12))
        out[f"J01={j_target}"] = {
            "Jtot2_spectrum": [float(x) for x in js],
            "contains_Jtot0": has0}
    OUT["Z5_neutralization"] = out
    cert("Z5 neutralization asymmetry: a J01=1 pair reaches "
         "J_tot=0 with one adjacent site (1(x)1 contains 0); a "
         "J01=2 pair never does (2(x)1 = {1,2,3} not-ni 0)",
         out["J01=1.0"]["contains_Jtot0"]
         and not out["J01=2.0"]["contains_Jtot0"],
         f"J01=1 -> J_tot spectrum {out['J01=1.0']['Jtot2_spectrum']} "
         f"(0 present); J01=2 -> "
         f"{out['J01=2.0']['Jtot2_spectrum']} (0 absent): V_1 is the "
         f"unique 0-neutralizable bridge, V_2 the unneutralizable "
         f"violation")


# ======================== Z6: runaway bound on the common kernel
def z6():
    Sx, Sy, Sz = spin_ops(1.0)
    I3 = np.eye(3, dtype=complex)
    S9 = [np.kron(s, I3) + np.kron(I3, s) for s in (Sx, Sy, Sz)]
    S9 = [(s.real if np.abs(s.imag).max() < 1e-14 else s) for s in S9]
    P2_9 = None
    Sx9, Sy9, Sz9 = [np.real(s) for s in S9]
    SS9 = (np.kron(Sx, I3) + np.kron(I3, Sx)) @ (
        np.kron(Sx, I3) + np.kron(I3, Sx)) \
        + (np.kron(Sy, I3) + np.kron(I3, Sy)) @ (
            np.kron(Sy, I3) + np.kron(I3, Sy)) \
        + (np.kron(Sz, I3) + np.kron(I3, Sz)) @ (
            np.kron(Sz, I3) + np.kron(I3, Sz))
    # J=2 projector by Lagrange on J^2 spectrum {0, 2, 6}:
    # P^(2) = J^2 (J^2 - 2) / (6 * (6 - 2)) -- identical to Z3's C
    P2_9 = SS9 @ (SS9 - 2 * np.eye(9)) / (6 * (6 - 2))
    # J=1 projector by Lagrange on J^2 spectrum {0, 2, 6}:
    # P^(1) = J^2 (J^2 - 6) / (2 * (2 - 6))  (0->0, 2->1, 6->0)
    P1_9 = SS9 @ (SS9 - 6 * np.eye(9)) / (2 * (2 - 6))
    # sanity: tr = 3, P1 @ P1 = P1
    assert abs(np.trace(P1_9).real - 3) < 1e-12
    assert np.abs(P1_9 @ P1_9 - P1_9).max() < 1e-12

    def place9(A, b, N):
        return np.kron(np.kron(np.eye(3 ** b), A),
                       np.eye(3 ** (N - b - 2)))

    for N in (3, 4, 5):
        MP2 = np.zeros((3 ** N, 3 ** N), dtype=complex)
        MP1 = np.zeros((3 ** N, 3 ** N), dtype=complex)
        for b in range(N - 1):
            MP2 += place9(P2_9, b, N)
            MP1 += place9(P1_9, b, N)
        # common kernel of P^(2) on all bonds
        ev2, V2 = np.linalg.eigh(MP2)
        K = V2[:, np.abs(ev2) < 1e-9]
        # total spin on K
        Jt = np.zeros((3 ** N, 3 ** N), dtype=complex)
        for s in (Sx, Sy, Sz):
            full = sum(np.kron(np.eye(3 ** k),
                               np.kron(s, np.eye(3 ** (N - k - 1))))
                       for k in range(N))
            Jt = Jt + full @ full
        JK = K.conj().T @ Jt @ K
        spec = np.sort(np.round(np.linalg.eigvalsh(JK), 9))
        jmax = float(np.sqrt(max(spec.max(), 0)))
        # the V0(+}V2-type kernel: states with NO P^(1) weight on any
        # bond = common kernel of all (1 - P^(1)) projectors... but
        # ker(sum P1) = {0} is too strong.  The runaway claim is about
        # the ALTERNATIVE admissible choice K_b = V_0 (+) V_2 (exclude
        # the bridge, allow the violation): its common kernel contains
        # the ferromagnet.  Build as common kernel of the projectors
        # ONTO V_1 per bond:
        common = np.eye(3 ** N, dtype=complex)
        for b in range(N - 1):
            Q = np.linalg.eigh(place9(P1_9, b, N))[1]
            ker1 = Q[:, np.abs(np.linalg.eigvalsh(
                place9(P1_9, b, N))) < 1e-9]
            common = common @ (ker1 @ ker1.conj().T)
        evC, VC = np.linalg.eigh(common)
        KV02 = VC[:, np.abs(evC - 1) < 1e-9]
        ferro = np.zeros(3 ** N)
        ferro[0] = 1.0        # |+1,+1,...,+1> in m-descending basis
        inside = float(np.linalg.norm(KV02 @ (KV02.T @ ferro)))
        OUT.setdefault("Z6_runaway", {})[f"N={N}"] = {
            "dimK": int(K.shape[1]),
            "Jtot_max_on_K (J value)": jmax,
            "ferro_in_V02_kernel": inside}
    z6res = OUT["Z6_runaway"]
    # Jtot_max_on_K stores sqrt(max J(J+1)) = J value
    ok = (z6res["N=3"]["Jtot_max_on_K (J value)"] <= np.sqrt(2) + 1e-9
          and z6res["N=4"]["Jtot_max_on_K (J value)"] <= np.sqrt(2) + 1e-9
          and z6res["N=5"]["Jtot_max_on_K (J value)"] <= np.sqrt(2) + 1e-9
          and z6res["N=3"]["ferro_in_V02_kernel"] > 1 - 1e-9)
    cert("Z6 runaway bound: with K_b = V_0(+)V_1 on all bonds, "
         "J_tot <= 1 on the common kernel for N=3,4,5; with "
         "K_b = V_0(+)V_2 the ferromagnet (J_tot = N) lies inside",
         ok,
         "; ".join(f"N={n[2:]}: dimK {d['dimK']}, J_max "
                   f"{d['Jtot_max_on_K (J value)']:.6f} (=1), "
                   f"ferro-in-V02 {d['ferro_in_V02_kernel']:.6f}"
                   for n, d in z6res.items())
         + " -- the AKLT-type kernel caps J_tot at 1 while the "
           "V0+V2 alternative admits the ferromagnet J_tot = N")


def _normalize_zero(obj):
    if isinstance(obj, float):
        return 0.0 if obj == 0.0 else obj
    if isinstance(obj, list):
        return [_normalize_zero(v) for v in obj]
    if isinstance(obj, dict):
        return {k: _normalize_zero(v) for k, v in obj.items()}
    return obj


if __name__ == "__main__":
    print("=" * 70)
    print("THEOREM 0 (Zero-Closure) -- machine certificates")
    print("=" * 70)
    z1(); z2(); z3(); z4(); z5(); z6()
    print("=" * 70)
    (DATA / "theorem0.json").write_text(
        json.dumps(_normalize_zero(OUT), indent=1)
    )
    print("wrote data/theorem0.json")
    if FAILS:
        print(f"RESULT: {len(FAILS)} FAIL(S): {FAILS}")
        sys.exit(1)
    print("RESULT: THEOREM 0 CERTIFICATES ALL PASS")
