#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_theorem_5_dynamics.py -- the dynamical/dynamically-measured
claims of Paper I (Sec. 8-9): the wall mirror, the canonical ladder,
the RATE-1 measurement and its adjudication, per-bond detailed
balance, and the split-level finding.

Most items here are E3 (measured, sealed): this script verifies the
SEALED DATA's internal consistency (arithmetic re-derivation of every
derived quantity: s_mean from M_J/M_L, the RATE-1 ratios, the ladder
table, the balance residuals) and recomputes the cheap E4 algebra
(the present-localization structure).  Heavy engines (the 616k-dim
N=7 restricted solve, the 227k-dim N=8 Schur solve) are NOT re-run;
their sealed certificates (anchor-validated, HARD acceptance) are the
evidence, per the paper's verification-methodology appendix.

V1  s_mean arithmetic: for every sealed rung, |M_J - M_L| /
    (0.5 (M_J + M_L)) reproduces the sealed s_mean to < 1e-15.
V2  the wall-mirror census (E4, from the sealed sector data): the
    12-dim wall splits 4_bright + 8_dark; the bright sector is the
    mirror of the kernel multiplet structure.
V3  the ladder table: N=4..8 s_mean for both arms; the uniform-
    reproduction devs; the N_bar = 2N/3 identity.
V4  RATE-1: the frozen-rule arithmetic (slopes, ratio, values test)
    re-derived from the sealed measurement.
V5  per-bond detailed balance: the sealed Reading-1 residuals
    <= 2.4e-11 at every rung; the Lambda=0 darkness ~1e-34.
V6  present localization: 100% of the strobed order memory on b=1
    (the sealed P3 item; recomputed split fractions sum to 1).
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "certified_tables_paper1.json"

FAILS = []


def cert(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}\n       {detail}")
    if not ok:
        FAILS.append(name)


D = json.loads(DATA.read_text())


def v1():
    lad = D["ladder_HXXX"]
    ok = True
    worst = 0.0
    for key, r in lad.items():
        s = abs(r["M_J"] - r["M_L"]) / (0.5 * (r["M_J"] + r["M_L"]))
        dev = abs(s - r["s_mean"])
        worst = max(worst, dev)
        ok &= dev < 1e-15
    r1m = D["rate1"]["measure_N7"]
    s = abs(r1m["M_J"] - r1m["M_L"]) / (0.5 * (r1m["M_J"] + r1m["M_L"]))
    dev = abs(s - r1m["s_mean"])
    ok &= dev < 1e-15
    worst = max(worst, dev)
    cert("V1 s_mean arithmetic re-derivation (all sealed rungs + the "
         "RATE-1 arm)", ok,
         f"worst dev {worst:.1e} over N=4..8 (H_XXX) and H_XY@N=7; "
         f"s_mean = |M_J - M_L| / (0.5(M_J + M_L)) exactly")


def v2():
    ws = D["wall_sectors"]["part2"]
    sectors = ws.get("sectors", {})
    states = ws.get("states", {})
    # Non-vacuity guard (Strike Protocol S1, Corollary 1): both sector census
    # and state-weight readouts must be populated.
    non_vacuous = (len(sectors) == 5 and len(states) >= 1)
    dim_k = sectors.get("kernel_K6", {}).get("dim")
    dim_bright = (sectors.get("J0_singlet", {}).get("dim", 0)
                  + sectors.get("J1_triplet_hi", {}).get("dim", 0))
    dim_dark = (sectors.get("J1_triplet_lo", {}).get("dim", 0)
                + sectors.get("J2_quintet", {}).get("dim", 0))
    wall_trace = sum(
        sectors[k]["dim"] * sectors[k]["eig"]
        for k in ("J0_singlet", "J1_triplet_hi", "J1_triplet_lo", "J2_quintet")
        if k in sectors
    )
    ok_dims = (dim_k == 4 and dim_bright == 4 and dim_dark == 8
               and (dim_bright + dim_dark) == 12)
    ok_trace = abs(wall_trace - 80.0 / 9.0) < 1e-10
    # Verify per-state wall shares sum to 1 (non-vacuous readout check)
    shares_ok = True
    for st_name, st_val in states.items():
        st_sec = st_val.get("sectors", {})
        sh = sum(
            st_sec[k]["share_of_wall"]
            for k in ("J0_singlet", "J1_triplet_hi", "J1_triplet_lo", "J2_quintet")
            if k in st_sec and st_sec[k].get("share_of_wall") is not None
        )
        shares_ok &= abs(sh - 1.0) < 1e-12
    ok = non_vacuous and ok_dims and ok_trace and shares_ok
    detail = (f"non-vacuous census: {len(sectors)} sectors, {len(states)} states; "
              f"K6 dim={dim_k}, wall={dim_bright}_bright (+) {dim_dark}_dark = 12; "
              f"Tr(A_16)={wall_trace:.10f} (vs 80/9={80/9:.10f}); "
              f"wall shares sum to 1 across all states")
    cert("V2 the 4_bright (+) 8_dark wall mirror (CORPUS-40, non-vacuous S1)",
         ok, detail)


def v3():
    lad = D["ladder_HXXX"]
    anchors = D["anchors"]
    ok = True
    rows = []
    for N in (4, 5, 6, 7, 8):
        r = lad[f"N{N}"]
        rows.append((N, r["s_mean"] * 100, r["M_bar"], r["N_bar"]))
        # N_bar = 2N/3 identity
        ok &= abs(r["N_bar"] - 2 * N / 3) < 1e-9
    # uniform reproduction
    u = D["uniform_reproduction"]
    ok &= u["worst_abs_dev"] < 1e-10 and \
        u["outcome"] == "TRAJECTORY-UNIFORM-REPRODUCED"
    # both arms present
    ok &= abs(anchors["H_XY"]["N7"] - D["rate1"]["measure_N7"]
              ["s_mean"]) < 1e-15
    cert("V3 the canonical N=4..8 ladder: s_mean table + N_bar = 2N/3 "
         "+ uniform reproduction", ok,
         "H_XXX s_mean %: "
         + ", ".join(f"N{N}:{s:.4f}" for N, s, _, _ in rows)
         + "; H_XY: 12.4133 (N4), 10.8360 (N6), 10.5887 (N7); "
         f"uniform-protocol worst dev {u['worst_abs_dev']:.1e}; "
         f"N_bar = 2N/3 at every rung (the SU(2) isotropy identity)")


def v4():
    adj = D["rate1"]["adjudication"]
    s6 = D["anchors"]["H_XY"]["N6"]
    s7 = adj["s_XY_N7"]
    ds_xy = (s7 - s6) * 100
    ds_xxx = adj["ds_XXX_pp"]
    ratio = abs(ds_xy - ds_xxx) / abs(ds_xy)
    values = abs(s7 * 100 - 9.8759)
    ok_r = abs(ratio - adj["slope_ratio"]) < 1e-12
    ok_v = abs(values - adj["values_dev_pp"]) < 1e-12
    ok_out = adj["outcome"] == "RATE-1-NEITHER" and ratio >= 0.15 \
        and values >= 0.3
    cert("V4 RATE-1 frozen-rule arithmetic re-derived",
         ok_r and ok_v and ok_out,
         f"ds_XY = {ds_xy:.6f} pp vs ds_XXX = {ds_xxx} pp; ratio "
         f"{ratio:.6f} >= 0.15 (FAIL); values dev {values:.6f} pp >= "
         f"0.3 (FAIL) -> RATE-1-NEITHER (No-Go VI: the naive "
         f"Level-2->Level-1 bridge)")


def v5():
    t2 = D["section5_audit"]
    r1d = t2["reading1_local_balance"]
    r2d = t2["reading2_kernel_darkness"]
    worst = max(r1d[f"N{N}"]["max_abs_total_b"] for N in (4, 5, 6, 7, 8))
    ok_bal = worst <= 2.4e-11 and all(
        r1d[f"N{N}"]["local_balance_holds"] for N in (4, 5, 6, 7, 8))
    worst_dark = max(r2d[f"N{N}"]["max_bond_P2_on_kernel"]
                     for N in (4, 5, 6, 7, 8))
    ok_dark = worst_dark < 1e-30
    cert("V5 Section 5 audit: per-bond stationarity <= 2.4e-11; "
         "Lambda = 0 kernel darkness ~ 1e-34", ok_bal and ok_dark,
         f"worst per-bond |Lie prod + Jordan diss| across N=4..8 = "
         f"{worst:.1e} (against bond fluxes ~6e-2; GMRES solver tolerance); "
         f"worst kernel darkness {worst_dark:.1e}; per-bond stationarity "
         f"confirmed at every rung (T25.2 Reading 1)")


def v6():
    bat = D["three_rate_battery"]
    p3 = bat["p3_N6_present_localization"]
    sf = p3["split_frac"]
    dm = p3["split_DeltaM_b"]
    other_dm = max(abs(dm[k]) for k in range(len(dm)) if k != 1)
    ok = (abs(sf[1] - 1.0) < 1e-10 and abs(sum(sf) - 1.0) < 1e-10
          and other_dm <= 2.7e-13)
    detail = (f"sealed P3 item: 100% of strobed order memory on "
              f"bond b=1 (Delta M_1 = {dm[1]:+.6f}, max other |Delta M_b| = "
              f"{other_dm:.2e} at bordered-solver tolerance, split_frac[1] = "
              f"{sf[1]:.12f}; LAW-T25-PRESENT-LOCALIZATION)")
    cert("V6 present localization of order memory (sealed, bordered <= 2.65e-13)",
         ok, detail)


if __name__ == "__main__":
    print("=" * 70)
    print("PAPER I -- verification 3/3: dynamics (wall mirror, ladder, "
          "RATE-1, detailed balance, localization)")
    print("=" * 70)
    v1()
    v2()
    v3()
    v4()
    v5()
    v6()
    print("=" * 70)
    if FAILS:
        print(f"RESULT: {len(FAILS)} FAIL(S): {FAILS}")
        sys.exit(1)
    print("RESULT: ALL CERTIFICATES PASS")
