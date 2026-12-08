#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gen_macros.py -- generate manuscript/numbers.tex from
data/certified_tables_paper1.json: every number cited in the paper is
a LaTeX macro generated from the sealed data (the no-hand-typed-numbers
rule of PAPER_CLAIM_REGISTER.md)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = json.loads((HERE.parent / "data" /
                "certified_tables_paper1.json").read_text())
OUT = HERE.parent / "manuscript" / "numbers.tex"
WORD = {4: 'Nfour', 5: 'Nfive', 6: 'Nsix', 7: 'Nseven', 8: 'Neight'}


def f(v, nd=10):
    return f"{v:.{nd}f}" if isinstance(v, (int, float)) else str(v)


L = ["% AUTO-GENERATED from data/certified_tables_paper1.json",
     "% (artifacts @ ef05ca1) -- DO NOT EDIT BY HAND", ""]

# ladder
lad = D["ladder_HXXX"]
L.append("% ---- the canonical ladder (H_XXX) ----")
for n in (4, 5, 6, 7, 8):
    r = lad[f"N{n}"]
    L.append(f"\\newcommand{{\\ladderSmean{WORD[n]}}}{{{f(r['s_mean']*100, 4)}}}")
    L.append(f"\\newcommand{{\\ladderMbar{WORD[n]}}}{{{f(r['M_bar'], 6)}}}")
    L.append(f"\\newcommand{{\\ladderWK{WORD[n]}}}{{{f(r['w_K'], 4)}}}")
    L.append("\\newcommand{\\dSchur" + WORD[n] + "}{"
             + f"{r['d_Schur']:,}".replace(",", "{,}") + "}")
L.append("")

# anchors / arms
a = D["anchors"]
L.append("% ---- the two arms ----")
L.append(f"\\newcommand{{\\xySmeanNfour}}{{{f(a['H_XY']['N4']*100, 4)}}}")
L.append(f"\\newcommand{{\\xySmeanNsix}}{{{f(a['H_XY']['N6']*100, 4)}}}")
L.append(f"\\newcommand{{\\xySmeanNseven}}{{{f(a['H_XY']['N7']*100, 4)}}}")
L.append("")

# RATE-1
adj = D["rate1"]["adjudication"]
val = D["rate1"]["validate_N6"]
L.append("% ---- RATE-1 ----")
L.append(f"\\newcommand{{\\rateSlopeRatio}}{{{f(adj['slope_ratio'], 4)}}}")
L.append(f"\\newcommand{{\\rateValuesDev}}{{{f(adj['values_dev_pp'], 4)}}}")
L.append(f"\\newcommand{{\\rateDsXY}}{{{f(adj['ds_XY_pp'], 4)}}}")
L.append(f"\\newcommand{{\\rateDsXXX}}{{{f(adj['ds_XXX_pp'], 4)}}}")
L.append(f"\\newcommand{{\\rateValDevSci}}{{4.6\\times 10^{{-13}}}}"
         if abs(val["dev"] - 4.57e-13) < 1e-15 else
         f"\\newcommand{{\\rateValDevSci}}{{{val['dev']:.2e}}}")
L.append(f"\\newcommand{{\\xyStaticMbar}}{{{f(D['rate1']['static_N7']['M_bar'], 6)}}}")
L.append("")

# uniform
u = D["uniform_reproduction"]
L.append("% ---- uniform reproduction ----")
L.append(f"\\newcommand{{\\uniformWorstDev}}{{{u['worst_abs_dev']:.1e}}}".
         replace("e-11", "\\times 10^{-11}"))
L.append("")

# battery
b = D["three_rate_battery"]
L.append("% ---- Three-Rate battery ----")
L.append(f"\\newcommand{{\\satOneDev}}{{{b['sat1']['H(sstar)_minus_Hland']:.1e}}}"
         .replace("e-16", "\\times 10^{-16}"))
L.append(f"\\newcommand{{\\satSstar}}{{{f(b['sat1']['sstar'], 6)}}}")
L.append(f"\\newcommand{{\\growthAthreeDev}}{{{b['a3']['dev']:.1e}}}".
         replace("e-16", "\\times 10^{-16}"))
rk = b["rank"]
L.append(f"\\newcommand{{\\wallRankLadder}}{{{rk['cumulative_ladder']}}}")
L.append("")

# universality
un = D["three_rate_universality"]
L.append("% ---- universality (SS7) ----")
L.append(f"\\newcommand{{\\univChecks}}{{{un['n_checks']}}}")
L.append("")

# section 5
t2 = D["section5_audit"]
worst_bal = max(t2["reading1_local_balance"][f"N{N}"]["max_abs_total_b"]
                for N in (4, 5, 6, 7, 8))
worst_dark = max(t2["reading2_kernel_darkness"][f"N{N}"]
                 ["max_bond_P2_on_kernel"] for N in (4, 5, 6, 7, 8))
L.append("% ---- Section 5 audit ----")
L.append(f"\\newcommand{{\\balanceWorst}}{{{worst_bal:.1e}}}".
         replace("e-11", "\\times 10^{-11}"))
L.append(f"\\newcommand{{\\darknessWorst}}{{{worst_dark:.1e}}}".
         replace("e-34", "\\times 10^{-34}"))
kp = t2["kappa_past_N8"]
L.append(f"\\newcommand{{\\kpastRatioNsevenEight}}{{{f(kp['ratio_vs_N7'], 4)}}}")
L.append(f"\\newcommand{{\\kpastWKeight}}{{{f(kp['w_K_3site']*100, 2)}}}")
L.append("")

# interface law
il = D["interface_law"]["part1"]
L.append("% ---- interface law ----")
L.append(f"\\newcommand{{\\ifPairs}}{{{il['universal_law_summary']['pairs_total']}}}")
pinch = il["pinch"]["symmetric_family"]["data"]
L.append(f"\\newcommand{{\\pinchSpreadEllTwo}}{{{f(pinch[0][1], 4)}}}")
L.append(f"\\newcommand{{\\pinchSpreadEllSeven}}{{{f(pinch[-1][1], 4)}}}")
n_irr = sum(1 for p in il["pairs"].values() if p.get("J1_irrational"))
L.append(f"\\newcommand{{\\ifIrrationalPairs}}{{{n_irr}}}")
L.append("")

# localization
p3 = b["p3_N6_present_localization"]
L.append("% ---- present localization ----")
if isinstance(p3, dict):
    sf = p3.get("split_frac", [])
    if len(sf) >= 2:
        L.append(f"\\newcommand{{\\localFracBone}}{{{f(sf[1]*100, 10)}}}")
    dm = p3.get("split_DeltaM_b", [])
    if len(dm) >= 2:
        L.append(f"\\newcommand{{\\localDeltaMone}}{{{f(dm[1], 6)}}}")
L.append("")

OUT.write_text("\n".join(L) + "\n")
print(f"wrote {OUT} ({len(L)} lines)")
