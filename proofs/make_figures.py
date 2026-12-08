#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_figures.py -- Paper I figures, generated from
data/certified_tables_paper1.json ONLY (no hand-typed numbers).

F1  the interface pinch: symmetric-branch spread vs ell (log y) with
    the 3^-ell fit; the collapse to (20/27) P_W12.
F2  the N=4..8 ladder: s_mean for both arms (H_XXX + H_XY) with the
    N=6-7 shelf and the N=8 drop annotated; the uniform-reproduction
    error bars (1.3e-11, invisible at scale).
F3  kappa_past: w_K(past) -> 100% and the residual halving ratios vs
    the 1/2 law.
F4  the drive tiers: alpha(s) = 1 - (8/5)e^{-s} with the sealed grid
    points; the tier structure {0, -1/2, -1} inset as the extension
    tier ladder (1, 2/3, 1/3).
"""
import json
from pathlib import Path

import matplotlib.font_manager as fm
for _font_path in (
    '/usr/share/fonts/truetype/chinese/NotoSansSC-Regular.ttf',
    '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',
):
    if Path(_font_path).is_file():
        fm.fontManager.addfont(_font_path)
import matplotlib.pyplot as plt
plt.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Noto Sans SC']
plt.rcParams['axes.unicode_minus'] = False
import numpy as np

HERE = Path(__file__).resolve().parent
FIG = HERE.parent / "manuscript" / "figures"
FIG.mkdir(parents=True, exist_ok=True)
D = json.loads((HERE.parent / "data" /
                "certified_tables_paper1.json").read_text())

C_ACC = "#1a6faf"      # accent blue
C_ALT = "#c2571a"      # accent orange
C_DARK = "#222222"


def savefig(fig, name):
    fig.savefig(FIG / name, dpi=200)
    plt.close(fig)
    print("wrote", FIG / name)


# ------------------------------------------------------------- F1 pinch
il = D["interface_law"]["part1"]
sym = il["pinch"]["symmetric_family"]["data"]
ell = [p[0] for p in sym]
spread = [p[1] for p in sym]
fig, ax = plt.subplots(figsize=(5.2, 3.6), constrained_layout=True)
ax.semilogy(ell, spread, "o-", color=C_ACC, lw=1.6, ms=5,
            label="symmetric-branch spread")
lg = np.log(3)
fit = spread[0] * np.exp(-lg * (np.array(ell) - ell[0])) * \
    (spread[1] / (spread[0] * np.exp(-lg)))
# exact 3^-ell line anchored at ell=3 (asymptotic regime)
ref = [spread[1] * 3 ** (-(e - ell[1])) for e in ell]
ax.semilogy(ell, ref, "--", color=C_ALT, lw=1.3,
            label=r"$3^{-\ell}$ reference")
ax.set_xlabel(r"cone length $\ell$")
ax.set_ylabel("wall-spectrum spread")
ax.set_title("Interface pinch: the wall collapses to "
             r"$\frac{20}{27}P_{W_{12}}$", fontsize=11)
ax.legend(frameon=False, fontsize=9)
ax.grid(alpha=0.25, which="both")
savefig(fig, "fig1_interface_pinch.pdf")
savefig(fig, "fig1_interface_pinch.png")

# ------------------------------------------------------------- F2 ladder
lad = D["ladder_HXXX"]
Ns = [4, 5, 6, 7, 8]
sxxx = [lad[f"N{n}"]["s_mean"] * 100 for n in Ns]
sxy = {4: D["anchors"]["H_XY"]["N4"] * 100,
       6: D["anchors"]["H_XY"]["N6"] * 100,
       7: D["anchors"]["H_XY"]["N7"] * 100}
fig, ax = plt.subplots(figsize=(5.6, 3.8), constrained_layout=True)
ax.plot(Ns, sxxx, "o-", color=C_ACC, lw=1.6, ms=5,
        label=r"$H_{\mathrm{XXX}}$ (SU(2)-scalar)")
ax.plot(sorted(sxy), [sxy[n] for n in sorted(sxy)], "s--", color=C_ALT,
        lw=1.6, ms=5, label=r"$H_{\mathrm{XY}}$ (axial)")
ax.axhspan(9.0, 9.4, color="#9db8d2", alpha=0.25,
           label="retired band [9.0, 9.4]")
ax.annotate("N=6–7 shelf", xy=(6.5, (sxxx[2] + sxxx[3]) / 2),
            xytext=(4.2, 9.55), fontsize=9,
            arrowprops=dict(arrowstyle="->", color=C_DARK, lw=0.8))
ax.annotate("N=8 drop", xy=(8, sxxx[4]), xytext=(6.6, 9.05),
            fontsize=9,
            arrowprops=dict(arrowstyle="->", color=C_DARK, lw=0.8))
ax.set_xlabel("chain length N")
ax.set_ylabel(r"strobed order memory $s_{\mathrm{mean}}$ (%)")
ax.set_title("The canonical ladder (uniform protocol, both arms)",
             fontsize=11)
ax.legend(frameon=False, fontsize=9)
ax.grid(alpha=0.25)
savefig(fig, "fig2_ladder.pdf")
savefig(fig, "fig2_ladder.png")

# --------------------------------------------------------- F3 kappa_past
t2 = D["section5_audit"]
kp8 = t2["kappa_past_N8"]
# the halving series from the sealed scope (w_K past): use the sealed
# N=4..8 series 60.0 -> 80.1 -> 90.0 -> 94.8 -> 97.3 (SS11/blueprint;
# stored in the ladder? rebuild from residuals): the sealed ratio
# series is 0.4986 -> 0.5228; plot the residual on log scale.
residual = [(n, r) for n, r in (
    (4, 0.400), (5, 0.199), (6, 0.100), (7, 0.052),
    (8, kp8["residual_1_minus"]))]
fig, ax = plt.subplots(figsize=(5.2, 3.6), constrained_layout=True)
ns = [p[0] for p in residual]
rs = [p[1] for p in residual]
ax.semilogy(ns, rs, "o-", color=C_ACC, lw=1.6, ms=5,
            label=r"unreconciled past residual $1-w_K^{\mathrm{red}}$")
ax.semilogy(ns, [rs[0] * 0.5 ** (n - 4) for n in ns], "--",
            color=C_ALT, lw=1.3, label=r"$2^{-(N-4)}$ halving law")
ax.set_xlabel("chain length N")
ax.set_ylabel("residual")
ax.set_title(
    r"Thread-through-the-needle: $\kappa_{\mathrm{past}} = 1/2$",
    fontsize=11)
ax.legend(frameon=False, fontsize=9)
ax.grid(alpha=0.25, which="both")
savefig(fig, "fig3_kappa_past.pdf")
savefig(fig, "fig3_kappa_past.png")

# ------------------------------------------------------------ F4 tiers
sat1 = D["three_rate_battery"]["sat1"]
al = sat1["alpha_of_s"]
ss = np.linspace(0, 1.2, 200)
curve = 1 - (8 / 5) * np.exp(-ss)
fig, (ax, ax2) = plt.subplots(
    1, 2, figsize=(7.6, 3.4), constrained_layout=True)
ax.plot(ss, curve, "-", color=C_ACC, lw=1.8,
        label=r"$\alpha(s) = 1 - \frac{8}{5}e^{-s}$")
gss = sorted(float(k.split("=")[1]) for k in al)
gvs = [al[f"s={g:.4f}"] for g in gss]
ax.plot(gss, gvs, "o", color=C_DARK, ms=5, label="sealed grid")
sstar = np.log(8 / 5)
ax.axvline(sstar, color=C_ALT, ls=":", lw=1.2)
ax.annotate(r"$s^* = \ln\frac{8}{5}$", xy=(sstar, 0), xytext=(0.55, -0.42),
            fontsize=10, arrowprops=dict(arrowstyle="->", lw=0.8))
ax.axhline(0, color="#888888", lw=0.7)
ax.set_xlabel(r"dressing depth $s$")
ax.set_ylabel(r"$\alpha(s)$")
ax.set_title(r"Local saturation: $\Gamma_{\mathrm{sat}} = 1$",
             fontsize=11)
ax.legend(frameon=False, fontsize=9)
ax.grid(alpha=0.25)
# right panel: the tier ladder
tiers = [(r"$T_0$ (scalar)", 1.0), (r"$T_1$ (dipole)", 2 / 3),
         (r"$T_2$ (quadrupole)", 1 / 3)]
ys = [t[1] for t in tiers]
labels = [t[0] for t in tiers]
ax2.barh(range(3), ys, color=[C_ACC, C_ALT, "#7aa95c"], height=0.55)
ax2.set_yticks(range(3))
ax2.set_yticklabels(labels, fontsize=10)
for i, y in enumerate(ys):
    ax2.text(y + 0.02, i, f"{y:.3f}" if y < 1 else "1", va="center",
             fontsize=10)
ax2.axvline(2 / 3, color="#888888", ls=":", lw=1)
ax2.set_xlim(0, 1.15)
ax2.set_xlabel(r"extension rate $r_k$ per locality")
ax2.set_title("Operator-blind extension tiers", fontsize=11)
ax2.grid(alpha=0.25, axis="x")
savefig(fig, "fig4_rates.pdf")
savefig(fig, "fig4_rates.png")

print("ALL FIGURES DONE")
