# The Theory of Reconciliation — Part I: Canonical Errata, Scope Clarifications & Audit Disposition Ledger (`PART1_ERRATA.md`)

**Series:** *The Theory of Reconciliation — Part I: Algebraic Reconciliation* (Papers I–V)  
**Author:** Philip D. Efiong ([ORCID: 0009-0001-8613-7969](https://orcid.org/0009-0001-8613-7969))  
**Date / Version:** December 2026 — Canonical Errata v1.0 (synced across Papers I–V; corresponds to **Paper I `v1.0.0` [frozen]** and **Papers II–V `Revision v2.2`**)  
**Archival DOIs Covered:**
- **Paper I (`v1.0.0`, frozen under No-Retrofit):** [`10.5281/zenodo.24982546`](https://doi.org/10.5281/zenodo.24982546) — [`theory-of-reconciliation-paper1`](https://github.com/philip7378/theory-of-reconciliation-paper1)
- **Paper II (`Rev. v2.2` / `v1.1.0` + `PR-G` Companion):** [`10.5281/zenodo.25509558`](https://doi.org/10.5281/zenodo.25509558) *(superseding `v1.0.0`: `10.5281/zenodo.25139844`)* — [`theory-of-reconciliation-paper2`](https://github.com/philip7378/theory-of-reconciliation-paper2)
- **Paper III (`Rev. v2.2` / `v1.1.0` + `PR-P3-EXT` Companion):** [`10.5281/zenodo.25509617`](https://doi.org/10.5281/zenodo.25509617) *(superseding `v1.0.0`: `10.5281/zenodo.25290741`)* — [`theory-of-reconciliation-paper3`](https://github.com/philip7378/theory-of-reconciliation-paper3)
- **Paper IV (`Rev. v2.2` / `v1.1.0` + `PR-P4-EXT` Companion):** [`10.5281/zenodo.25509674`](https://doi.org/10.5281/zenodo.25509674) *(superseding `v1.0.0`: `10.5281/zenodo.25370521`)* — [`theory-of-reconciliation-paper4`](https://github.com/philip7378/theory-of-reconciliation-paper4)
- **Paper V (`Rev. v2.2` / `v1.1.0` + `PR-P5-EXT` Companion):** [`10.5281/zenodo.25509692`](https://doi.org/10.5281/zenodo.25509692) *(superseding `v1.0.0`: `10.5281/zenodo.25394331`)* — [`theory-of-reconciliation-paper5`](https://github.com/philip7378/theory-of-reconciliation-paper5)

---

## Governance Policy: Strict Hybrid No-Retrofit Discipline

Following a multi-auditor post-publication forensic audit of Part I, every finding was independently adjudicated against the LaTeX sources, compiled PDFs, SHA-256-locked JSON archives, and clean-room recomputations: **27 unique actionable items** (`T1-1`–`T1-7`, `T2-1`–`T2-10`, `T3-1`–`T3-10`) were confirmed, and **24 unique external claims** (`R-1`–`R-24`) were definitively refuted as PDF OCR/text-extraction artifacts or auditor script bugs.

To maintain strict archival provenance under Part I's **No-Retrofit discipline**:

1. **Paper I `v1.0.0` remains byte-for-byte frozen.** Neither `manuscript/main.pdf`, `proofs/leak_closed_form.pdf`, their LaTeX sources, nor Paper I's 14 certified JSON datasets are silently edited. All Paper I corrections and scope clarifications (`T1-1`, `T2-1`, `T2-5`, `T2-6`, `T3-2`, `T3-5`, `T3-9`) are governed authoritatively by this document, linked prominently from Paper I's `README.md`.
2. **All locked pre-registrations and sealed result JSONs remain byte-for-byte immutable.** In particular, `PreRegistration_Grounding_Paper_I_Inputs.md`, `PreRegistration_PR_P3_EXT.md`, `PREREGISTRATION_PAPER4.md`, `PreRegistration_PR_P4_EXT.md`, `PreRegistration_PR_P5_EXT.md`, `data/paper5_archive/r14_p5p4/r14b_results.json`, and `data/pr_p5_ext_e5_results.json` are never altered. Historical predictions and legacy entries are annotated forward-only below and in the manuscripts; new post-audit computations (such as Paper V's complete-orbit `P5-E5a` census) live in separate additive runner/certificate files.
3. **Papers II–V are updated directly to `Revision v2.2`** with every confirmed fix, proof-scope tightening, and scholarly clarification applied cleanly, and rebuilt PDFs verified against the unchanged original verification suites plus additive post-audit checks.

---

## Method-Split Evidence Legend

Across Part I (`E4`/`E3`/`E2`/`E0`), the evidential grades separate four distinct verification methods:

| Method Class | Grade | Meaning & Scope |
| :--- | :---: | :--- |
| **Analytic All-$N$ / All-Graph** | `E4` | Closed-form algebraic or operator proofs holding for every finite $N$ or every finite graph $G$ (e.g., spin-1 Zero-Closure, Universal Graph First Law, $\mathbb{Z}_2$ Drive-Parity, Spin-Drain Lemma, No-Go XIV, No-Go XV, burden-invisible commutant mode theorem). |
| **Finite-Cell Exact-Rational** | `E4` | Machine-exact symbolic proofs over $\mathbb{Q}$ or $\mathbb{Q}(\sqrt{2})$ on explicit finite cells (e.g., $K_4$ NESS $\bar{M}=221/127$, `P4-D1` BCH coefficients, `PR-G` 3-site identities). |
| **Float64 / Sparse Numerical** | `E3` | High-precision numerical diagonalization, GMRES, RK4, or MCWF certificates on specific finite graphs ($N\le 12$, residual $10^{-16}\text{--}10^{-12}$); strictly finite-size unless paired with an `E4` theorem. |
| **Empirical Finite-Size Fit** | `E3` / `E2` | Multi-$N$ scaling regressions or deterministic parsimony scores (e.g., Hurvich–Tsai $\mathrm{AIC}_c$ on $\lambda_N$); asymptotic $N\to\infty$ continuation remains open (`E2`/`E0`). |

---

## 1. Critical & High Quantitative / Algebraic Corrections (`T1-1`–`T1-7`)

### `T1-1` (CRITICAL — Cross-Paper): Non-Trace-Preserving Displayed Master Equation
- **Affected Locations:**
  - **Paper I `v1.0.0` (frozen; governed by this erratum):** §6 (`manuscript/sec6_nogo4.tex`, lines 6–8).
  - **Paper II `Rev. v2.1` (fixed in `Rev. v2.2`):** §4.1 (`manuscript/paper2.tex`, lines 1087–1089).
- **Published Text:** Displays the master equation in effective-Hamiltonian form as
  $$i\dot{\rho} = [H_{\mathrm{eff}}, \rho] + i\gamma\sum_{b,q} L_{b,q}\rho L_{b,q}^\dagger, \qquad H_{\mathrm{eff}} = H - \tfrac{i}{2}\gamma\hat{M}.$$
- **Defect:** Because $H_{\mathrm{eff}}$ is non-Hermitian ($H_{\mathrm{eff}}^\dagger = H + \tfrac{i}{2}\gamma\hat{M}$), the commutator $[H_{\mathrm{eff}},\rho]$ yields $-\tfrac{i}{2}\gamma[\hat{M},\rho]$ instead of the anti-Hermitian anticommutator $-\tfrac{i}{2}\gamma\{\hat{M},\rho\}$, giving $\frac{d}{dt}\operatorname{Tr}\rho = +\gamma\operatorname{Tr}(\hat{M}\rho) \neq 0$ off the kernel.
- **Correction:** The trace-preserving GKSL generator in effective-Hamiltonian form is
  $$i\dot{\rho} = H_{\mathrm{eff}}\rho - \rho H_{\mathrm{eff}}^\dagger + i\gamma\sum_{b,q} L_{b,q}\rho L_{b,q}^\dagger, \qquad H_{\mathrm{eff}} = H - \tfrac{i}{2}\gamma\hat{M},$$
  equivalently $\dot{\rho} = -i[H,\rho] + \gamma\sum_{b,q}\bigl(L_{b,q}\rho L_{b,q}^\dagger - \tfrac{1}{2}\{L_{b,q}^\dagger L_{b,q},\rho\}\bigr)$.
- **Impact on Computations:** **Zero.** Every numerical solver, symbolic script, and certified dataset across Papers I–V implements the correct trace-preserving GKSL anticommutator ($\operatorname{Tr}\dot{\rho} = 0$ to machine precision).

---

### `T1-5` (MEDIUM-HIGH): False Converse Quantifier in Theorem II.1 and `PR-G` Theorem 1
- **Affected Locations:** Paper II §2.2 (`manuscript/paper2.tex`, line 585) and Paper II Companion §2 (`companion/paper2_grounding_proofs.tex`, lines 106–111) — **fixed in Paper II `Rev. v2.2`**.
- **Defect:** The `v2.1` theorem statement asserted that an embedded spin-factor locality space $J_D = \mathbb{R}\mathbf{1}\oplus V_D \subset \mathcal{A}_{\mathrm{sa}}$ satisfies non-abelian Jordan–Lie Co-Closure *"iff $D_{\mathrm{loc}} = 3$"*. While $D_{\mathrm{loc}} = 3$ is necessary for co-closure (the forward direction and $D\neq 3$ elimination proof are exact), the converse for an *arbitrary* $D=3$ spin-factor embedding is false.
- **Explicit Counterexample:** Inside $\mathcal{A} = M_2(\mathbb{C}) \oplus M_2(\mathbb{C})$, take $e_1 = (\sigma_x,\sigma_x)$, $e_2 = (\sigma_y,\sigma_y)$, $e_3 = (\sigma_z,-\sigma_z)$. Then $\{e_a, e_b\} = 2\delta_{ab}\mathbf{1}$ holds identically, yet $\tfrac{1}{2i}[e_1,e_2] = (\sigma_z,\sigma_z) \notin \operatorname{span}\{e_1,e_2,e_3\}$ (orthogonal leak $= 2.0$ in Frobenius norm).
- **Corrected Statement (`Rev. v2.2`):** *"Inside an associative unital $*$-algebra $\mathcal{A}$ ($\mathbf{1}\neq 0$), a non-abelian Jordan–Lie co-closed spin-factor realization $J_D = \mathbb{R}\mathbf{1}\oplus V_D \subset \mathcal{A}_{\mathrm{sa}}$ exists if and only if $D_{\mathrm{loc}} = 3$; every such co-closed realization has definite scalar handedness ($e_1 e_2 = \pm i e_3$) and generates $\mathrm{Alg}_{\mathbb{C}}(J_3) \cong M_2(\mathbb{C})$ with $J_3 \cong H_2(\mathbb{C})$."*

---

### `T1-2` (HIGH — Cross-Paper & Pre-Registration Annotation): Defect D7 Determinant Contradiction (`-1/3` vs. `+7/27`)
- **Affected Locations:**
  - **Paper II `Rev. v2.1` (fixed in `Rev. v2.2`):** §5.3 (`manuscript/paper2.tex`, lines 1601–1602) wrote `Defect D7 (det T = -1/3)`.
  - **Locked Paper V Pre-Registration (immutable; annotated here, NOT edited):** `PreRegistration_PR_P5_EXT.md`, line 68, carried the historical pre-execution hypothesis `det T_cov3 = -1/3`.
  - **Paper V `Rev. v2.1`/`v2.2` (authoritative exact certificate):** §4 (`manuscript/sec4.tex`, lines 107–114) and Companion Proposition (`companion/paper5_ext_proofs.tex`, lines 312–320).
- **Resolution:**
  - The $-1/3$ value is the triple-degenerate virtual-triplet eigenvalue of the static 1D AKLT double-layer transfer matrix $T_{\mathrm{AKLT}} = \operatorname{diag}(1, -\tfrac{1}{3}, -\tfrac{1}{3}, -\tfrac{1}{3})$ (whose 4D determinant is $-\tfrac{1}{27}$).
  - The certified single-bond `cov3` dynamical contraction determinants in Paper V `P5-E4a` are exact over $\mathbb{Q}$:
    $$\operatorname{Tr}\mathcal{D}_b = -45 \implies \det e^{t\mathcal{D}_b} = e^{-45t} < 1 \quad (t > 0), \qquad \det T_{\mathrm{spin}} = \frac{7}{27} \in (0,1).$$
  - **What survives in Defect D7:** The physical conclusion of Defect D7 is completely intact — the single-bond `cov3` channel is strictly non-unimodular and volume-contracting, blocking any naive unimodular Lorentz-boost / rapidity identification (`E0`). Paper II `Rev. v2.2` updates §5.3 to cite $\det e^{t\mathcal{D}_b} = e^{-45t}$ and $\det T_{\mathrm{spin}} = 7/27$; `PreRegistration_PR_P5_EXT.md` line 68 is retained verbatim as the historical pre-registration record and annotated in Paper V's errata ledger.

---

### `T1-3` (HIGH): Propagation of Adjudication Correction 13 ($\sqrt{3}$ Factor) to Paper V §6.1 (`r14` Minimal-Twist Baseline)
- **Affected Locations:** Paper V §6.1 (`manuscript/sec2.tex`, lines 55–60), Correction 13 ledger (`manuscript/sec4.tex`, line 317), and `manuscript/generate_numbers.py` — **fixed in Paper V `Rev. v2.2`** while keeping sealed `data/paper5_archive/r14_p5p4/r14b_results.json` untouched.
- **Defect:** Adjudication Correction 13 diagnosed that the legacy `TRI_7` static ground-state ($J=1$, $2J+1=3$) operator amplitude $S_{\mathrm{op}}$ was inflated by $\sqrt{3}$ (`0.361923210250 = \sqrt{3} \times 0.208956462864`, residual `5.00e-16`), while driven `R1` (`S_op = 0.666268440`) was unaffected. Paper V `v2.1` corrected §6.4 (`r16` canonical polar connection), but §6.1 still pulled the legacy unnormalized `r14` minimal-twist GS deficit (`0.8715`) and GS/R1 ratio shift (`3.4106`) from `r14b_results.json`.
- **Verified Trace-1 Correction (derived from raw `S_met` and `S_op / sqrt(3)` in `generate_numbers.py`):**
  - `r14` minimal-twist GS max deficit: **`0.9258`** (`0.925782` on Face 2; `0.923548` on Faces 1 & 3) — superseding the archived/superseded legacy `r14` value `0.8715`.
  - `r14` minimal-twist GS/R1 $S_{\mathrm{met}}/S_{\mathrm{op}}$ ratio shift: **`5.9073`** (`5.907299`) — superseding the archived/superseded legacy `r14` value `3.4106`.
  - *(Note: Paper V §6.1 quotes no `r14b` torsion-free GS deficit numbers; the `r14` `LC-REJECT` verdict strengthens under trace-1 normalization.)*
- **Archived Provenance:** Legacy `0.8715` and `3.4106` are explicitly labeled *archived/superseded* alongside the trace-1 values in Paper V `Rev. v2.2`, and the updated macro count is synchronized in lockstep across Table 5 Dim 1, Appendix C, `README.md`, and `proofs/verify_paper5_core.py`.

---

### `T1-4` (HIGH): Omitted Winning Vertex Orbit (`v=3`) in Paper V `P5-E5a` (`house_N5`)
- **Affected Locations:** Paper V §8 (`manuscript/sec4.tex`, lines 187–195) and Companion Table 9 (`companion/paper5_ext_proofs.tex`, lines 484–518) — **fixed in Paper V `Rev. v2.2`** via a separate additive post-audit runner/certificate (`proofs/full_runs/pr_p5_ext_e5a_full_orbits.py` + `data/pr_p5_ext_e5a_full_orbits.json`), leaving sealed `proofs/full_runs/pr_p5_ext_e5_growth_cohom.py` and `data/pr_p5_ext_e5_results.json` untouched.
- **Defect:** On `house_N5` (vertices: roof `v=0` [$z=2$], shoulders `v=1,2` [$z=3$], square base `v=3,4` [$z=2$]), the sealed `P5-E5a` runner tested only `v=0` vs. `v=1`, omitting the distinct $z=2$ orbit `v=3` (and similarly omitting the second $z=3$ orbit `v=1` on `corner_wedge_5v`). Because `v=0` lost to `v=1` in `static_lambda0` (`Δλ_0 = +0.281599` vs. `+0.233399`, margin `-0.048200`), Paper V `v2.1` reported `14/15` and interpreted `house_N5` as a static-vs-dynamic reversal where statics favored $z=4$.
- **Exact Full-Orbit Audit Results (verified to $<10^{-14}$):**
  - On **`house_N5`**, attaching a fresh leaf to the omitted square-base orbit **`v=3` ($z=2\to 3$)** beats `v=1` ($z=3\to 4$) in **all 5/5 regimes**, including `static_lambda0`:
    - `static_lambda0`: $\Delta\lambda_0(v{=}3) = +0.131723$ vs. $\Delta\lambda_0(v{=}1) = +0.233399$ (margin **`+0.101676`**; $\lambda_0 = 0.608700$ vs. $0.710376$).
    - `pure_H0`: margin **`+0.163986`**; `global_H_XXX` ($r=1$): margin **`+0.147696`**; `H_sand_native` ($r=1$): margin **`+0.207939`**; `zero_param_LJ_kraus`: margin **`+0.108996`**.
  - On **`corner_wedge_5v`**, attaching to the omitted $z=3\to 4$ orbit `v=1` is even costlier than `v=3` across all 5/5 regimes (margins `+0.143707` to `+0.179058` in favor of `v=0`).
- **Governance Disposition:**
  1. **`14/15`** is preserved as the sealed historical pre-registered pairwise comparison (`v=0` vs. `v=1` on `house_N5`).
  2. **`15/15`** is reported clearly as a **post-audit complete-orbit census** across all symmetry-distinct leaf-attachment orbits of the three tested seed cells and five regimes (not as the original blind run or a general all-graphs theorem).
  3. The claim that dynamics overturns a static $z=4$ `R5` optimum on `house_N5` is **withdrawn** as a statement about the global `R5` optimum (retained only as a factual description of the original two-vertex `v=0` vs. `v=1` comparison).

---

### `T1-6` (MEDIUM): Subspace Misidentification ($V_{J=3} \neq \operatorname{Sym}^3(\mathbb{C}^3)$) in Paper III
- **Affected Locations:** Paper III §2.1 & Appendix (`manuscript/paper3_body_sections.tex`, lines 60–63 and 749) — **fixed in Paper III `Rev. v2.2`**.
- **Defect:** Identified the 7-dimensional $J=3$ subspace of $(\mathbb{C}^3)^{\otimes 3}$ as $\operatorname{Sym}^3(\mathbb{C}^3)$, whereas $\dim\operatorname{Sym}^3(\mathbb{C}^3) = \binom{5}{3} = 10$ ($V_{J=3}^{(7)} \oplus V_{J=1}^{(3)}$).
- **Correction:** Replaced with the 7-dimensional traceless symmetric subspace $\operatorname{Sym}^3_0(\mathbb{C}^3)$ at all three occurrences.

---

### `T1-7` (MODERATE): Unpatched $K_4$ Pure-`cov3` Row in Paper III Companion Table 1
- **Affected Location:** Paper III Companion §2 Table 1 (`companion/paper3_ext_proofs.tex`, line 124) — **fixed in Paper III `Rev. v2.2`**.
- **Defect:** Printed bare $K_4$ pure-`cov3` NESS $\bar{M}$ as `1.666667` (the static ground-state floor $\lambda_0(K_4) = 5/3$) instead of the exact pure-`cov3` steady state $\bar{M}_{\mathrm{NESS}}(K_4) = 221/127 = 1.740157480\dots$ (already logged in Paper IV Companion §5).
- **Correction:** Updated Table 1 to `1.740157` (`221/127`) with an explanatory footnote citing Paper IV Companion §5 and distinguishing the static floor $5/3$ from the pure-`cov3` NESS $221/127$.

---

## 2. Proof-Scope, Reproducibility & Methodological Clarifications (`T2-1`–`T2-10`)

| ID | Target & Status | Confirmed Scope Issue & Authoritative Resolution |
| :--- | :--- | :--- |
| **`T2-1`** | **Paper I `v1.0.0`** (§4, `sec4_nogo2.tex:L73–75` — *governed here*) | **Theorem 3 uniqueness scope:** Because $\operatorname{Hom}_{\mathrm{SU}(2)}(V_2, V_1) \cong V_1 \oplus V_2 \oplus V_3$, higher-rank covariant intertwiners (rank-2 5-op family, rank-3 7-op family) satisfy both $\sum L^\dagger L = P^{(2)}$ and $\sum LL^\dagger = \tfrac{5}{3}P^{(1)}$ to $\le 3\times 10^{-15}$ yet yield distinct dissipators ($\|\mathcal{D}_2-\mathcal{D}_1\|_F = 3.6515$, $\|\mathcal{D}_3-\mathcal{D}_1\|_F = 3.4503$). Theorem 3's uniqueness is strictly scoped to the **1-body rank-1 dipole seed class** $X_q = (S_b - S_{b+1})_q$; the sentence *"no alternative bundling reproduces both sums"* is withdrawn. |
| **`T2-2`** | **Paper II `Rev. v2.2`** (§1.3, §5.2, §6 — `paper2.tex:L359, L1413–1415, L1897`) | **Theorem A sharp constant $L_*$:** Elementary positivity $0 < C(\rho) \preceq I_3$ proves uniform coercivity $g_\rho(\delta\rho,\delta\rho) \ge \|\delta C\|_F^2 + 2\|\delta m\|^2 > 0$ unconditionally (**E4**), and the elliptic-family resultant gives an exact analytic **upper bound** $L_* = 0.9938477924508754\dots$ on $\inf_{\rho\in\mathcal{M}_{\mathrm{full}}}\lambda_{\min}(g_\rho)$ (**E4** on the elliptic family). Because 10-start numerical BFGS does not establish a matching global lower bound over all of $\mathcal{M}_{\mathrm{full}}$, $L_*$ is labeled **"candidate global infimum over $\mathcal{M}_{\mathrm{full}}$, supported by numerical search"** (retiring "exact global infimum" phrasing). |
| **`T2-3`** | **Paper V `Rev. v2.2`** (§6.2–§6.4 `sec2.tex`, Comp. §4 `paper5_ext_proofs.tex`) | **Non-local degree-2 ($z=2$) vertex port completions:** Explicitly documents both non-adjacent port rules used in the sealed executors: (i) on `TRI_7`, corners $v\in\{4,5,6\}$ ($z=2$) use `ports = [1, 2, 3]`, completing the frame with the **3-hop antipodal** inner vertex (`dist(4,3) = dist(5,1) = dist(6,2) = 3`, non-local and graph-labeling-specific; yields `14.5219°`); (ii) on `corner_wedge_5v`, apex $v=0$ ($z=2$) uses `ports = [3, 4, 1]` (`GS`/`R0`/`R1`) or `[3, 4, 2]` (`GS_b`), completing with a **2-hop** vertex (`dist(0,1) = dist(0,2) = 2`). Distinguishes parameter-free polar uniqueness at full-rank $z=3$ vertices from graph-specific $z=2$ completions, reports the $4.64\times$ local synthetic-normal sensitivity (`4.89°–22.72°` for $\alpha\in[\bar{d}, 5]$ on `TRI_7`), and scopes `LC-REJECT` to **"all tested completions"**. |
| **`T2-4`** | **Paper III `Rev. v2.2`** (§3.4 `paper3_body_sections.tex:L656`, Comp. §3 `paper3_ext_proofs.tex:L155–198`) | **`P3-A` deterministic $\mathrm{AIC}_c$ caveat, sensitivity & E4 Analytic Invisible-Mode Theorem:** (1) Clarifies Hurvich–Tsai $\mathrm{AIC}_c$ is a pre-registered deterministic parsimony score, not a Gaussian-noise likelihood ratio; (2) notes $N=4..10$ sensitivity and the omitted gapped-exponential $M_7 = \lambda_\infty + b e^{-cN}$ ($\lambda_\infty = 0.17548$, RSS `9.35e-7`, $\Delta\mathrm{AIC}_c = -14.29$ vs. $M_3$); (3) adds the **exact 3-line E4 analytic theorem**: for every $N\ge 3$, every $\mathrm{SU}(2)$-invariant coherence $R = \sum_M |\phi_{J,M}\rangle\langle k_{J,M}|$ ($k\in K_N$, $\hat{M}_N\phi = m\phi$, $J\in\{0,1\}$) satisfies $\mathcal{D}_{\mathrm{cov3}}(R) = -\tfrac{m}{2}R$ and $\operatorname{Tr}(\hat{M}_N R)\equiv 0$, proving $\Delta_{\mathrm{comm}}(N) \le \tfrac{1}{2}\Delta_{J=1}(\hat{M}_N) \to \tfrac{1}{2}\Delta_{\mathrm{AKLT}}$ via strictly burden-invisible modes (reproducing all observed slow invisible modes to 6 digits: `0.235478, 0.295876, 0.473615` at $N=4$ and `0.223200, 0.232405, 0.271529` at $N=5$). |
| **`T2-5`** | **Paper I `v1.0.0`** (§7 `sec7_rates.tex:L47–80` — *governed here*); **Paper IV `Rev. v2.2`** (`sec1_foundations.tex:L45`) | **Theorem 8 contractivity normalization dependence:** Paper I Theorem 8's $|r_k(S)|<1 \iff S\in\{\tfrac{1}{2},1\}$ is a static partial-trace identity under $\hbar=1$ $\mathfrak{su}(2)$ bracket scaling (not invariant under $S_a/S$ or Hilbert–Schmidt normalization). In Paper IV Lemma `FC-2` (`sec1_foundations.tex:L45`), Theorem 8 contractivity is replaced by the **strictly scale-invariant** chain: Paper II Theorem B / `G1.5b` ($\dim\mathcal{E}_2(S)=(2S+1)^2 \iff S\in\{\tfrac{1}{2},1\}$) + Paper I Theorem 1 / `FC-2` ($S\in\mathbb{Z}_{\ge 1}$) $\implies S=1$. |
| **`T2-6`** | **Paper I `v1.0.0`** (§10 `sec10_claims.tex:L91–95` — *governed here*) | **Cross-paper `E0` firewall alignment:** Paper I §10 listed Einstein closure $G=\kappa_B\Theta$ and dark-energy scaling $\rho_{\mathrm{DE}}\sim(H/\Gamma)^2$ at grade `E2`. Both are formally **downgraded to `E0`** to match Papers II–V's unified `E0` continuum firewall. |
| **`T2-7`** | **Paper V `Rev. v2.2`** (`sec3.tex:L68–74`, `sec4.tex:L78–89`, Comp. `paper5_ext_proofs.tex:L254–260`) | **$N=8$ `N3⊕N3⊕N2` arm C $g=0$ degeneracy:** Clarifies that arm C (`chain_N2`) retains a 2D uncoupled stationary kernel at $g=0$ ($\dim\ker\mathcal{L}(0)=2$); replacing a second `chain_N2` arm removes *inter-arm* pinning, not single-arm $g=0$ degeneracy. Small-$g$ slopes remain **E3** measured scaling pending degenerate perturbation theory and reduced-state rank checks for $I_{\mathrm{mut}}$. |
| **`T2-8`** | **Paper II `Rev. v2.2`** (§5.3.1 `paper2.tex:L1701–1716`) | **Glued-trapezoid Hessian evaluation point:** Discloses that `(+20.38, +7.37)` (anisotropy `93.78%` / `63.84%`) was evaluated at $T_1$'s centroid `(0.5, h/3)` (matching `bare_T1`), alongside the true trapezoid centroid `(0, 4h/9)` eigenvalues `(12.172, 3.306)` (`114.56%` / `72.84%`). |
| **`T2-9`** | **Paper IV `Rev. v2.2`** (Comp. §3 `paper4_ext_proofs.tex:L161–163`) | **Principal-branch BCH logarithm & $Q_{\mathrm{slow}}$ scope:** Scopes `logm` negative-Choi certification strictly to the **principal matrix logarithm** at all tested $\tau\in[0.05,2.0]$ (noting non-principal branches under degeneracies are not excluded by `logm` alone and the 2-stage map is time-dependent CP-divisible); clarifies $Q_{\mathrm{slow}}>1$ certifies an underdamped oscillatory eigenmode, not spatial wave propagation by itself. |
| **`T2-10`** | **Paper V `Rev. v2.2`** (`sec4.tex`, Comp. `paper5_ext_proofs.tex:L307`) | **No-Go XV, $\Phi_b^{\mathrm{LJ}}$ generator, debt phrasing & `TRI_7` flattening:** (1) Scopes No-Go XV strictly to abstract linear GKSL CPTP axioms (not precluding microscopic linear/constitutive derivations); (2) distinguishes the continuous generator $\sum_b(\Phi_b^{\mathrm{LJ}}-I)$ (whose NESSs are computed) from an ordered discrete sweep $\prod_b\Phi_b^{\mathrm{LJ}}$; (3) reframes *"zero finite-dimensional algebraic debt"* to *"completion of the scheduled Part I verification gates"*; (4) notes `TRI_7` `pure_H0` flattening rules out $H_{\mathrm{XXX}}$ as necessary without isolating entropy from mixed-state correlation structure alone. |

---

## 3. Minor Notation, Precision, Governance & Editorial Corrections (`T3-1`–`T3-10`)

| ID | Location(s) & Disposition | Correction / Clarification |
| :--- | :--- | :--- |
| **`T3-1`** | Paper V `sec4.tex:L133`, PR-G `paper2_grounding_proofs.tex:L296` (*Rev. v2.2*) | Resolved symbol collision between the complete graph $K_4$ and the 4-site open-chain kernel $K_{N=4}$ (`K_4` $\to$ `K_{N=4}`). |
| **`T3-2`** | Paper I Comp. `proofs/leak_closed_form.tex:L55–56, L95, L128, L211–228` (*frozen; governed here*) | Three notation clarifications: (a) $T_{P_1} = (\tfrac{2}{3}, -\tfrac{2}{9})$ is a 2-site bond-insertion matrix replacing two copies of $T$ (not $\tfrac{2}{3}T^2$); (b) $\lambda_J(N) = \langle S_1\rangle_J$ is the compressed triplet-sum eigenvalue, shifted from $\langle H_{\mathrm{XXX}}\rangle_J$ by $-2(N-1)$; (c) the 1-parameter $\beta\hat{M}$ non-uniqueness applies to the uniform nearest-neighbor scalar family. |
| **`T3-3`** | Paper II `paper2.tex` (*Rev. v2.2*) | Seven concise mathematical polishes: (a) Thm S2 symmetry, $K\in(0,1)$, and connectedness/extended-metric hypotheses; (b) No-Go VIII direct star-monotonicity proof note; (c) No-Go VIIIb explicit 4-sector/$L=3,5$ scope; (d) L820 specify `$M=\pm 1$` triplet member for `(1/7, 2/7, 4/7)`; (e) L1413 define $E_{xy} := (|x\rangle\langle y|+|y\rangle\langle x|)/\sqrt{2}$; (f) L1101 upgrade ASCII `=$>$` to `$\Rightarrow$`; (g) L236–239 & L345 tighten verbal `position = distance + direction` to *"local displacement (relative position) = `(distance, direction)`, realized multiplicatively as $\vec{s}=r\hat{u}$ and $\vec{e}_i=d_i\hat{u}_i$ ($S_{ij}=d_i d_j\Gamma_{ij}$), bundled with scalar existence via the Jordan direct sum $X = x_0\mathbf{1}\oplus r\hat{u}\in J_3$"* (noting global path-integrated positions require vanishing holonomy/loop-closure defect, fenced at `E0`). |
| **`T3-4`** | Paper III `paper3_body_sections.tex:L108–125, L164–178` (*Rev. v2.2*) | Added hypothesis clauses: (a) stationary First Law $\langle\hat{S}_{\mathrm{cross}}\rangle = 2\bar{M}_G$ holds for coherent generator $H_G$ (general $H\neq H_G$ adds $+ir\langle[H,H_G]\rangle$); (b) pointwise $\rho(-r)=\rho(r)^{\mathsf T}$ assumes unique/covariant NESS branch, and $1/r$ asymptotics invoke rationality and boundedness of the unique finite-dimensional linear solve. |
| **`T3-5`** | Paper I `sec8_nogo5_time.tex:L376` (*governed here*) & Paper III Comp. Table 2 (*Rev. v2.2*) | Added precision footnote noting that Paper III's $[50,80]$ exact-RK4 values (`0.293318`, `0.212014`) supersede Paper I Eq. (16)'s earlier late-window estimates (`0.293330`, `0.211919`) by $\le 10^{-4}$. |
| **`T3-6`** | Paper II `paper2.tex:L1094` (*Rev. v2.2*) | Corrected equation cross-reference for $L_{b,q}^{\mathrm{cov3}}$ from `(Paper I Eq. 4)` to `(Paper I Eqs. 5--6)`. |
| **`T3-7`** | Paper III `paper3_body_sections.tex:L656` & Comp. `paper3_ext_proofs.tex:L197` (*Rev. v2.2*) | Harmonized $\tfrac{1}{2}\Delta_{\mathrm{AKLT}}$ rounding from `0.17505` to `0.17506` (`0.175062`, matching Paper IV Table 3 `0.350124248/2`). |
| **`T3-8`** | PR-G `paper2_grounding_proofs.tex:L241, L250, L269` (*Rev. v2.2*) | (a) Stated `(cyclic wrap-around on ring_C4 and star_z3_N4)` on L241 and marked `(cyc)` on `ring_C4` in Table 3; (b) added parenthetical on L250 specifying `{(5/21)^{\times 3}, 0^1}` is the $K_3$-exit spectrum of oriented $\Hext = H_{\mathrm{ext},01}$ while `{(125/81)^{\times 3}, 0^1}` is that of unoriented $\Hcurr$ (with $H_{\mathrm{ext},01}+H_{\mathrm{ext},10}$ exiting at `5/9`). |
| **`T3-9`** | Paper II & Paper III bibliographies (*Rev. v2.2*); Paper I pagination (*governed here*) | Updated stale *"private manuscript"* citations in Papers II & III to published Zenodo `v1.1.0` DOIs (`25509558`, `25509617`, `25509674`, `25509692`; superseding `v1.0.0` DOIs `25139844`, `25290741`, `25370521`, `25394331`) and public GitHub URLs; harmonized Part II references across Papers I–V to open-ended *"Paper VI onward"* (keeping dated `2026-12-05` `SERIES_MAP_V3.md` frozen). Note: frozen Paper I `v1.0.0` PDF uses US Letter (`8.5×11 in`), whereas Papers II–V use A4 (`210×297 mm`). |
| **`T3-10`** | Paper IV `appA_certificates.tex:L55` & Papers III–V claim registers (*Rev. v2.2*) | Clarified Paper IV Table 12 Dim 6 from `zero "No-Go IX"` to `zero Spin-Drain "No-Go IX" label (Edit E3)` (removing apparent tension with §6.3 citing Paper II's `No-Gos IX--XIII`); added pointer notes in Papers III–V normative registers indexing the Rev. `v2.1`/`v2.2` extension theorems. |

---

## 4. Scholarly Positioning & Part II Governance Notes (`S-1`–`S-3`)

1. **Structural Inputs vs. Dynamical Selections (`S-2`):** In Papers II–V `Rev. v2.2` prose and this erratum, informal *"two primitives"* shorthand is replaced by a clear distinction between **declared structural inputs** (associative unital $*$-algebra, local directional spin-factor co-closure, Initial Zero Condition / minimal violation sector) and **additional dynamical/scale selections** (dipole seed, local clearing rate $\gamma$, transport drive $H$ and coupling $r$).
2. **Foundational Literature Context (`S-2`):**
   - Paper II's single-site state metric $g_{\mathrm{cov}}(\delta\rho,\delta\rho) = \operatorname{Tr}(C^{-1}\delta C\,C^{-1}\delta C) + 2\,\delta m^{\mathsf T} C^{-1}\delta m$ is identified precisely as the **pullback of twice the multivariate Gaussian Fisher–Rao metric** under $\rho\mapsto(m,C)$ (Skovgaard 1984; Atkinson & Mitchell 1981), whose covariance block is the affine-invariant Riemannian metric on $\mathrm{SPD}(3)$ (Pennec et al. 2006; Bhatia 2007); Paper V's `P5-E1` boundary dichotomy follows directly from this geometry.
   - Concise citations are added in Papers II, IV, and V for Jordan–Lie reconstruction (Landsman 1998; Fredenhagen 2019), 3D Bloch-ball reconstructions (Dakić & Brukner 2011; Masanes & Müller 2011), AKLT $2S\ge z$ commensurability (Affleck–Kennedy–Lieb–Tasaki 1988 §6; Xu & Korepin 2008), canonical open-system Hamiltonians and Markovianity tests (Hayden & Sorce 2022; Wolf–Eisert–Cubitt–Cirac 2008), and dissipative AKLT / AESS state-engineering literature.
3. **Gisin Operational Mixture-Equivalence / No-Signaling Fence (`S-3`):** Added to Paper II Companion §6 (`G1.7b` nonlinear bootstraps) and Paper V's Part II hand-off ledger: any proposed fundamental evolution law must preserve operational equivalence of distinct statistical ensembles representing the same density matrix under standard no-signaling assumptions (Gisin 1989, 1990). Nonlinear state-dependent maps such as `B-1`–`B-5` remain strictly effective closures; a controlled mean-field reduction of linear many-body CPTP dynamics is one acceptable Part II route, though not the only route permitted by Gisin's no-signaling constraint.

---

## 5. Refuted External-Audit Findings Annex (`R-1`–`R-24`)

To preserve a clean scientific record and prevent PDF text-extraction artifacts from re-entering future reviews, all **24** refuted claims from the external audit rounds are logged below with their decisive primary-source / computational refutations:

| ID | External Claim | Primary-Source / Computational Refutation |
| :--- | :--- | :--- |
| **`R-1`** | Paper IV §2.4 prints `3.428611` (`AUD-1`) | OCR turned `0` into `3`; `numbers.tex:L183` and `main.pdf` p. 9 print `0.428611` (subsequently retracted by auditor). |
| **`R-2`** | Paper III Comp. Table 2 prints `4.4×10⁻¹⁰` (`AUD-3`/`DEF-3a`) | OCR misread `-16` as `-10`; `paper3_ext_proofs.tex:L165`, compiled PDF p. 4, and certified JSON hold `4.4×10⁻¹⁶`. |
| **`R-3`** | Paper IV §6.1 $K_4$ fifth block `([2,2],2)` eig printed as `3` (`DEF-2`) | OCR misread `8/3` as `3`; `sec6_u5_halos_and_holonomy.tex:L12` and `main.pdf` p. 17 print `5/3, 7/3, 5/3, 3, 8/3, 4`. |
| **`R-4`** | Paper III Comp. Table 7 `H_land` $N=15$ trunc `4.15×10⁻²` (`DEF-3b`) | OCR misread `-3` as `-2`; `paper3_ext_proofs.tex:L323–324` and certified JSON hold `4.15×10⁻³` for both $N=15,20$. |
| **`R-5`** | Paper I Thm 2 `[P_0^{(1)}, P_1^{(1)}] = 10/3` (`F1`) | PDF dropped superscript `(2)`; `sec2_algebra.tex:L161` prints `[P_0^{(1)}, P_1^{(2)}] = 10/3` (withdrawn by auditor). |
| **`R-6`** | Paper I landing `3/5` vs. `5/3` (`F2`) | PDF stacked-fraction flip; `sec4_nogo2.tex:L45` and `sec7_rates.tex:L14–16` are exact (withdrawn by auditor). |
| **`R-7`** | Paper I Thm 7 `H_comm` inconsistent (`F3`) | PDF stacked-fraction flip; `sec7_rates.tex:L29–30` prints `(3/5)\sum[J,\Lambda] = P^{(1)} - (3/5)P^{(2)}` (withdrawn). |
| **`R-8`** | Paper I Thm 10 `s^* = \ln(8/5)` vs. `\ln(8/3)` (`F4`) | Cascaded from `F3`; `sec7_rates.tex:L32–36` prints $\alpha(0) = -3/5$, $\alpha(s) = 1 - (8/5)e^{-s}$ (withdrawn). |
| **`R-9`** | `leak_closed_form.tex` `z_J = (-3)^N - \delta_{J,0}` (`F5`) | PDF dropped exponent; `leak_closed_form.tex:L121` prints `(-3)^{N-\delta_{J,0}}` (withdrawn). |
| **`R-10`** | PR-G No-Go XIII `c_1 = (5\beta-3)/12` (`F7`) | Auditor expanded in monomials $\{1, x, x^2\}$ instead of spherical tensor basis $T_2 = x^2 + \tfrac{1}{2}x - \tfrac{4}{3}I$; SymPy confirms $c_1 = (5\beta-3)/12$ (`prg_run1_symbolic.py:L29–32`; withdrawn by auditor). |
| **`R-11`** | PR-G Thm 3(2) `-(3/5)`, `27/250`, exit mult-5 (`F8`) | PDF stacked-fraction flips + wrong commutator order; `paper2_grounding_proofs.tex:L250` exact to `5.55e-16` (withdrawn). |
| **`R-12`** | PR-G §5 prefactor `|E|^{-2}` (`F9`) | PDF misread summation upper limit `\sum_{b=0}^{|E|-2}` (withdrawn). |
| **`R-13`** | PR-G Table 3 swapped `±r` & `ring_C4` mismatch (`F10`) | Auditor negated `H_ext` and omitted cyclic `(3,0)` pair (withdrawn; cyclic wording clarified in `T3-8`). |
| **`R-14`** | Paper II No-Go VIIIb triplet middle-site RDM `(1/7, 2/7, 4/7)` (`F11`) | Auditor traced boundary site 0 (`(0, 2/7, 5/7)`) instead of middle site 1 (`(1/7, 2/7, 4/7)` for $M=\pm 1$; withdrawn). |
| **`R-15`** | Paper III saturation constant `41` vs. `14` (`F12`) | PDF fraction misread of `1/4` (withdrawn). |
| **`R-16`** | Paper IV `\lambda_0(K_4) = 3/5` (`F13`) | PDF stacked-fraction flip; `sec6_u5_halos_and_holonomy.tex:L12` prints `5/3` (withdrawn). |
| **`R-17`** | Paper II conclusion `H - 2i\gamma\hat{M}` & `1.27e16` (`F14a–b`) | PDF extraction artifacts; `paper2.tex:L1870` prints `\tfrac{i}{2}` and `L1295` prints `1.27e-16` (withdrawn). |
| **`R-18`** | Paper III §3.2 `3^N` vs. `3^{6-N}` (`F17`) | Two distinct exact formulas (`L372` and `L471`) conflated (withdrawn). |
| **`R-19`** | Paper II Thm A `S_y/2` (`F18`) | PDF dropped `\sqrt`; `paper2.tex:L1413` prints `S_y/\sqrt{2}` (withdrawn). |
| **`R-20`** | Paper V §6.4 `"0.20896 × 3 = 0.36192"` (`ZCode Ed. 3 N6` bonus) | PDF radical glyph sat 8.9 pt above baseline across line wrap; `sec2.tex:L144` prints `\LegAGSop\times\sqrt{3}=\LegAGSopLegacy` (withdrawn). |
| **`R-21`** | Paper IV dynamical Fano `1.75240` / `1.04892` vs. `1.0715` / `0.9980` | Auditor script took `Tr[J(Z)·ρ*]` instead of `Tr[J(Z)]`; independently verified by both Eq. (1) exact `Tr(w)=0` resolvent (`1.75240336`, `1.04892402`) and full-space tilted-Liouvillian FCS (`1.75240382`, `1.04892407`; withdrawn). |
| **`R-22`** | Paper II §4.1 `"J_q\psi = \Lambda_q\psi = L_q\psi = 0"` (`las A6`) | Text extraction dropped `>` from `=>`; `paper2.tex:L1101` & PDF p. 18 render `J_q\psi = \Lambda_q\psi => L_q\psi = 0` (confirmed refuted; upgraded to `$\Rightarrow$` in `T3-3f`). |
| **`R-23`** | Paper V Table 8 `479.15` vs. `477.86` & Paper IV Eq. (2) parens | Exact JSON `S_met = 0.00167549` yields `479.1459` (5-decimal display rounding); Paper IV Eq. (2) already prints `3\bigl(3^{N-1}+(-1)^N\bigr)`. |
| **`R-24`** | PR-G Thm 3(2) $K_3$-exit `5/21` vs. `5/9` (`ZCode Ed. 4 N9`) | Auditor confused oriented $\Hext := i\sum_{b=0}^{|E|-2}[P_b^{(1)},P_{b+1}^{(2)}]$ (single term $H_{\mathrm{ext},01}$ on `chain_N3`, exit **`5/21`**, $\|\cdot\|_F^2 = 10/3$) with unoriented $H_{\mathrm{ext},01}+H_{\mathrm{ext},10}$ (exit `5/9`, $\|\cdot\|_F^2 = 10/3$); $\Hcurr = -\tfrac{5}{3}(H_{\mathrm{ext},01}+H_{\mathrm{ext},10})$ exits at **`125/81`**. Both printed spectra in `paper2_grounding_proofs.tex:L250` are exact (clarity parenthetical added in `T3-8`). |
