#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""One-command standalone verification runner for Paper I of
The Theory of Reconciliation (Part I: Algebraic Reconciliation).

Runs:
  1. proofs/gen_macros.py              (verifies manuscript/numbers.tex sync)
  2. proofs/verify_theorem0.py         (6 Zero-Closure certificates, Theorem 1)
  3. proofs/verify_theorems_1_to_3.py  (11 certificates: No-Go I, Thm 3, Thm 4)
  4. proofs/verify_theorem_4_rates.py  (12 certificates: Three-Rate Theorem, Thms 6-9)
  5. proofs/verify_theorem_5_dynamics.py (6 certificates: Thm 5, Thm 10, ladder, RATE-1)
  6. proofs/verify_mu_min_dual.py      (50 checks: 48 PASS + 2 historically STRUCK)

Exits nonzero on any failure. Runs completely offline with zero external repo
dependencies.
"""
from __future__ import annotations

from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PROOFS = ROOT / "proofs"

STEPS = [
    ("Macro Sync (numbers.tex)", PROOFS / "gen_macros.py"),
    ("Theorem 1 — Zero-Closure (6 certs)", PROOFS / "verify_theorem0.py"),
    ("No-Go I / Thm 3 / Thm 4 (11 certs)", PROOFS / "verify_theorems_1_to_3.py"),
    ("Three-Rate Theorem, Thms 6-9 (12 certs)", PROOFS / "verify_theorem_4_rates.py"),
    ("Thm 5 / Thm 10 / Ladder / RATE-1 (6 certs)", PROOFS / "verify_theorem_5_dynamics.py"),
    ("Eq. (arrow) / T-MISMATCH / mu_min (50 checks)", PROOFS / "verify_mu_min_dual.py"),
]


def main() -> None:
    print("=" * 78, flush=True)
    print("THE THEORY OF RECONCILIATION — PART I, PAPER I STANDALONE VERIFICATION SUITE", flush=True)
    print("=" * 78, flush=True)
    for label, script in STEPS:
        print(f"\n>>> Running {script.relative_to(ROOT)} [{label}]", flush=True)
        proc = subprocess.run([sys.executable, str(script)], cwd=str(ROOT))
        if proc.returncode != 0:
            print(f"\n[FAIL] {script.name} exited with status {proc.returncode}", flush=True)
            sys.exit(proc.returncode)
    print("\n" + "=" * 78, flush=True)
    print("ALL 5 VERIFICATION SCRIPTS (85 MACHINE CHECKS) + MACRO SYNC PASSED (EXIT 0)", flush=True)
    print("=" * 78, flush=True)


if __name__ == "__main__":
    main()
