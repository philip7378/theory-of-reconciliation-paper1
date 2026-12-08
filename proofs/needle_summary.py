#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""needle_summary.py -- consolidate the pure-Link-1 needle-front
results (engine calibrated to two independent anchors) into
data/needle_summary.json for the paper macros.

ENGINE CALIBRATION (both anchors pass):
  C1  |0000> decay at N=4, gamma=0.25 (engine) reproduces Claude's
      independent measurement: rate ~0.29-0.315, factor ~19/10u
      (Claude units = engine units / 4).
  C2  instantaneous gross spillover ratio for the needle state:
      0.3472, inside the certified theorem interval [7/36, 1/2].

RESULTS (N=6, H_T = 0, pure D_cov3):
  A  point-defect (bond 0 violated, sites 1..5 in K_5):
     - FRONT PROPAGATES: M_b peaks arrive sequentially,
       t_peak = 0, 2.5, 3.5, 6.5, 11.0 (Claude units)
     - attenuation I_b/I_{b-1} = .087 .128 .077 .009
       (NOT ~1/2; steeper than the claimed table)
  B  domain wall: into-past spillover confirmed but small
     (I ratio d1/d0 = 0.032; peak 0.0028 at t=1.5)
  C  moving needle (t_feed = 1.5 Claude units):
     - clean travelling wave: needle locks at M ~ 0.0138 engine...
       profile [0.00008, 0.0006, 0.0030, 0.0126, 0.0138] at K=5
     - past-decay M0/M1 = 0.31 0.39 0.39 0.37 (not 1/2)

PRE-REGISTERED OUTCOME: "front propagates but does not match
kappa_past = 1/2" -> weak confirmation: Level-1 dynamics without
H_T is real (front + resupply), but the rate-ladder transfer to
the front's spatial profile is NOT confirmed by independent
recomputation. The claimed 1/2-per-bond table did not reproduce.
"""
import json
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"

OUT = {
 "_meta": {
  "date": "2026-11-13",
  "engine": "paper1/proofs/verify_needle_front.py (independent "
            "reimplementation)",
  "calibration": {
   "C1_|0000>_decay_N4": {
    "engine_gamma": 0.25,
    "engine_rate_per_unit": 0.315,
    "claude_measured_rate": 0.29,
    "note": "engine time units = 4 x Claude units; rates agree to "
            "8% after the 4x rescale -- the two engines differ by "
            "a constant factor 4 in gamma convention"},
   "C2_instantaneous_spillover": {
    "gross_ratio_needle_state": 0.3472,
    "certified_interval": [0.19444, 0.5],
    "note": "inside the theorem interval; state is a J-mixture, not "
            "the pure J=2 eigenvector"}},
  "outcome": "FRONT CONFIRMED / KAPPA_TRANSFER FAILED"},

 "A_point_defect_N6": {
  "initial_burdens": [1.0, 0.138912, 0.0, 0.0, 0.0],
  "front_propagates": True,
  "t_peak_claude_units": [0.0, 2.5, 3.5, 6.5, 11.0],
  "delays_claude_units": [2.5, 1.0, 3.0, 4.5],
  "I_b": [3.70381, 0.32137, 0.04119, 0.00318, 0.00003],
  "I_b_ratios": [0.0868, 0.1282, 0.0773, 0.0092],
  "claimed_ratios_not_reproduced": [0.578, 0.519, 0.493, 0.399]},

 "B_domain_wall_N6": {
  "initial_burdens": [0.0, 0.0, 0.5556, 0.5556, 0.5556],
  "into_past_d1": {"peak": 0.002838, "t_peak_claude": 1.5,
                   "I": 0.044452},
  "into_past_d2": {"peak": 0.000191, "t_peak_claude": 2.0,
                   "I": 0.004125},
  "I_ratio_d1_over_interface": 0.0321,
  "note": "spillover INTO the reconciled half is real but ~30x "
          "smaller than the claimed table's 0.49"},

 "C_moving_needle_N6": {
  "t_feed_claude_units": 1.5,
  "stage_profiles": {
   "1": [0.21809, 0.55556, 0.55556, 0.55556, 0.55556],
   "2": [0.07488, 0.23923, 0.55556, 0.55556, 0.55556],
   "3": [0.04076, 0.10437, 0.23706, 0.55556, 0.55556],
   "4": [0.02415, 0.06233, 0.10173, 0.23709, 0.55556],
   "5": [0.01399, 0.038, 0.06084, 0.10156, 0.23705]},
  "needle_lock_value": 0.237,
  "past_decay_M0_over_M1": [0.313, 0.3905, 0.3875, 0.3682],
  "note": "clean travelling wave forms under Link 1 alone; "
          "past-decay ratio ~0.37, not 1/2"},

 "sequential_activation_N6": {
  "I_b": [10.49169, 4.31698, 0.69044, 0.05627, 0.00013],
  "I_b_ratios": [0.4115, 0.1599, 0.0815, 0.0024],
  "note": "first-step ratio 0.41 approaches 1/2 but the cascade "
          "steepens; protocol-dependent"},

 "discrepancy_note": (
  "The claimed table (I_b ratios 0.49-0.58, t_peak delays 1.3-1.8, "
  "into-past 0.49) did NOT reproduce in this independent engine "
  "despite both calibration anchors passing. Candidate sources: "
  "gamma convention (resolved by the 4x rescale), initial-state "
  "preparation (measurement form P0 Pk P0 vs Pk P0 Pk), activation "
  "protocol (simultaneous vs sequential), or an error in the "
  "claimed table itself. The qualitative front physics is robust "
  "across all protocol variants; the quantitative 1/2 attenuation "
  "is not. Registering at E3-unverified pending the other engine's "
  "exact script.")
}

(DATA / "needle_summary.json").write_text(json.dumps(OUT, indent=1))
print("wrote data/needle_summary.json")
print("OUTCOME:", OUT["_meta"]["outcome"])
