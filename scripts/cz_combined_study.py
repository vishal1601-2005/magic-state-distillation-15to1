"""CZ circuit, si1000 weights, real T: first-order coefficient A when the T-gate error delta and the two-qubit error theta act together.
Stages (resumable, results/cz_comb/*.json):
  A_T     T-gate error only. Rigorous pruning: a fault can contribute only if its S-proxy signature lies in the span of the T-position Z signatures (596 faults).
  A_both  delta and theta together, all faults.
  A_both_small  same at delta = 0.01, theta = 0.01 pi (second point for the first-order law).
Usage: PYTHONPATH=. python scripts/cz_combined_study.py [A_T] [A_both]"""
import sys, os, numpy as np
from magic15.published import Sim, PairFilter
from magic15.checkpoint import resumable_sum
P = "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"; OUT = "results/cz_comb"; os.makedirs(OUT, exist_ok=True)
DELTA, THETA = 0.02, 0.02 * np.pi
S = Sim(P, t_err=(DELTA, DELTA), p0=0.001); PF = PairFilter(S); F = PF.faults
INSPAN = [i for i in range(len(F)) if PF.cls[i] == 0]
def w_T(k): i = INSPAN[k]; S.zz = 0.0; return F[i][2] * S.run({F[i][0]: F[i][1]})[1]
def w_both(i): S.zz = THETA; return F[i][2] * S.run({F[i][0]: F[i][1]})[1]
D2, T2 = 0.01, 0.01 * np.pi
S2 = Sim(P, t_err=(D2, D2), p0=0.001)
def w_small(i): S2.zz = T2; return F[i][2] * S2.run({F[i][0]: F[i][1]})[1]
if __name__ == "__main__":
    st = set(sys.argv[1:]) or {"A_T", "A_both", "A_both_small"}
    if "A_T" in st: resumable_sum(f"{OUT}/A_T.json", len(INSPAN), w_T, chunk=40, signature=f"A_T:{DELTA}:{len(INSPAN)}")
    if "A_both" in st: resumable_sum(f"{OUT}/A_both.json", len(F), w_both, chunk=60, signature=f"A_both:{DELTA}:{THETA:.6f}:{len(F)}")
    if "A_both_small" in st: resumable_sum(f"{OUT}/A_both_small.json", len(F), w_small, chunk=60, signature=f"A_both:{D2}:{T2:.6f}:{len(F)}")
