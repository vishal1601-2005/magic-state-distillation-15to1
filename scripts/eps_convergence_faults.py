"""Cutoff dependence of runs with ordinary faults: random single faults and fault pairs (Pauli only), and single faults with the coherent T-gate or two-qubit error.
Compares Sim.eps = 1e-13 (used) with 1e-18.  Usage: PYTHONPATH=. python scripts/eps_convergence_faults.py ; writes results/eps_convergence_faults.json"""
import json, random, numpy as np
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
random.seed(7)
F = PairFilter(Sim(P)).faults
def runs(s, fl, eps):
    s.eps = eps; return s.run(fl)
def cmp(label, s, sets):
    amax_diff = 0.0; worst_a = worst_e = 0.0; mass_e = 0.0; diff_e = 0.0
    for fl in sets:
        a1, e1 = runs(s, fl, 1e-13); a2, e2 = runs(s, fl, 1e-18)
        worst_a = max(worst_a, abs(a1 - a2) / max(a2, 1e-300)); amax_diff = max(amax_diff, abs(a1 - a2)); diff_e += abs(e1 - e2); mass_e += e2
        if e2 > 1e-12: worst_e = max(worst_e, abs(e1 - e2) / e2)
    res = dict(max_abs_diff_accepted=amax_diff, n=len(sets), max_rel_diff_accepted=worst_a, max_rel_diff_error_mass_where_gt_1e12=worst_e, summed_abs_diff_error=diff_e, summed_error=mass_e)
    print(label, res, flush=True); return res
out = {}
singles = [{op: code} for op, code, w in random.sample(F, 150)]
pairs = []
while len(pairs) < 150:
    (o1, c1, w1), (o2, c2, w2) = random.sample(F, 2)
    if o1 != o2: pairs.append({o1: c1, o2: c2})
s = Sim(P); out["pauli_single"] = cmp("pauli single", s, singles); out["pauli_pairs"] = cmp("pauli pairs", s, pairs)
s = Sim(P, t_err=(0.02, 0.02)); out["T_single"] = cmp("T delta=0.02 single", s, singles[:40])
s = Sim(P); s.zzkind = "ZX"; s.zz = 0.01 * np.pi; out["ZX_single"] = cmp("ZX theta=0.01pi single", s, singles[:40])
json.dump(out, open("results/eps_convergence_faults.json", "w"), indent=1)
