"""Coherent T miscalibration on the published d=3 cultivation circuit (exact).
floor(d): p=0 accepted-weighted infidelity; c1(d): first-order coefficient (sum over single faults, weights w) of acc*infidelity change."""
import json, sys, numpy as np
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
out = {}
for mode, sgn in (("same_sign", 1), ("exact_inverse_Tdag", -1)):
    for d in (0.02, 0.05, 0.1):
        s = Sim(P, t_err=(d, sgn * d)); F = PairFilter(Sim(P)).faults
        acc0, inf0 = s.run({})
        c1 = sum(w * s.run({op: code})[1] for op, code, w in F)
        out[f"{mode}_{d}"] = dict(acc0=acc0, floor=inf0, c1=c1)
        print(mode, d, acc0, inf0, inf0 / d**6, c1, flush=True)
json.dump(out, open("scripts/published_coherent.json", "w"), indent=1)
