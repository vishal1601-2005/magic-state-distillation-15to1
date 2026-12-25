"""Exact p = 0 floor of the combined T-gate (delta) and Z_aZ_b two-qubit (theta) error on the CZ circuit with real T gates, 4 x 4 grid.
The error is the norm of the component orthogonal to the ideal state (Sim.err_part), which has no round-off at small floors.
Usage: PYTHONPATH=. python scripts/mixed_floor_grid.py ; writes results/mixed_floor_grid.json"""
import json, numpy as np
from magic15.published import Sim
P = "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"; rows = []
for d in (0.005, 0.01, 0.02, 0.04):
    for t in (0.0025, 0.005, 0.01, 0.02):
        s = Sim(P, t_err=(d, d)); s.zzkind = "ZZ"; s.zz = t * np.pi; a, f = s.run({})
        rows.append(dict(delta=d, theta_over_pi=t, acc=a, floor=f)); print(rows[-1], flush=True)
json.dump(rows, open("results/mixed_floor_grid.json", "w"), indent=1)
