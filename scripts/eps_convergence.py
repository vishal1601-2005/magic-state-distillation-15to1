"""Convergence of the exact simulator with respect to its branch-mass cutoff (Sim.eps).
T-gate floor (p=0, per accepted shot) at three angles and two-qubit floor B (joint) at three angles, for a range of cutoffs.
Usage: PYTHONPATH=. python scripts/eps_convergence.py ; writes results/eps_convergence.json"""
import json, time, numpy as np
from magic15.published import Sim
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
EPS = [1e-9, 1e-11, 1e-13, 1e-15, 1e-17, 1e-20]
out = {"T_floor": {}, "zz_floor_B": {}}
for d in (0.005, 0.01, 0.02):
    for e in EPS:
        s = Sim(P, t_err=(d, d)); s.eps = e; t = time.time(); a, f = s.run({})
        out["T_floor"][f"{d}|{e}"] = dict(acc=a, floor=f / a, over_closed_form=f / a / (1225 / 64 * d ** 6), sec=time.time() - t)
        print("T", d, e, f / a, f / a / (1225 / 64 * d ** 6), flush=True)
for th in (0.005, 0.01, 0.02):
    for e in EPS:
        s = Sim(P, t_gates=True); s.eps = e; s.zzkind = "ZX"; s.zz = th * np.pi; t = time.time(); a, f = s.run({})
        out["zz_floor_B"][f"{th}|{e}"] = dict(acc=a, B=f, sec=time.time() - t)
        print("ZX", th, e, a, f, flush=True)
json.dump(out, open("results/eps_convergence.json", "w"), indent=1)
