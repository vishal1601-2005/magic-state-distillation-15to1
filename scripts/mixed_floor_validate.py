"""Held-out validation of the combined floor F = v^T G v (results/floor_form.json), CZ circuit, real T, conditional on acceptance.
First re-runs three points of the fitting grid (consistency with results/mixed_floor_grid.json), then points that are not in the grid:
off-grid interior points and points outside its range (delta up to 0.08, theta/pi down to 0.001 and up to 0.04).
Usage: PYTHONPATH=. python scripts/mixed_floor_validate.py ; writes results/mixed_floor_validation.json"""
import json, numpy as np
from magic15.published import Sim
P = "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"
G = np.array(json.load(open("results/floor_form.json"))["G"])
grid = {(r["delta"], r["theta_over_pi"]): r["floor"] / r["acc"] for r in json.load(open("results/mixed_floor_grid.json"))}
def F(d, t): v = np.array([d ** 3, d * t * t, t ** 4]); return float(v @ G @ v)
def exact(d, th):
    s = Sim(P, t_err=(d, d)); s.zzkind = "ZZ"; s.zz = th * np.pi; a, f = s.run({}); return f / a
pts = [("grid", 0.02, 0.02), ("grid", 0.01, 0.01), ("grid", 0.005, 0.0025),
       ("interior", 0.015, 0.0075), ("interior", 0.03, 0.015), ("interior", 0.0075, 0.015), ("interior", 0.025, 0.005),
       ("outside", 0.06, 0.02), ("outside", 0.03, 0.03), ("outside", 0.04, 0.04), ("outside", 0.02, 0.001), ("outside", 0.002, 0.02), ("outside", 0.08, 0.04)]
rows = []
for kind, d, th in pts:
    e = exact(d, th); f = F(d, th * np.pi)
    rows.append(dict(kind=kind, delta=d, theta_over_pi=th, exact=e, fitted=f, ratio=f / e, grid_value=grid.get((d, th)))); print(rows[-1], flush=True)
json.dump(rows, open("results/mixed_floor_validation.json", "w"), indent=1)
