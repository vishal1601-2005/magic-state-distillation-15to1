"""Floor of the combined T-gate (delta) and two-qubit (theta) error, CZ si1000, conditional on acceptance:  F = v^T G v,  v = (delta^3, delta theta^2, theta^4).
G00 = 1225/64 (T-gate floor, closed form), G22 = 1.050 (theta^8 coefficient of the pure two-qubit floor in the limit theta -> 0: the tagged-reset amplitude sum, results/amp_floor_G.json;
direct runs give B/theta^8 = 1.056, 1.061, 1.073, 1.087, 1.085 at theta/pi = 0.001, 0.002, 0.005, 0.01, 0.02); the four cross entries are fitted to the 16-point exact grid (results/mixed_floor_grid.json).
Writes results/floor_form.json.  Usage: python scripts/fit_floor_form.py"""
import json, numpy as np
from scipy.optimize import least_squares
G00 = 1225 / 64; G22 = json.load(open('results/amp_floor_G.json'))['G'][2][2]
g = json.load(open("results/mixed_floor_grid.json"))
pts = [(r["delta"], r["theta_over_pi"] * np.pi, r["floor"] / r["acc"]) for r in g]
def G_of(x): return np.array([[G00, x[0], x[1]], [x[0], x[2], x[3]], [x[1], x[3], G22]])
def F(G, d, t): v = np.array([d ** 3, d * t * t, t ** 4]); return float(v @ G @ v)
def res(x): G = G_of(x); return [np.log(max(F(G, d, t), 1e-300) / f) for d, t, f in pts]
best = None; rng = np.random.default_rng(0)
for _ in range(60):
    r = least_squares(res, rng.normal(0, 8, 4))
    if best is None or r.cost < best.cost: best = r
G = G_of(best.x); worst = float(np.max(np.abs(best.fun)))
print("G =\n", G, "\nmax relative residual over the 16 grid points:", np.expm1(worst))
json.dump(dict(G=G.tolist(), max_relative_residual=float(np.expm1(worst))), open("results/floor_form.json", "w"), indent=1)
