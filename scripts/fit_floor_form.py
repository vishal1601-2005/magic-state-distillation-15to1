"""Floor of the combined T-gate (delta) and two-qubit (theta) error, CZ si1000, conditional on acceptance:  F = v^T G v,  v = (delta^3, delta theta^2, theta^4).
G00 = 1225/64 (T-gate floor, closed form), G22 = 1.088 (pure two-qubit floor coefficient from direct exact runs at theta <= 0.1 where the
coefficient has converged: 1.0792 (0.07), 1.0911 (0.05), 1.0893 (0.035), mass-weighted); the four cross entries are fitted to the 16-point exact grid (results/mixed_floor_grid.json).
Writes results/floor_form.json.  Usage: python scripts/fit_floor_form.py"""
import json, numpy as np
from scipy.optimize import least_squares
G00, G22 = 1225 / 64, 1.088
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
