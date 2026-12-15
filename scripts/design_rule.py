"""Calibration tolerances for coherent errors in d=3 cultivation (CZ gateset, si1000 noise, post-selected logical error).
Excess logical error from coherent errors:  E(p; delta, theta) = A(delta, theta) p + F(delta, theta),
 A = first-order law  u^T W u,  u = (delta^2, delta theta, theta^2)   (results/first_order_classes.jsonl)
 F = p=0 floor  v^T G v,  v = (delta^3, delta theta^2, theta^4)       (Gram matrix G fitted exactly to results/mixed_floor.json grid)
Ideal-noise part: c2 p^2, c2 = 0.585.  Tolerance: E <= f c2 p^2.
Additive budgeting treats the two error sources as independent: E_add = E(delta,0) + E(0,theta).
Usage: PYTHONPATH=. python scripts/design_rule.py"""
import json, numpy as np
from scipy.optimize import brentq
from scripts.first_order_classes import total, predict as A_pred
C2 = 0.585
grid = json.load(open("results/mixed_floor.json"))["predicted_floor"]
rows, y = [], []
for k, f in grid.items():
    d, t = (float(s) for s in k.split("_")); t *= np.pi
    v = np.array([d**3, d*t**2, t**4]); rows.append([v[0]**2, 2*v[0]*v[1], 2*v[0]*v[2], v[1]**2, 2*v[1]*v[2], v[2]**2]); y.append(f)
X = np.array(rows); sc = np.abs(X).max(axis=0)
g = np.linalg.lstsq(X / np.array(y)[:, None], np.ones(len(y)), rcond=None)[0]
G = np.array([[g[0], g[1], g[2]], [g[1], g[3], g[4]], [g[2], g[4], g[5]]])
W = total()
def A(d, t): return A_pred(d, t, W)
def F(d, t): v = np.array([d**3, d*t**2, t**4]); return float(v @ G @ v)
def E(p, d, t): return A(d, t) * p + F(d, t)
def Eadd(p, d, t): return E(p, d, 0) + E(p, 0, t)
if __name__ == "__main__":
    res = max(abs(F(float(k.split('_')[0]), float(k.split('_')[1]) * np.pi) / v - 1) for k, v in grid.items())
    print("max relative residual of fitted floor form on 16 grid points:", res)
    print("A(0.02,0.02pi) =", A(0.02, 0.02 * np.pi), " F(0.02,0.02pi) =", F(0.02, 0.02 * np.pi))
    out = {}
    for f in (0.1,):
        for p in (1e-4, 3e-4, 1e-3):
            tgt = f * C2 * p**2
            dT = brentq(lambda d: E(p, d, 0) - tgt, 1e-5, 0.5)
            tZ = brentq(lambda t: E(p, 0, t) - tgt, 1e-5, 0.5)
            s = brentq(lambda s: E(p, s, s) - tgt, 1e-5, 0.5)          # joint ray theta = delta (radians)
            sa = brentq(lambda s: Eadd(p, s, s) - tgt, 1e-5, 0.5)        # joint ray accepted by additive budgeting
            # additive-budget rule: give each source half the budget
            dh = brentq(lambda d: E(p, d, 0) - tgt / 2, 1e-5, 0.5); th = brentq(lambda t: E(p, 0, t) - tgt / 2, 1e-5, 0.5)
            out[f"{f}_{p}"] = dict(delta_only=dT, theta_only_rad=tZ, theta_only_over_pi=tZ / np.pi, joint_equal_angle=s, joint_additive_estimate=sa,
                                   half_budget_delta=dh, half_budget_theta=th, exact_excess_at_half_budget_pair=E(p, dh, th), target=tgt,
                                   exact_over_target_at_half_budget_pair=E(p, dh, th) / tgt,
                                   floor_exact_at_half_budget_pair=F(dh, th), floor_additive_at_half_budget_pair=F(dh, 0) + F(0, th))
            print(f"p={p:g} f={f}: delta_max={dT:.4f}  theta_max={tZ:.4f} rad ({tZ/np.pi:.4f} pi)  joint(delta=theta)={s:.4f} vs additive {sa:.4f}")
            o = out[f"{f}_{p}"]; print(f"    half-budget pair ({dh:.4f}, {th:.4f}): exact excess/target = {o['exact_over_target_at_half_budget_pair']:.3f};"
                                       f" floor exact {o['floor_exact_at_half_budget_pair']:.3e} vs additive {o['floor_additive_at_half_budget_pair']:.3e}")
    json.dump(out, open("results/design_rule.json", "w"), indent=1)
