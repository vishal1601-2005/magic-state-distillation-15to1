"""Coherent T-gate miscalibration vs its Pauli-twirled stand-in, two checks, injection + d=3 colour code.
A = P(accepted) x infidelity, expanded as   coherent: floor(delta) + c1(delta) p + c2(delta) p^2      twirled: c_pq q p + c2(0) p^2 ,  q = sin^2(delta/2)
(twirled c_q = c_qq = 0 exactly, c_pq = 1.00; scripts/twirl_comparison.py).  All inputs measured in this repo:
  floor : noiseless runs (fits: 195 delta^6 same-sign, 12.2 delta^6 angle-scale)
  c1    : adaptive sampling, two seeds (scripts/coherent_first_order_adaptive.py); delta=0.03 same-sign from a fixed-16-repeat run (stable across two seeds)
  c2    : 200k sampled pairs (scripts/coherent_second_order.py); angle-scale uses the perfect-gate value except where measured (delta=0.1: 2.02)"""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
C2_0, CPQ = 1.93, 1.0
CASES = {  # delta: (floor, c1, c2)
    "same-sign Z rotation per gate": {0.03: (1.42e-7, 3.2e-4, 1.86), 0.05: (2.99e-6, 8.6e-4, 2.52), 0.10: (1.766e-4, 9.0e-3, 3.41)},
    "angle-scale (T$^\\dagger$ exact inverse)": {0.05: (1.91e-7, 8.1e-4, C2_0), 0.10: (1.2056e-5, 3.31e-3, 2.02)},
}
def coh(v, p): return v[0] + v[1] * p + v[2] * p ** 2
def twirl(d, p): return CPQ * np.sin(d / 2) ** 2 * p + C2_0 * p ** 2
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.3))
cols = ["tab:red", "tab:orange"]
for a, p in zip(ax, (1e-3, 1e-4)):
    for (name, pts), c in zip(CASES.items(), cols):
        ds = sorted(pts); a.loglog(ds, [coh(pts[d], p) for d in ds], "o-", color=c, label=f"coherent: {name}")
    dd = np.logspace(np.log10(0.025), np.log10(0.11), 30); a.loglog(dd, [twirl(d, p) for d in dd], "--", color="tab:blue", label="Pauli-twirled equivalent")
    a.axhline(C2_0 * p ** 2, color="tab:gray", ls=":", label="perfect T gates"); a.set(xlabel="T-gate angle error delta (rad)", ylabel="P(accepted) x infidelity", title=f"p = {p:g}, two checks"); a.legend(fontsize=6.5)
plt.tight_layout(); plt.savefig("fig_twirl.png", dpi=130)
print("case | delta | p | coherent | twirled | ratio")
for name, pts in CASES.items():
    for d in sorted(pts):
        for p in (1e-3, 1e-4): c, t = coh(pts[d], p), twirl(d, p); print(f"{name[:12]:12s} | {d:.2f} | {p:g} | {c:.2e} | {t:.2e} | {c/t:6.1f}x")
# where does the coherent floor reach the stochastic logical error?  floor = a delta^6 ; stochastic = c1 p + c2 p^2 with c1 ~ 0.35 delta^2
print("\ndelta at which floor = twirled stochastic infidelity (q p + 1.93 p^2):")
for name, a in (("same-sign", 195.0), ("angle-scale", 12.2)):
    for p in (1e-3, 1e-4):
        from scipy.optimize import brentq
        f = lambda d: a * d ** 6 - twirl(d, p); print(f"  {name:11s} p={p:g}: delta = {brentq(f, 0.005, 0.3):.3f} rad")
