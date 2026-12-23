"""Gate-to-gate variation of the two-qubit over-rotation: p=0 floor B (joint, CX circuit, real T) at theta = 0.02 pi when each CX gate g has its own angle theta*u_g.
Cases: uniform (u=1); random signs (u=+-1); random magnitudes (u uniform in [0.5,1.5]); random signs and magnitudes (u = +-uniform[0.5,1.5]); alternating sign by gate order.
Usage: PYTHONPATH=. python scripts/gate_variation.py [ndraw=24]; writes results/gate_variation.json"""
import sys, json, numpy as np
from magic15.published import Sim
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
N = int(sys.argv[1]) if len(sys.argv) > 1 else 24
s = Sim(P); s.zzkind = "ZX"; s.zz = 0.02 * np.pi
cx = [i for i, o in enumerate(s.ops) if o[0] == "CX"]
rng = np.random.default_rng(11)
def B(u):
    s.zzscale = {i: float(x) for i, x in zip(cx, u)}; a, f = s.run({}); return f
B0 = B(np.ones(len(cx))); out = dict(n_cx=len(cx), B_uniform=B0, cases={})
print("n_cx", len(cx), "B_uniform", B0, flush=True)
gens = {"random_signs": lambda: rng.choice([-1.0, 1.0], len(cx)),
        "random_magnitudes": lambda: rng.uniform(0.5, 1.5, len(cx)),
        "random_signs_and_magnitudes": lambda: rng.choice([-1.0, 1.0], len(cx)) * rng.uniform(0.5, 1.5, len(cx))}
for name, g in gens.items():
    r = [B(g()) / B0 for _ in range(N)]; out["cases"][name] = dict(ratios=r, min=min(r), median=float(np.median(r)), max=max(r)); print(name, min(r), np.median(r), max(r), flush=True)
r = B(np.array([(-1) ** k for k in range(len(cx))], float)) / B0; out["cases"]["alternating"] = r; print("alternating", r)
json.dump(out, open("results/gate_variation.json", "w"), indent=1)
