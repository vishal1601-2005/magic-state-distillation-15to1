"""Adaptive-sampling first-order coefficient c1(delta): usage coherent_first_order_adaptive.py MODE N_CHECKS DELTA [DELTA...]  (MODE matched|inverse).
Two independent seeds per delta; reports the mean and the half-difference."""
import sys, json, numpy as np, time
from multiprocessing import Pool
from magic15.cultivation import Sim, build, first_order_adaptive

def work(a):
    d, seed, mode, nc = a
    rng = np.random.default_rng(seed); ideal = Sim(build(decompose=True, n_checks=nc)).ideal(rng)
    te = (d, d) if mode == "inverse" else (d, -d)
    c1, R1, nd, detail = first_order_adaptive(Sim(build(decompose=True, n_checks=nc), t_err=te), ideal, rng, pilot=10, deep=150)
    return d, c1, nd

if __name__ == "__main__":
    mode, nc = sys.argv[1], int(sys.argv[2]); ds = [float(x) for x in sys.argv[3:]]; t = time.time()
    with Pool(2) as P: res = P.map(work, [(d, 5000 + 7 * s + int(1000 * d), mode, nc) for d in ds for s in range(2)])
    out = {}
    for d in ds:
        v = [r[1] for r in res if r[0] == d]; out[str(d)] = dict(c1=float(np.mean(v)), half_diff=float(abs(v[0] - v[1]) / 2), runs=v, deep_faults=[r[2] for r in res if r[0] == d])
        print(mode, d, out[str(d)], flush=True)
    json.dump(out, open(f"scripts/c1_adaptive_{mode}_x{nc}.json", "w")); print(f"{time.time()-t:.0f}s")
