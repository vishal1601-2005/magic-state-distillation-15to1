"""Second-order coefficient c2 (injection + check(s), decomposed gate) with a coherent miscalibration delta on the check's T gates.
usage: coherent_second_order.py SAMPLES N_CHECKS DELTA [matched|tonly]"""
import sys, json, numpy as np, time
from multiprocessing import Pool
from magic15.cultivation import Sim, build, second_order_sample

def work(args):
    seed, n, nc, d, mode = args
    te = {"matched": (d, -d), "inverse": (d, d)}.get(mode, (d, 0.0))   # matched = same-sign Z error on every T/T^dag (what the twirl models); inverse = T^dag exact inverse of the miscalibrated T
    rng = np.random.default_rng(seed); ideal = Sim(build(decompose=True, n_checks=nc)).ideal(rng)
    return second_order_sample(Sim(build(decompose=True, n_checks=nc), t_err=te), ideal, rng, n)

if __name__ == "__main__":
    n, nc, d = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]); mode = sys.argv[4] if len(sys.argv) > 4 else "matched"; t = time.time()
    with Pool(2) as P: res = P.map(work, [(300 + s, n // 2, nc, d, mode) for s in range(2)])
    N = sum(r[3] for r in res); mi = sum(r[0] * r[3] for r in res) / N; W = res[0][4]
    se = np.sqrt((sum(r[2] * r[3] for r in res) / N - mi ** 2) / N)
    out = dict(delta=d, mode=mode, n_checks=nc, samples=N, c2=W * W / 2 * mi, c2_se=W * W / 2 * se)
    print(json.dumps(out), f"{time.time()-t:.0f}s")
