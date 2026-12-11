"""First-order coefficient c1(delta) of (accepted, infidelity) with the coherent T miscalibration on, two checks. Outcomes of the random cat
measurements are sampled REPS times per fault; the spread over independent seeds is reported as the error."""
import sys, json, numpy as np, time
from multiprocessing import Pool
from magic15.cultivation import Sim, build, first_order

def work(args):
    d, seed, reps, nc, mode = args
    rng = np.random.default_rng(seed); ideal = Sim(build(decompose=True, n_checks=nc)).ideal(rng)
    return d, first_order(Sim(build(decompose=True, n_checks=nc), t_err=(d, d) if mode == "inverse" else (d, -d)), ideal, rng, reps=reps)[0]

if __name__ == "__main__":
    reps, nc, mode = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; deltas = [float(x) for x in sys.argv[4:]]; t = time.time()
    jobs = [(d, 1000 * s + int(d * 1000), reps, nc, mode) for d in deltas for s in range(2)]       # two independent seeds per delta
    with Pool(2) as P: res = P.map(work, jobs)
    out = {}
    for d in deltas:
        v = [r[1] for r in res if r[0] == d]; out[d] = dict(c1=float(np.mean(v)), spread=float(abs(v[0] - v[1]) / 2), runs=v)
        print(d, out[d])
    json.dump(out, open(f"scripts/coherent_first_order_x{nc}_{mode}_{'_'.join(str(d) for d in deltas)}.json", "w")); print(f"{time.time()-t:.0f}s")
