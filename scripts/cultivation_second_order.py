"""Second-order coefficient of (accepted, infidelity-weighted) probability for injection + H_XY check, by importance sampling of fault pairs."""
import sys, json, numpy as np, time
from multiprocessing import Pool
from magic15.cultivation import Sim, build, second_order_sample

def work(args):
    seed, n, with_check, dec, nc = args
    rng = np.random.default_rng(seed); sim = Sim(build(with_check=with_check, decompose=dec, n_checks=nc)); ideal = sim.ideal(rng)
    return second_order_sample(sim, ideal, rng, n)

if __name__ == "__main__":
    n = int(sys.argv[1]); with_check = sys.argv[2] == "check"; dec = len(sys.argv) > 3 and sys.argv[3] == "decomposed"; nc = int(sys.argv[4]) if len(sys.argv) > 4 else 1; jobs = 2
    t = time.time()
    with Pool(jobs) as P: res = P.map(work, [(100 + s, n // jobs, with_check, dec, nc) for s in range(jobs)])
    N = sum(r[3] for r in res); mean_inf = sum(r[0] * r[3] for r in res) / N; mean_acc = sum(r[1] * r[3] for r in res) / N
    m2 = sum(r[2] * r[3] for r in res) / N; W = res[0][4]; L = res[0][5]
    se = np.sqrt((m2 - mean_inf ** 2) / N)
    c2, c2se = W * W / 2 * mean_inf, W * W / 2 * se
    out = dict(check=with_check, decomposed=dec, n_checks=nc, samples=N, locations=L, W=W, c2=c2, c2_se=c2se, mean_pair_acceptance=mean_acc)
    print(json.dumps(out), f"{time.time()-t:.0f}s")
    json.dump(out, open(f"scripts/second_order_{'check' if with_check else 'nocheck'}{'_decomposed' if dec else ''}{'_x%d' % nc if nc > 1 else ''}.json", "w"))
