"""Pauli-twirled stand-in for the coherent T-gate miscalibration. A matched angle error delta on T and T^dag twirls to an independent Z fault with
probability q = sin^2(delta/2) after each of the 14 physical T/T^dag gates ('FZ' locations). Exact enumeration of the terms that involve q:
  c_q  : single FZ faults                      c_qq : pairs of FZ faults at distinct locations (q^2)
  c_pq : one FZ fault + one ordinary fault, weighted by that fault's relative weight (p q)
Each is sum of acc*(1-F). Compare with the coherent model: floor(delta) + c1(delta) p + c2(delta) p^2."""
import sys, json, itertools, numpy as np, time
from multiprocessing import Pool
from magic15.cultivation import Sim, build, locations, infidelity

NC = int(sys.argv[1]) if len(sys.argv) > 1 else 2
REPS = 2

def setup(seed):
    rng = np.random.default_rng(seed); sim = Sim(build(decompose=True, n_checks=NC, twirl=True)); ideal = sim.ideal(rng)
    fz = [i for i, o in enumerate(sim.ops) if o[0] == "FZ"]
    flat = [(i, c, w) for (i, nc, w) in locations(sim.ops) for c in range(1, nc + 1)]
    return rng, sim, ideal, fz, flat

def val(sim, faults, rng, ideal):
    acc = 0.0
    for _ in range(REPS):
        ok, v = sim.run(faults, rng, ideal)
        if ok: acc += infidelity(v, ideal)
    return acc / REPS

def work(args):
    seed, part = args
    rng, sim, ideal, fz, flat = setup(seed)
    if part == "q":
        c_q = sum(val(sim, {i: 1}, rng, ideal) for i in fz)
        c_qq = sum(val(sim, {i: 1, j: 1}, rng, ideal) for i, j in itertools.combinations(fz, 2))
        return ("q", c_q, c_qq)
    mine = fz[part::2] if isinstance(part, int) else fz
    tot = sum(w * val(sim, {i: 1, g: c}, rng, ideal) for i in mine for (g, c, w) in flat)
    return ("pq", tot)

if __name__ == "__main__":
    t = time.time()
    with Pool(2) as P: res = P.map(work, [(1, "q"), (2, 0), (3, 1)])
    c_q, c_qq = res[0][1], res[0][2]; c_pq = res[1][1] + res[2][1]
    out = dict(n_checks=NC, c_q=c_q, c_qq=c_qq, c_pq=c_pq)
    print(json.dumps(out), f"{time.time()-t:.0f}s"); json.dump(out, open(f"scripts/twirl_terms_x{NC}.json", "w"))
