"""Which fault pairs cause the accepted-but-wrong shots (injection + decomposed H_XY check)? Tally by circuit region."""
import numpy as np, collections, json
from multiprocessing import Pool
from magic15.cultivation import Sim, build, locations, infidelity

def region(ops, i):
    j = i
    while j >= 0 and ops[j][0] in ("F1", "F2", "FX", "M"): j -= 1
    k = ops[j][0]; names = {"PREP": "inject", "CX": "cx", "T": "T", "TD": "Tdag", "H": "h", "R": "reset", "M": "meas"}
    # coarse position in the pipeline
    n = len(ops); first_cat = next(x for x, o in enumerate(ops) if o[0] == "R" and o[1] == 8)
    firstT = next(x for x, o in enumerate(ops) if o[0] == "T"); lastTD = max(x for x, o in enumerate(ops) if o[0] == "TD")
    catm = max(x for x, o in enumerate(ops) if o[0] == "M" and o[2].startswith("cat"))
    if i < first_cat: return "round1/enc"
    if i < firstT: return "check1 cat prep"
    lastcat = max(x for x, o in enumerate(ops) if o[0] == "M" and o[2].startswith("cat"))
    if i <= lastcat: return "checks (gates/cat/readout)"
    return "round2"

def work(seed):
    rng = np.random.default_rng(seed); sim = Sim(build(decompose=True, n_checks=2)); ideal = sim.ideal(rng)
    flat = [(i, c, w) for (i, nc, w) in locations(sim.ops) for c in range(1, nc + 1)]
    pr = np.array([f[2] for f in flat]); pr /= pr.sum(); tally = collections.Counter(); n = 0
    while n < 40000:
        a, b = rng.choice(len(flat), size=2, p=pr)
        if flat[a][0] == flat[b][0]: continue
        n += 1; ok, v = sim.run({flat[a][0]: flat[a][1], flat[b][0]: flat[b][1]}, rng, ideal)
        if ok:
            f = infidelity(v, ideal)
            if f > 1e-9:
                key = tuple(sorted((region(sim.ops, flat[a][0]), region(sim.ops, flat[b][0]))))
                tally[key] += f
    return tally

if __name__ == "__main__":
    with Pool(2) as P: res = P.map(work, [11, 12])
    t = collections.Counter()
    for r in res: t.update(r)
    tot = sum(t.values())
    for k, v in t.most_common(): print(f"{100*v/tot:5.1f}%  {k[0]}  +  {k[1]}")
