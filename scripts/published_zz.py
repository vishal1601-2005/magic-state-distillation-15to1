"""Coherent two-qubit gate error on the published d=3 cultivation circuit: real T circuit vs the S-proxy circuit (the one used by Hines et al.,
arXiv:2603.18457), exact vs Pauli twirl. Every CX (= H_t CZ H_t) gets a coherent over-rotation exp(-i th/2 Z_c X_t) (the CZ-native ZZ error);
twirl = Z_c X_t fault with q = sin^2(th/2). Quantities: floor at p=0, and first-order-in-p terms summed over single faults that are
accepted on their own (faults detected on their own are not included on either side, so the comparison is like for like)."""
import os, json, itertools, numpy as np, time
from multiprocessing import Pool
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"; TH = 0.05
_s = {}
def sim(tg):
    if tg not in _s: _s[tg] = Sim(P, t_gates=tg)
    return _s[tg]
S0 = Sim(P); F = PairFilter(S0).faults; CX = [i for i, o in enumerate(S0.ops) if o[0] == "CX"]
ACC = [f for f in F if S0.run({f[0]: f[1]})[0] > 1e-12]

def coh(a):                      # coherent: floor ('floor') or single fault + coherent rotation
    tg, f = a; s = sim(tg); s.zz = TH
    if f is None: return s.run({})
    return (f[2],) + s.run({f[0]: f[1]})
def tw_sub(a):
    tg, k = a; s = sim(tg); s.zz = 0.0; s.zzins = frozenset(k); return s.run({})
def tw_pq(a):
    tg, f, t = a; s = sim(tg); s.zz = 0.0; s.zzins = frozenset([t]); r = s.run({f[0]: f[1]}); return f[2] * r[1]

if __name__ == "__main__":
    res = {"theta": TH, "q": float(np.sin(TH / 2) ** 2), "n_cx": len(CX), "n_accepted_single_faults": len(ACC)}; t0 = time.time()
    with Pool(2) as pool:
        for tg, name in ((False, "S"), (True, "T")):
            if name == "S" and os.path.exists("scripts/published_zz_S_coh.json"): res["coh_S"] = json.load(open("scripts/published_zz_S_coh.json"))   # computed by the first run of this script
            else:
                r = pool.map(coh, [(tg, None)] + [(tg, f) for f in ACC], chunksize=8)
                res[f"coh_{name}"] = dict(acc0=r[0][0], floor=r[0][1], c1=sum(w * i for w, a, i in r[1:])); print(name, "coh", res[f"coh_{name}"], time.time() - t0, flush=True)
            q = res["q"]; r = pool.map(tw_sub, [(tg, c) for k in range(4) for c in itertools.combinations(CX, k)], chunksize=200)
            subs = [c for k in range(4) for c in itertools.combinations(CX, k)]; a = i_ = 0.0
            for c, (acc, inf) in zip(subs, r):
                pr = q ** len(c) * (1 - q) ** (len(CX) - len(c)); a += pr * acc; i_ += pr * inf
            res[f"tw_floor_{name}"] = i_ / a; print(name, "twirl floor", i_ / a, time.time() - t0, flush=True)
            cpq = sum(pool.map(tw_pq, [(tg, f, t) for f in ACC for t in CX], chunksize=200)); res[f"tw_cpq_{name}"] = cpq; print(name, "cpq", cpq, time.time() - t0, flush=True)
            json.dump(res, open("scripts/published_zz.json", "w"), indent=1)
