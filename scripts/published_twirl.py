"""Pauli-twirl model of a T-gate rotation error vs the exact coherent error, on the published d=3 circuit (exact).
Twirl: a Z fault with probability q = sin^2(d/2) after each of the 15 T/T-dagger gates. 
(a) p=0 floor of the twirl model: exact sum over subsets of <=4 Z faults.  (b) c_pq: coefficient of p*q = sum_f w_f sum_t inf({f, Z_t})."""
import json, itertools, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
S = Sim(P); T = [i for i, o in enumerate(S.ops) if o[0] in ("T", "TD")]; F = PairFilter(S).faults

def sub(k):
    S.zins = frozenset(k); return k, S.run({})
def pq(part):
    s = Sim(P); tot = 0.0
    for n, (op, code, w) in enumerate(F[part::2]):
        for t in T: s.zins = frozenset([t]); tot += w * s.run({op: code})[1]
    return tot
if __name__ == "__main__":
    subs = [c for k in range(5) for c in itertools.combinations(T, k)]
    with Pool(2) as pool:
        r = pool.map(sub, subs, chunksize=50); cpq = sum(pool.map(pq, [0, 1]))
    res = {"n_T": len(T), "cpq": cpq, "floor_twirl": {}}
    for d in (0.02, 0.05, 0.1):
        q = np.sin(d / 2) ** 2; a = i_ = 0.0
        for k, (acc, inf) in r:
            pr = q ** len(k) * (1 - q) ** (len(T) - len(k)); a += pr * acc; i_ += pr * inf
        res["floor_twirl"][d] = dict(q=q, infid_per_accepted=i_ / a, acc=a)
    json.dump(res, open("scripts/published_twirl.json", "w"), indent=1); print(json.dumps(res, indent=1))
