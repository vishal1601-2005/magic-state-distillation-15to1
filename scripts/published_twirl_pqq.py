"""Pauli-twirl model of the coherent two-qubit error on the real-T published circuit, at the order that matches the exact first-order term: p*q^2.
c_pqq = sum_f w_f sum_{a<b} inf(f, ZX_a, ZX_b) over all single faults f and pairs of CX positions (Z_c X_t faults), restricted by the exact GF(2) necessary condition
(validated on random excluded triples). Twirl first-order coefficient: A_tw = q^2 c_pqq + O(q^3), q = sin^2(theta/2)."""
import json, itertools, collections, random, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter, signature
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
S = Sim(P); PF = PairFilter(S); F = PF.faults; CX = [i for i, o in enumerate(S.ops) if o[0] == "CX"]
def run(a):
    k, x, y = a; S.zz = 0.0; S.zzins = frozenset([x, y]); return F[k][2] * S.run({F[k][0]: F[k][1]})[1]
if __name__ == "__main__":
    xs = {t: signature(S, {}, None, {t}) for t in CX}; bycls = collections.defaultdict(list)
    for k, c in enumerate(PF.cls): bycls[c].append(k)
    cands = [(k, a, b) for a, b in itertools.combinations(CX, 2) for k in bycls.get(PF.reduce(xs[a] ^ xs[b]), [])]
    cs = set(cands); rnd = random.Random(1); excl = []
    while len(excl) < 1500:
        t = (rnd.randrange(len(F)), *sorted(rnd.sample(CX, 2)))
        if t not in cs: excl.append(t)
    with Pool(2) as pool:
        mx = max(pool.map(run, excl, chunksize=50)); tot = sum(pool.map(run, cands, chunksize=100))
    res = dict(n_candidates=len(cands), excluded_max_contribution=mx, c_pqq=tot)
    for th in (0.01 * np.pi, 0.015 * np.pi, 0.02 * np.pi):
        q = np.sin(th / 2) ** 2; res[f"A_twirl_{th/np.pi:.3f}pi"] = q * q * tot
    json.dump(res, open("scripts/published_twirl_pqq.json", "w"), indent=1); print(json.dumps(res, indent=1))
