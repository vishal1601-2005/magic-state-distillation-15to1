"""Amplitude-level floor sums with reset outcomes tagged (Sim.tag_resets), so that the sums over inserted-Pauli runs are valid.
Two-qubit class, CX circuit with Z_c X_t rotations: the floor at lowest order is (theta/2)^8 * sum_keys || sum_{4-sets} e_set ||^2, e_set = accepted error part of the run with the four Paulis inserted.
Expected: B/theta^8 = 1.088 (direct exact runs); the untagged sum gave 2.55.
Resumable: each set is stored in results/amp_cache/<tag>/<k>.pkl, finished sets are skipped.  Usage: PYTHONPATH=. python scripts/amp_floor_tagged.py [tag=1|0]"""
import sys, os, json, itertools, pickle, numpy as np
from magic15.published import Sim, PairFilter, signature
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
TAG = (sys.argv[1] if len(sys.argv) > 1 else "1") == "1"
D = f"results/amp_cache/zx4_{'tag' if TAG else 'merged'}"; os.makedirs(D, exist_ok=True)
S = Sim(P); PF = PairFilter(S); S.tag_resets = TAG
pos = [i for i, o in enumerate(S.ops) if o[0] == "CX"]; xs = {c: signature(S, {}, None, {c}) for c in pos}
cf = "results/amp_cache/zx4_cands.json"
if os.path.exists(cf): cand = [tuple(c) for c in json.load(open(cf))]
else:
    cand = []
    for cs in itertools.combinations(pos, 4):
        v = xs[cs[0]] ^ xs[cs[1]] ^ xs[cs[2]] ^ xs[cs[3]]
        if PF.reduce(v) == 0: cand.append(cs)
    json.dump(cand, open(cf, "w"))
print("candidates", len(cand), flush=True)
for k, cs in enumerate(cand):
    fn = f"{D}/{k}.pkl"
    if os.path.exists(fn): continue
    S.zzins = frozenset(cs); S.collect = []; S.run({})
    d = {rc: S.err_part(ps) for rc, ps in S.collect}; S.collect = None
    pickle.dump(d, open(fn + ".tmp", "wb")); os.replace(fn + ".tmp", fn)
    if k % 10 == 0: print(k, flush=True)
tot = {}; inc = 0.0
for k in range(len(cand)):
    for rc, e in pickle.load(open(f"{D}/{k}.pkl", "rb")).items():
        tot[rc] = tot.get(rc, 0) + e; inc += float(np.vdot(e, e).real)
coh = sum(float(np.vdot(v, v).real) for v in tot.values())
res = dict(tagged=TAG, sets=len(cand), coherent_sum=coh, incoherent_sum=inc, B_over_theta8=coh / 256, twirl_like=inc / 256)
print(res); json.dump(res, open(f"results/amp_floor_zx4_{'tag' if TAG else 'merged'}.json", "w"), indent=1)
