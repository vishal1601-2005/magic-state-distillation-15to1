"""Leading-order amplitude floor with reset outcomes tagged, accumulated per measurement key (small on disk, resumable).
Families (CX circuit, Z_c X_t two-qubit rotations; each insertion carries (-i/2) x angle):
  T3   three Z insertions at T positions        -> delta^3
  T1Z2 one T insertion and two two-qubit Paulis -> delta theta^2
  Z4   four two-qubit Paulis                    -> theta^4
Usage: PYTHONPATH=. python scripts/amp_floor_accum.py FAMILY [i/n]  (sharding for Z4)     then      PYTHONPATH=. python scripts/amp_floor_combine.py
Each run checkpoints the running sum over sets to results/amp_cache/FAMILY.pkl every 20 sets and continues from it."""
import sys, os, json, itertools, pickle, numpy as np
from magic15.published import Sim, PairFilter, signature
fam_name = sys.argv[1]; shard = sys.argv[2] if len(sys.argv) > 2 else "0/1"; sh_i, sh_n = map(int, shard.split("/"))
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
S = Sim(P); PF = PairFilter(S); S.tag_resets = True
T = PF.tpos; ZS = dict(zip(T, PF.zsig)); CX = [i for i, o in enumerate(S.ops) if o[0] == "CX"]; XS = {c: signature(S, {}, None, {c}) for c in CX}
cf = f"results/amp_cache/{fam_name}_sets.json"
if os.path.exists(cf): sets = json.load(open(cf))
else:
    if fam_name == "T3": sets = [[list(c), []] for c in itertools.combinations(T, 3) if PF.reduce(ZS[c[0]] ^ ZS[c[1]] ^ ZS[c[2]]) == 0]
    elif fam_name == "T1Z2": sets = [[[t], [a, b]] for t in T for a, b in itertools.combinations(CX, 2) if PF.reduce(ZS[t] ^ XS[a] ^ XS[b]) == 0]
    else:
        sets = []
        for c in itertools.combinations(CX, 4):
            if PF.reduce(XS[c[0]] ^ XS[c[1]] ^ XS[c[2]] ^ XS[c[3]]) == 0: sets.append([[], list(c)])
    json.dump(sets, open(cf, "w"))
sets_all = sets; sets = sets_all[sh_i::sh_n]
print(fam_name, shard, len(sets), "sets", flush=True)
ck = f"results/amp_cache/{fam_name}.pkl" if sh_n == 1 else f"results/amp_cache/{fam_name}_shard{sh_i}of{sh_n}.pkl"
state = pickle.load(open(ck, "rb")) if os.path.exists(ck) else dict(done=0, sums={})
def save():
    pickle.dump(state, open(ck + ".tmp", "wb")); os.replace(ck + ".tmp", ck)
for k in range(state["done"], len(sets)):
    zs, cs = sets[k]
    S.zins = frozenset(zs); S.zzins = frozenset(cs); S.collect = []; S.run({})
    for rc, ps in S.collect:
        e = S.err_part(ps); state["sums"][rc] = state["sums"].get(rc, 0) + e
    S.collect = None; state["done"] = k + 1
    if (k + 1) % 20 == 0: save(); print(fam_name, k + 1, len(state["sums"]), flush=True)
save(); print("finished", fam_name, flush=True)
