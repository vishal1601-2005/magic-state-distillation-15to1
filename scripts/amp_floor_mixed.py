"""Leading-order amplitude floor for T-gate rotation delta and two-qubit rotation theta acting together (CX circuit, Z_c X_t rotations), reset outcomes tagged.
Insertion families (each insertion carries (-i/2) times the angle): T3 = three Z insertions at T positions (delta^3), T1Z2 = one T and two two-qubit Paulis (delta theta^2), Z4 = four two-qubit Paulis (theta^4).
Per measurement key the error amplitude is a = A_T3 d^3 + A_T1Z2 d t^2 + A_Z4 t^4 (A's: sums of accepted error parts over the sets); the floor is a^T G a with G_ij = sum_keys <A_i, A_j>.
Resumable (each set cached in results/amp_cache/<family>/); run:  PYTHONPATH=. python scripts/amp_floor_mixed.py   (the Z4 sets are shared with scripts/amp_floor_tagged.py 1)"""
import sys, os, json, itertools, pickle, numpy as np
from magic15.published import Sim, PairFilter, signature
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
S = Sim(P); PF = PairFilter(S); S.tag_resets = True
T = PF.tpos; ZS = dict(zip(T, PF.zsig)); CX = [i for i, o in enumerate(S.ops) if o[0] == "CX"]; XS = {c: signature(S, {}, None, {c}) for c in CX}
fam = {}
fam["T3"] = [((a, b, c), ()) for a, b, c in itertools.combinations(T, 3) if PF.reduce(ZS[a] ^ ZS[b] ^ ZS[c]) == 0]
fam["T1Z2"] = [((t,), (a, b)) for t in T for a, b in itertools.combinations(CX, 2) if PF.reduce(ZS[t] ^ XS[a] ^ XS[b]) == 0]
print({k: len(v) for k, v in fam.items()}, flush=True)
for name, sets in fam.items():
    D = f"results/amp_cache/{name}"; os.makedirs(D, exist_ok=True)
    for k, (zs, cs) in enumerate(sets):
        fn = f"{D}/{k}.pkl"
        if os.path.exists(fn): continue
        S.zins = frozenset(zs); S.zzins = frozenset(cs); S.collect = []; S.run({})
        d = {rc: S.err_part(ps) for rc, ps in S.collect}; S.collect = None
        pickle.dump(d, open(fn + ".tmp", "wb")); os.replace(fn + ".tmp", fn)
        if k % 20 == 0: print(name, k, flush=True)
json.dump({k: len(v) for k, v in fam.items()}, open("results/amp_cache/family_sizes.json", "w"))
