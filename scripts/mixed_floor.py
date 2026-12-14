"""Floor at p = 0 when T-gate error delta and two-qubit error theta act together (CZ circuit, real T). Leading amplitude classes (units of (-i/2)^n):
(3 T-insertions, 0 ZZ): 35 sets, amplitude ~ delta^3 ; (1 T, 2 ZZ): amplitude ~ delta theta^2 ; (0 T, 4 ZZ): amplitude ~ theta^4.
Per measurement record the amplitudes of all failing sets add; floor = sum over records |c30 d^3 + c12 d t^2 + c04 t^4|^2. Prints counts and writes results/mixed_floor.json."""
import sys, json, itertools, numpy as np
from magic15.published import Sim, PairFilter, signature
P = "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"
def classes():
    S = Sim(P, p0=0.001); PF = PairFilter(S); T = PF.tpos; CZ = [i for i, o in enumerate(S.ops) if o[0] == "CZ"]
    xs = {c: signature(S, {}, None, {c}) for c in CZ}
    def amp(zs, cs):
        S.zins = frozenset(zs); S.zzins = frozenset(cs); S.collect = []; S.run({}); out = {}
        for rc, ps in S.collect: out[rc] = out.get(rc, 0) + S.err_part(ps) * (-0.5j) ** (len(zs) + len(cs))
        return out
    def zz_sets(j):
        for cs in itertools.combinations(CZ, j):
            v = 0
            for c in cs: v ^= xs[c]
            if PF.reduce(v) == 0: yield cs
    C = {"30": {}, "12": {}, "04": {}}; cnt = {}
    def add(key, d): 
        for rc, e in d.items(): C[key][rc] = C[key].get(rc, 0) + e
    n = 0
    for zs in itertools.combinations(T, 3): a = amp(zs, ()); n += bool(a and any(np.vdot(e, e).real > 1e-20 for e in a.values())); add("30", a)
    cnt["30"] = n; n = 0
    for cs in zz_sets(2):
        for t in T: a = amp((t,), cs); n += any(np.vdot(e, e).real > 1e-20 for e in a.values()); add("12", a)
    cnt["12"] = n; n = 0
    for cs in zz_sets(4): a = amp((), cs); n += any(np.vdot(e, e).real > 1e-20 for e in a.values()); add("04", a)
    cnt["04"] = n
    return C, cnt
def predict(C, d, t):
    recs = set().union(*[set(v) for v in C.values()]); tot = 0.0
    for r in recs:
        e = sum((C[k].get(r, 0) * f for k, f in (("30", d ** 3), ("12", d * t ** 2), ("04", t ** 4))), 0)
        tot += float(np.vdot(e, e).real)
    return tot
if __name__ == "__main__":
    C, cnt = classes(); print("failing sets", cnt)
    pred = {}
    for d in (0.005, 0.01, 0.02, 0.04):
        for t in (0.0025, 0.005, 0.01, 0.02): pred[f"{d}_{t}"] = predict(C, d, t * np.pi)
    json.dump({"failing_sets": cnt, "predicted_floor": pred}, open("results/mixed_floor.json", "w"), indent=1); print(pred)
