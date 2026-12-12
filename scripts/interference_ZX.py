"""Same amplitude-level analysis as interference_T.py for the coherent two-qubit error: exp(-i th/2 Z_c X_t) after every CX of the published d=3 CX circuit, real T.
Per depolarising fault f, only pairs of CX positions whose insertion signature matches f's (exact filter) can give an accepted wrong state at order th^2 in amplitude.
Appends one JSON line per fault f to results/interference_ZX.jsonl (resumable)."""
import json, os, itertools, collections, numpy as np
from magic15.published import Sim, PairFilter, signature
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"; OUT = "results/interference_ZX.jsonl"; os.makedirs("results", exist_ok=True)
S = Sim(P); PF = PairFilter(S); F = PF.faults; CX = [i for i, o in enumerate(S.ops) if o[0] == "CX"]
xs = {t: signature(S, {}, None, {t}) for t in CX}; by_f = collections.defaultdict(list); by_cls = collections.defaultdict(list)
for k, c in enumerate(PF.cls): by_cls[c].append(k)
for a, b in itertools.combinations(CX, 2):
    for k in by_cls.get(PF.reduce(xs[a] ^ xs[b]), []): by_f[k].append((a, b))
def analyse(k):
    op, code, w = F[k]; recs = {}; incoh = 0.0
    for a, b in by_f[k]:
        S.zzins = frozenset([a, b]); S.collect = []; S.zz = 0.0; S.run({op: code}); lead = (-0.5j) ** 2
        for rc, ps in S.collect:
            e = S.err_part(ps) * lead; recs[rc] = recs.get(rc, 0) + e; incoh += float(np.vdot(e, e).real)
    S.collect = None; S.zzins = frozenset()
    return dict(k=k, w=w, coh=sum(float(np.vdot(v, v).real) for v in recs.values()), twirl=incoh, n_pairs=len(by_f[k]))
if __name__ == "__main__":
    done = set(json.loads(l)["k"] for l in open(OUT)) if os.path.exists(OUT) else set()
    for k in sorted(by_f):
        if k in done: continue
        with open(OUT, "a") as fh: fh.write(json.dumps(analyse(k)) + "\n")
    rows = [json.loads(l) for l in open(OUT)]; A = sum(r["w"] * r["coh"] for r in rows); B = sum(r["w"] * r["twirl"] for r in rows)
    print(json.dumps(dict(n=len(rows), A_coh_over_th4=A, A_twirl_over_th4=B, ratio=A / B)))
