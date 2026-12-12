"""Amplitude-level (interference) analysis of the T-gate rotation error, first order in p, on the published d=3 circuit.
Expand every T/T-dagger rotation error: diag(1, e^{i d}) ~ cos(d/2) - i sin(d/2) Z.  For one depolarising fault f the accepted, logically-wrong part of the state is, to order d^2 in amplitude,
    psi_err = sum_{S, |S|<=2} (-i d/2)^{|S|} psi_err(f, Z_S)      (Z insertions at the T positions in S; same measurement record for all S)
Coherent: inf_f = sum_records || sum_S (-i d/2)^{|S|} psi_err,rec(S) ||^2 ; twirl: sum_records sum_S (d/2)^{2|S|} ||psi_err,rec(S)||^2 (probabilities add).
Both are leading-order (d^4) coefficients per fault; summed with fault weights they give A_coh/d^4 and A_tw/d^4.  Appends one JSON line per fault to results/interference_T.jsonl; resumable."""
import json, os, itertools, numpy as np
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"; OUT = "results/interference_T.jsonl"; os.makedirs("results", exist_ok=True)
S = Sim(P); PF = PairFilter(S); F = PF.faults; T = PF.tpos
subsets = [()] + [(a,) for a in T] + list(itertools.combinations(T, 2))
def analyse(k):
    op, code, w = F[k]; recs = {}; incoh = 0.0
    for sub in subsets:
        S.zins = frozenset(sub); S.collect = []; S.run({op: code}); lead = (-0.5j) ** len(sub)         # amplitude coefficient per unit d^|S|
        for rc, ps in S.collect:
            e = S.err_part(ps) * lead; recs[rc] = recs.get(rc, 0) + e; incoh += float(np.vdot(e, e).real)
    S.collect = None; coh = sum(float(np.vdot(v, v).real) for v in recs.values())
    return dict(k=k, w=w, coh=coh, twirl=incoh)
if __name__ == "__main__":
    done = set(json.loads(l)["k"] for l in open(OUT)) if os.path.exists(OUT) else set()
    for k in [k for k, c in enumerate(PF.cls) if c == 0]:
        if k in done: continue
        r = analyse(k)
        with open(OUT, "a") as fh: fh.write(json.dumps(r) + "\n")
    rows = [json.loads(l) for l in open(OUT)]
    A = sum(r["w"] * r["coh"] for r in rows); B = sum(r["w"] * r["twirl"] for r in rows)
    print(json.dumps(dict(n=len(rows), A_coh_over_d4=A, A_twirl_over_d4=B, ratio=A / B)))
