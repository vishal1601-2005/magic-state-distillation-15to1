"""Why the real-T and S-proxy Z_cZ_t first-order coefficients coincide.  (1) per-fault comparison of results/confound_{S,T}_ZZ.jsonl;
(2) candidate (fault, insertion-pair) matches with and without the span of the T-gate Z signatures;  (3) Pauli type of contributing faults.
Writes results/check_T_vs_S.json."""
import json, itertools, collections, numpy as np
from magic15.published import Sim, PairFilter, signature
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
rows = {k: {r["k"]: r for r in map(json.loads, open(f"results/confound_{k}_ZZ.jsonl"))} for k in "ST"}
common = sorted(set(rows["S"]) & set(rows["T"]))
d = [abs(rows["S"][k]["direct"] - rows["T"][k]["direct"]) for k in common]; tw = [abs(rows["S"][k]["twirl"] - rows["T"][k]["twirl"]) for k in common]
onlyT = sorted(set(rows["T"]) - set(rows["S"])); onlyS = sorted(set(rows["S"]) - set(rows["T"]))
S = Sim(P, t_gates=True); S.zzkind = "ZZ"; PF = PairFilter(S); F = PF.faults
CX = [i for i, o in enumerate(S.ops) if o[0] == "CX"]; xs = {t: signature(S, {}, None, {t}) for t in CX}
span = collections.Counter(); exact = collections.Counter(); sig = {k: PF.sig[k] for k in range(len(F))}
by_sig = collections.defaultdict(list)
for k, s in enumerate(PF.sig): by_sig[s].append(k)
by_cls = collections.defaultdict(list)
for k, c in enumerate(PF.cls): by_cls[c].append(k)
for a, b in itertools.combinations(CX, 2):
    v = xs[a] ^ xs[b]
    for k in by_cls.get(PF.reduce(v), []): span[k] += 1
    for k in by_sig.get(v, []): exact[k] += 1
contrib = [k for k in common if rows["T"][k]["direct"] > 1e-9]
extra = [k for k in span if span[k] > exact.get(k, 0)]
contrib_extra = [k for k in contrib if span[k] > exact.get(k, 0)]
print(S.ops[F[contrib[0]][0]])
out = dict(n_common=len(common), max_abs_diff_direct=max(d), max_abs_diff_twirl=max(tw), n_only_T=len(onlyT), n_only_S=len(onlyS),
           only_T_contribution=sum(rows["T"][k]["w"] * rows["T"][k]["direct"] for k in onlyT), only_S_contribution=sum(rows["S"][k]["w"] * rows["S"][k]["direct"] for k in onlyS),
           n_contributing=len(contrib), n_faults_with_T_span_extra_pairs=len(extra), n_contributing_with_extra_pairs=len(contrib_extra),
           n_T_gates=len(PF.tpos), dim_Z_signature_span=len(PF.basis))
json.dump(out, open("results/check_T_vs_S.json", "w"), indent=1); print(out)
