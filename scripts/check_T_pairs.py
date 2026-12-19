"""Second-order check: 150 random fault pairs from results/sproxy_pairs_cx_0.02.jsonl run on the real-T circuit with the Z_cZ_t over-rotation (theta=0.02 pi);
compares (accepted, accepted-and-logical-error) masses with the S-proxy values.  Writes results/check_T_pairs.json."""
import json, random, numpy as np
from magic15.published import Sim
from scripts.twirl_exact_wht import vectors
S0, zz, fl = vectors("cx"); P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
T = Sim(P, t_gates=True); T.zzkind = "ZZ"; T.zz = 0.02 * np.pi
rows = [json.loads(l) for l in open("results/sproxy_pairs_cx_0.02.jsonl")]; random.seed(1); pick = random.sample(rows, 150)
res = []
for r in pick:
    fa, fb = fl[r["a"]], fl[r["b"]]; acc, e = T.run({fa[0]: fa[1], fb[0]: fb[1]}); res.append(dict(a=r["a"], b=r["b"], eS=r["e"], eT=e, accS=r["acc"], accT=acc))
rel = [abs(x["eT"] - x["eS"]) / max(x["eS"], 1e-30) for x in res if x["eS"] > 1e-12]
out = dict(n=len(res), n_nonzero=len(rel), max_rel_diff_e=max(rel), median_rel_diff_e=float(np.median(rel)), sum_eS=sum(x["eS"] for x in res), sum_eT=sum(x["eT"] for x in res))
json.dump(dict(summary=out, rows=res), open("results/check_T_pairs.json", "w")); print(out)
