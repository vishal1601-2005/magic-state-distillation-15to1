"""Check the per-fault coefficients of results/interference_{T,ZX}.jsonl (amplitude-level sums over inserted-Pauli runs) against direct exact runs at a small angle.
For each fault f with a nonzero coefficient: the direct accepted-and-logical-error mass at the angle divided by angle^4, against the stored coh.
Usage: PYTHONPATH=. python scripts/validate_perfault_direct.py {T|ZX} angle   (T: delta in rad; ZX: theta/pi).  Writes results/perfault_direct_check_{T|ZX}.json."""
import json, sys, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
KIND = sys.argv[1]; ANG = float(sys.argv[2]) * (np.pi if KIND == "ZX" else 1.0)
S = Sim(P, t_err=(ANG, ANG)) if KIND == "T" else Sim(P); F = PairFilter(Sim(P)).faults
def run(r):
    if KIND == "ZX": S.zz = ANG
    f = F[r["k"]]; a, e = S.run({f[0]: f[1]}); return r["k"], e / ANG ** 4
if __name__ == "__main__":
    rows = [r for r in map(json.loads, open(f"results/interference_{KIND}.jsonl")) if r["coh"] > 1e-20 or r["twirl"] > 1e-20]
    with Pool(2) as pool: res = dict(pool.map(run, rows, chunksize=2))
    out = [dict(k=r["k"], w=r["w"], coh=r["coh"], twirl=r["twirl"], direct=res[r["k"]]) for r in rows]
    rel = np.array([(o["direct"] - o["coh"]) / o["coh"] for o in out if o["coh"] > 1e-20])
    summ = dict(kind=KIND, angle=ANG, n=len(out), n_coh_nonzero=int(len(rel)), max_abs_rel=float(np.abs(rel).max()), median_rel=float(np.median(rel)),
                sum_coh=sum(o["w"] * o["coh"] for o in out), sum_direct=sum(o["w"] * o["direct"] for o in out), sum_twirl=sum(o["w"] * o["twirl"] for o in out))
    json.dump(dict(summary=summ, rows=out), open(f"results/perfault_direct_check_{KIND}.json", "w"), indent=0); print(summ)
