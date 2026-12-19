"""Direct exact runs on the S-proxy circuit (Clifford gates, no T) with a coherent two-qubit over-rotation after every two-qubit gate and one ordinary fault.
For every single fault f: (accepted mass, accepted-and-logical-error mass) at angle theta, plus the fault-free baseline.  Output: JSON lines, resumable.
Usage: PYTHONPATH=. python scripts/s_proxy_runs.py {cx|cz} [theta_over_pi=0.02] [nproc=2]
cx: exp(-i th/2 Z_c Z_t) after each CX (= R_Z(th) on the target before it, the Hou-Ravi model); cz: exp(-i th/2 Z_a Z_b) after each CZ (uniform weights)."""
import sys, os, json, time, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter
which = sys.argv[1]; thp = float(sys.argv[2]) if len(sys.argv) > 2 else 0.02; npr = int(sys.argv[3]) if len(sys.argv) > 3 else 2
P = {"cx": "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim", "cz": "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"}[which]
S = Sim(P, t_gates=False); S.zzkind = "ZZ"; TH = thp * np.pi
F = PairFilter(S).faults
def run(k):
    S.zz = TH; f = F[k]; a, e = S.run({f[0]: f[1]}); return k, a, e
if __name__ == "__main__":
    out = f"results/sproxy_{which}_{thp}.jsonl"; done = set()
    if os.path.exists(out):
        for l in open(out): done.add(json.loads(l)["k"])
    S.zz = TH; a0, e0 = S.run({}); json.dump(dict(theta=TH, a0=a0, e0=e0, n=len(F)), open(out.replace(".jsonl", "_base.json"), "w"))
    todo = [k for k in range(len(F)) if k not in done]; t0 = time.time()
    with Pool(npr) as pool, open(out, "a") as fh:
        for n, (k, a, e) in enumerate(pool.imap_unordered(run, todo, chunksize=4)):
            fh.write(json.dumps(dict(k=k, a=a, e=e)) + "\n"); fh.flush()
            if n % 100 == 0: print(n, len(todo), time.time() - t0, flush=True)
