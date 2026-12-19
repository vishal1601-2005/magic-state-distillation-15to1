"""Logical action of the failing (fault, Z_cZ_t-insertion pair) sets of the CX circuit.  For every pair whose detector signature matches the fault exactly (zero S-proxy signature),
run the S proxy (ideal state |+i>_L: X_L and Z_L fail with probability 1, Y_L with 0) and the real-T circuit (ideal |T>_L: Z_L fails with probability 1, X_L and Y_L with 1/2)
and compare the error mass of the accepted state.  mT/mS = 1 -> Z_L, 1/2 -> X_L, mS = 0 and mT > 0 -> Y_L.   A random subset of NJOBS sets can be used. Writes results/classify_logical_action.json (resumable)."""
import json, os, sys, itertools, collections, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter, signature
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
SIM = {c: Sim(P, t_gates=(c == "T")) for c in "ST"}
for s in SIM.values(): s.zzkind = "ZZ"
PF = PairFilter(SIM["T"]); F = PF.faults; CX = [i for i, o in enumerate(SIM["T"].ops) if o[0] == "CX"]
xs = {t: signature(SIM["T"], {}, None, {t}) for t in CX}; by_sig = collections.defaultdict(list)
for k, s in enumerate(PF.sig): by_sig[s].append(k)
rows = {k: json.loads(l) for k, l in ((json.loads(l)["k"], l) for l in open("results/confound_T_ZZ.jsonl"))}
contrib = sorted(k for k, r in rows.items() if r["direct"] > 1e-9)
jobs = [(k, a, b) for a, b in itertools.combinations(CX, 2) for k in by_sig.get(xs[a] ^ xs[b], []) if k in rows and rows[k]["direct"] > 1e-9]
import random; random.seed(0); random.shuffle(jobs); jobs = jobs[:int(os.environ.get("NJOBS", len(jobs)))]
def mass(c, k, a, b):
    S = SIM[c]; op, code, w = F[k]; S.zzins = frozenset([a, b]); S.collect = []; S.zz = 0.0; S.run({op: code}); m = 0.0
    for rc, ps in S.collect: e = S.err_part(ps); m += float(np.vdot(e, e).real)
    S.collect = None; S.zzins = frozenset(); return m
def work(j): k, a, b = j; return k, a, b, mass("S", k, a, b), mass("T", k, a, b)
if __name__ == "__main__":
    print(len(contrib), len(jobs), flush=True)
    out = "results/classify_logical_action.jsonl"; done = set()
    if os.path.exists(out): done = {(r["k"], r["a"], r["b"]) for r in map(json.loads, open(out))}
    todo = [j for j in jobs if j not in done]
    with Pool(2) as pool, open(out, "a") as fh:
        for n, (k, a, b, mS, mT) in enumerate(pool.imap_unordered(work, todo, chunksize=8)):
            fh.write(json.dumps(dict(k=k, a=a, b=b, mS=mS, mT=mT)) + "\n"); fh.flush()
            if n % 200 == 0: print(n, len(todo), flush=True)
    R = [json.loads(l) for l in open(out)]; cls = collections.Counter(); wt = collections.Counter()
    for r in R:
        c = "none" if r["mS"] < 1e-9 and r["mT"] < 1e-9 else "Y_L" if r["mS"] < 1e-9 else "Z_L" if abs(r["mT"] / r["mS"] - 1) < 1e-6 else "X_L" if abs(r["mT"] / r["mS"] - 0.5) < 1e-6 else "other"
        cls[c] += 1; wt[c] += rows[r["k"]]["w"]
    json.dump(dict(n_pairs=len(R), counts=cls, weighted=wt), open("results/classify_logical_action.json", "w"), indent=1); print(cls, wt)
