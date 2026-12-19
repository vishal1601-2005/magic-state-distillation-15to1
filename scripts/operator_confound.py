"""Separate the effect of the rotation operator (Z_c X_t or Z_c Z_t after each CX) from the effect of the T gates on the first-order coefficient A.
For circuit {T (real T gates), S (S proxy)} and operator {ZX, ZZ} on the published d=3 CX circuit:
  twirl  = sum_f w_f * sum over insertion pairs matching fault f of |amplitude|^2   (coefficient of theta^4; every insertion is a physical fault)
  exact  = sum_f w_f * e_f(theta)/theta^4 from direct runs with the coherent rotation, at theta = TH*pi (small angle)
  n1     = number of faults whose class equals a single insertion's (would give a theta^2 term)
Usage: PYTHONPATH=. python scripts/operator_confound.py {T|S} {ZX|ZZ} [theta_over_pi=0.005]   Writes results/confound_{circ}_{op}.json (resumable via .jsonl)."""
import sys, os, json, itertools, collections, time, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter, signature
CIRC, OP = sys.argv[1], sys.argv[2]; TH = (float(sys.argv[3]) if len(sys.argv) > 3 else 0.005) * np.pi
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
S = Sim(P, t_gates=(CIRC == "T")); S.zzkind = OP
PF = PairFilter(S)
if CIRC == "S": PF.basis = []; PF.cls = list(PF.sig)         # no T gates: the signature must match exactly
F = PF.faults; CX = [i for i, o in enumerate(S.ops) if o[0] == "CX"]
xs = {t: signature(S, {}, None, {t}) for t in CX}
by_cls = collections.defaultdict(list); by_f = collections.defaultdict(list)
for k, c in enumerate(PF.cls): by_cls[c].append(k)
for a, b in itertools.combinations(CX, 2):
    for k in by_cls.get(PF.reduce(xs[a] ^ xs[b]), []): by_f[k].append((a, b))
n1 = sorted(set(k for t in CX for k in by_cls.get(PF.reduce(xs[t]), [])))
def work(k):
    op, code, w = F[k]; incoh = 0.0
    for a, b in by_f[k]:
        S.zzins = frozenset([a, b]); S.collect = []; S.zz = 0.0; S.run({op: code})
        for rc, ps in S.collect: e = S.err_part(ps) * (-0.5j) ** 2; incoh += float(np.vdot(e, e).real)
    S.collect = None; S.zzins = frozenset(); S.zz = TH; a, e = S.run({op: code})
    return dict(k=k, w=w, twirl=incoh, direct=e / TH ** 4, acc=a)
if __name__ == "__main__":
    out = f"results/confound_{CIRC}_{OP}.jsonl"; done = {}
    if os.path.exists(out):
        for l in open(out): r = json.loads(l); done[r["k"]] = r
    todo = [k for k in sorted(by_f) if k not in done]; t0 = time.time()
    with Pool(2) as pool, open(out, "a") as fh:
        for n, r in enumerate(pool.imap_unordered(work, todo, chunksize=2)):
            done[r["k"]] = r; fh.write(json.dumps(r) + "\n"); fh.flush()
            if n % 20 == 0: print(n, len(todo), round(time.time() - t0), flush=True)
    rows = list(done.values()); A = sum(r["w"] * r["direct"] for r in rows); B = sum(r["w"] * r["twirl"] for r in rows)
    S.zz = TH; S.zzins = frozenset(); a0, e0 = S.run({})
    s = dict(circuit=CIRC, op=OP, theta_over_pi=TH / np.pi, n_faults=len(rows), n_single_insertion_faults=len(n1), A_exact_over_th4=A, A_twirl_over_th4=B, ratio=A / B, floor_exact_over_th8=e0 / TH ** 8)
    json.dump(s, open(f"results/confound_{CIRC}_{OP}.json", "w"), indent=1); print(s)
