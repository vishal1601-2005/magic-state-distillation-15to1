"""Exact second-order coefficient c2 of the logical error per accepted shot for the published distance-3 cultivation circuit (real T gates).
Target (Wan & Zapirain, arXiv:2609.18922): P_L = 32/75 x^2 + ..., x = p/(1-p), so c2 = 32/75 = 0.426667.
c2 = sum over unordered pairs of faults at distinct locations of w_f w_g * (accepted-mass-weighted infidelity of that fault pair); every location fails with
total probability p, w = relative weight of one fault at that location. Pairs are restricted by the exact necessary condition in magic15/published.py."""
import sys, json, time, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter

P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"

def work(args):
    part, nparts = args
    s = Sim(P); f = PairFilter(s); F = f.faults
    cand = [(a, b) for a in range(len(F)) for b in range(a + 1, len(F)) if f.cls[a] == f.cls[b] and F[a][0] != F[b][0]]
    mine = cand[part::nparts]; c2 = 0.0; acc_w = 0.0; top = []; t = time.time()
    for n, (a, b) in enumerate(mine):
        acc, inf = s.run({F[a][0]: F[a][1], F[b][0]: F[b][1]})
        w = F[a][2] * F[b][2]; c2 += w * inf; acc_w += w * acc
        if inf > 1e-6: top.append((w * inf, F[a][0], F[a][1], F[b][0], F[b][1], acc, inf))
        if n % 5000 == 0: print(f"part {part}: {n}/{len(mine)} c2_partial={c2:.5f} ({time.time()-t:.0f}s)", flush=True)
    return dict(c2=c2, acc_w=acc_w, pairs=len(mine), total_candidates=len(cand), top=sorted(top, reverse=True)[:200], n_harmful=len(top))

if __name__ == "__main__":
    nparts = 2; t = time.time()
    with Pool(nparts) as pool: res = pool.map(work, [(k, nparts) for k in range(nparts)])
    c2 = sum(r["c2"] for r in res); out = dict(c2=c2, target=32 / 75, ratio=c2 / (32 / 75), pairs=sum(r["pairs"] for r in res),
        n_harmful=sum(r["n_harmful"] for r in res), top=sorted(sum((r["top"] for r in res), []), reverse=True)[:100], seconds=time.time() - t)
    json.dump(out, open("scripts/published_d3_c2.json", "w")); print(json.dumps({k: v for k, v in out.items() if k != "top"}))
