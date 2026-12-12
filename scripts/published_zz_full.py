"""Coherent two-qubit (CZ-native) error vs Pauli twirl on the real-T published d=3 circuit, over ALL single depolarising faults (not only those accepted alone).
P_L(p, th) ~ c2 p^2 + A(th) p + B(th).  Exact coherent: A = sum_f w_f inf_f(th), B = floor.  Twirl (q = sin^2(th/2) Z_cX_t fault per CX): A_tw = q * sum_f w_f sum_t inf(f, ZX_t), B_tw = q^2 sum_{t<t'} inf(ZX_t, ZX_t') (+ higher order, not computed)."""
import json, itertools, time, sys, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"; TH = 0.02 * np.pi
S = Sim(P); F = PairFilter(S).faults; CX = [i for i, o in enumerate(S.ops) if o[0] == "CX"]
def tw(a):
    f, t = a; S.zz = 0.0; S.zzins = frozenset([t]); return f[2] * S.run({f[0]: f[1]})[1]
def tw2(a):
    S.zz = 0.0; S.zzins = frozenset(a); return S.run({})[1]
def coh(f):
    S.zz = TH; S.zzins = frozenset(); return f[2] * S.run({f[0]: f[1]})[1]
if __name__ == "__main__":
    t0 = time.time(); res = {"theta": TH, "q": float(np.sin(TH / 2) ** 2), "n_faults": len(F)}
    with Pool(2) as pool:
        res.update(json.load(open("scripts/published_zz_full.json")))   # twirl terms and floor from the first run
        # RESUME: a sandbox restart killed the first run after faults 0..1800 were summed (partial sum below); set RESUME=0 to recompute everything
        import os; start = 1801 if os.environ.get("RESUME", "1") == "1" else 0; tot = 4.7115707161889415e-05 if start else 0.0
        for n, v in enumerate(pool.imap(coh, F[start:], chunksize=8)):
            tot += v
            if n % 200 == 0: print("coh", n, tot, time.time() - t0, flush=True)
        res["coh_A_all"] = tot; json.dump(res, open("scripts/published_zz_full.json", "w"), indent=1); print("done", res, flush=True)
