"""theta scan of the exact all-fault coherent two-qubit error study (see published_zz_full.py). For each theta: floor B and first-order coefficient A = sum_f w_f inf_f(theta)
over all 2444 single faults. Checkpoints after every chunk to scripts/published_zz_scan.json so an interrupted run can be resumed (same command)."""
import json, os, time, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"; OUT = "scripts/published_zz_scan.json"
THETAS = [0.01 * np.pi, 0.015 * np.pi]
S = Sim(P); F = PairFilter(S).faults
def run(a):
    th, i = a; S.zz = th; S.zzins = frozenset(); f = F[i]; return i, f[2] * S.run({f[0]: f[1]})[1]
if __name__ == "__main__":
    st = json.load(open(OUT)) if os.path.exists(OUT) else {}
    with Pool(2) as pool:
        for th in THETAS:
            k = f"{th/np.pi:.4f}pi"; e = st.setdefault(k, {"theta": th, "done": 0, "A": 0.0})
            if "floor" not in e: S.zz = th; e["floor"] = S.run({})[1]
            while e["done"] < len(F):
                lo = e["done"]; hi = min(lo + 100, len(F))
                e["A"] += sum(v for _, v in pool.map(run, [(th, i) for i in range(lo, hi)], chunksize=4)); e["done"] = hi
                json.dump(st, open(OUT, "w"), indent=1); print(k, hi, e["A"], flush=True)
