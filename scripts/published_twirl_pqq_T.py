"""p*q^2 term of the Pauli twirl of the T-gate rotation error (Z fault, q = sin^2(delta/2), after each of the 15 T/T-dagger gates) on the published d=3 circuit.
c_pqq_T = sum_f w_f sum_{a<b} inf(f, Z_a, Z_b). Pairs of Z insertions have signatures inside the Z-span, so only faults f in the zero class (same exact filter) can contribute; validated on random excluded faults."""
import json, itertools, random, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
S = Sim(P); PF = PairFilter(S); F = PF.faults; T = PF.tpos
def run(a):
    k, x, y = a; S.zins = frozenset([x, y]); return F[k][2] * S.run({F[k][0]: F[k][1]})[1]
if __name__ == "__main__":
    c0 = [k for k, c in enumerate(PF.cls) if c == 0]; ex = [k for k, c in enumerate(PF.cls) if c != 0]; rnd = random.Random(2)
    excl = [(rnd.choice(ex), *sorted(rnd.sample(T, 2))) for _ in range(1500)]
    cands = [(k, a, b) for k in c0 for a, b in itertools.combinations(T, 2)]
    with Pool(2) as pool:
        mx = max(pool.map(run, excl, chunksize=50)); tot = sum(pool.map(run, cands, chunksize=100))
    res = dict(n_candidates=len(cands), excluded_max_contribution=mx, c_pqq_T=tot)
    for d, c1 in ((0.02, 1.1465858977073194e-05), (0.05, 0.0004742462586462967), (0.1, 0.009007490164123704)):
        q = np.sin(d / 2) ** 2; res[f"delta_{d}"] = dict(A_twirl=q * q * tot, A_coherent=c1, ratio=c1 / (q * q * tot))
    json.dump(res, open("scripts/published_twirl_pqq_T.json", "w"), indent=1); print(json.dumps(res, indent=1))
