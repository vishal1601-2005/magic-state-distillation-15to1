"""Fault x insertion interference checked against Stim at theta = pi/2 (rotation = SQRT_ZZ).  For the faults with the largest first-order coefficient (and some random ones),
the rotation is applied only on the gates that appear in a failing (fault, two ZZ) set of that fault; the simulator's (accepted, accepted-and-flipped) mass is compared with Stim.
Writes results/stim_clifford_interference.json."""
import json, numpy as np
from magic15.published import Sim, PairFilter
from scripts.twirl_exact_wht import vectors
import scripts.stim_clifford_check as sc
import scripts.stim_clifford_faults as sf
S = sc.S; fl = None
def main(N=400000):
    _, zz, fl = vectors("cx"); PF = PairFilter(Sim(sc.P)).faults
    loc = np.array([f[0] for f in fl]); v = np.array([f[3] for f in fl], dtype=np.int64); zs = np.array(zz, dtype=np.int64); gate = [i for i, o in enumerate(S.ops) if o[0] == "CX"]
    M = (1 << 20) - 1; O = 1 << 20; sing = {r["k"]: r["e"] for r in map(json.loads, open("results/sproxy_cx_0.02.jsonl"))}
    top = sorted(sing, key=lambda k: -sing[k])[:6] + [int(k) for k in np.random.default_rng(3).choice([k for k in sing if sing[k] > 1e-8], 6, replace=False)]
    rows = []
    for a in top:
        used = set()
        for i in range(81):
            for j in range(i + 1, 81):
                x = v[a] ^ zs[i] ^ zs[j]
                if (x & M) == 0 and (x & O) and gate[i] != loc[a] and gate[j] != loc[a]: used |= {gate[i], gate[j]}
        if not used or len(used) > 40: continue
        sf.mask.clear(); sf.mask.update(used); S.zzmask = set(used)
        fa = {PF[a][0]: PF[a][1]}; sa, se = S.run(fa); ta, te = sc.stim_stats(sf.build(fa), N)
        rows.append(dict(k=int(a), gates=len(used), sim_acc=sa, stim_acc=ta, sim_flip=se, stim_flip=te, z_flip=(se - te) / np.sqrt(max(se * (1 - se), 1e-12) / N))); print(rows[-1], flush=True)
    json.dump(rows, open("results/stim_clifford_interference.json", "w"), indent=0)
if __name__ == "__main__": main()
