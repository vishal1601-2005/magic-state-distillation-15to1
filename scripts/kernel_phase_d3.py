"""Exhaustive check at d=3 that every accepted Z-insertion term carries phase +1 and flips the logical iff |M| is odd.
M runs over the kernel of the detector map on the 15 T positions (2^11 = 2048 subsets, the [15,11] Hamming code).
Each S-proxy output is compared with the M=0 output psi: it must equal psi (|M| even) or a fixed orthogonal state W (|M| odd), with phase +1.
Usage: PYTHONPATH=. python scripts/kernel_phase_d3.py   (about 1 min; writes results/kernel_phase_d3.json)"""
import json, numpy as np
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
def main():
    ST = Sim(P); PF = PairFilter(ST); T = PF.tpos; z = PF.zsig; n = len(T)
    SS = Sim(P, t_gates=False)
    ker = [m for m in range(1 << n) if not _xor(z, m, n)]
    psi = None; W = None; ok = True; weights = {}
    for m in ker:
        SS.zins = frozenset(T[i] for i in range(n) if m >> i & 1); SS.collect = []; SS.run({})
        assert len(SS.collect) == 1
        v = SS.collect[0][1].copy()
        if psi is None: psi = v
        odd = bin(m).count("1") & 1
        if not odd: ok &= bool(np.allclose(v, psi, atol=1e-9))
        else:
            if W is None: W = v; ok &= abs(np.vdot(psi, W)) < 1e-9
            ok &= bool(np.allclose(v, W, atol=1e-9))
        weights[bin(m).count("1")] = weights.get(bin(m).count("1"), 0) + 1
    out = {"kernel_size": len(ker), "all_phases_plus_one_and_flip_equals_weight_parity": bool(ok), "weight_distribution": dict(sorted(weights.items()))}
    json.dump(out, open("results/kernel_phase_d3.json", "w"), indent=1); print(out)
def _xor(z, m, n):
    v = 0
    for i in range(n):
        if m >> i & 1: v ^= z[i]
    return v
if __name__ == "__main__": main()
