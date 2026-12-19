"""Independent check of the coherent two-qubit path: at theta = pi/2 the rotation exp(-i theta/2 Z Z) is the Clifford gate SQRT_ZZ, so the S-proxy circuit with this rotation after
every CX can be sampled exactly with Stim.  Compares the exact simulator (accepted mass, accepted-and-flipped mass) with Stim for gate subsets of increasing size.
Stim fuses adjacent CX instructions, so the rotation is appended after each CX pair of a fused instruction."""
import json, numpy as np, stim
from magic15.published import Sim, stim_skeleton
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
S = Sim(P, t_gates=False); S.zzkind = "ZZ"; S.zz = np.pi / 2; sk = stim_skeleton(S, {}, None); cx = [i for i, o in enumerate(S.ops) if o[0] == "CX"]
def build(mask):
    out = stim.Circuit(); ci = 0
    for ins in sk:
        if ins.name in ("DETECTOR", "OBSERVABLE_INCLUDE"): continue
        if ins.name == "CX":
            t = ins.targets_copy()
            for j in range(0, len(t), 2):
                out.append("CX", [t[j].value, t[j + 1].value])
                if cx[ci] in mask: out.append("SQRT_ZZ", [t[j].value, t[j + 1].value])
                ci += 1
        else: out.append(ins)
    return out
def stim_stats(out, n):
    m = out.compile_sampler().sample(n).astype(np.uint8); ok = np.ones(len(m), bool)
    for d in S.dets: ok &= (m[:, list(d)].sum(axis=1) % 2 == 0)
    fl = (m[:, list(S.obs)].sum(axis=1) % 2 == 1); return float(ok.mean()), float((ok & fl).mean())
def main(n=2000000):
    rows = []
    for k in (4, 8, 30, 50, 81):
        mask = set(cx[:k]); S.zzmask = mask; sa, se = S.run({}); ta, te = stim_stats(build(mask), n)
        rows.append(dict(gates=k, sim_acc=sa, stim_acc=ta, sim_flip=se, stim_flip=te)); print(rows[-1], flush=True)
    json.dump(rows, open("results/stim_clifford_check.json", "w"), indent=1)
if __name__ == "__main__": main()
