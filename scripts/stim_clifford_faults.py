"""Cross terms between ordinary faults and the coherent rotation, checked against Stim at theta = pi/2 (rotation = SQRT_ZZ, Clifford) with the first 30 CX gates rotated.
Random single faults and random fault pairs are inserted deterministically; the simulator's (accepted, accepted-and-flipped) mass is compared with Stim's frequencies (binomial errors).
Writes results/stim_clifford_faults.json."""
import json, numpy as np, stim
from magic15.published import Sim, PairFilter, stim_skeleton
import scripts.stim_clifford_check as sc
S = sc.S; PF = PairFilter(Sim(sc.P)).faults; rng = np.random.default_rng(1); mask = set(sc.cx[:30]); S.zzmask = mask; N = 200000
def build(faults):
    sk = stim_skeleton(S, faults, None); out = stim.Circuit(); ci = 0
    for ins in sk:
        if ins.name in ("DETECTOR", "OBSERVABLE_INCLUDE"): continue
        if ins.name == "CX":
            t = ins.targets_copy()
            for j in range(0, len(t), 2):
                out.append("CX", [t[j].value, t[j + 1].value])
                if sc.cx[ci] in mask: out.append("SQRT_ZZ", [t[j].value, t[j + 1].value])
                ci += 1
        else: out.append(ins)
    return out
def main():
    rows = []
    for n in range(80):
        ks = rng.choice(len(PF), 1 if n < 50 else 2, replace=False); fa = {PF[k][0]: PF[k][1] for k in ks}
        if len(fa) < len(ks): continue
        sa, se = S.run(fa); ta, te = sc.stim_stats(build(fa), N)
        rows.append(dict(faults=[int(k) for k in ks], sim_acc=sa, stim_acc=ta, sim_flip=se, stim_flip=te, z_acc=(sa - ta) / np.sqrt(max(sa * (1 - sa), 1e-12) / N), z_flip=(se - te) / np.sqrt(max(se * (1 - se), 1e-12) / N)))
    z = np.array([[r["z_acc"], r["z_flip"]] for r in rows]); summ = dict(n=len(rows), rms_z_acc=float(np.sqrt((z[:, 0] ** 2).mean())), rms_z_flip=float(np.sqrt((z[:, 1] ** 2).mean())), max_abs_z=float(np.abs(z).max()),
        n_flip_nonzero=int(sum(r["sim_flip"] > 1e-4 for r in rows)))
    json.dump(dict(summary=summ, rows=rows), open("results/stim_clifford_faults.json", "w"), indent=0); print(summ)

if __name__ == "__main__": main()
