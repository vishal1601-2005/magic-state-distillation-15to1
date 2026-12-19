"""Exact (coherent) vs Pauli-twirl logical error per kept shot for the S-proxy d=3 cultivation circuit (stages 1-2, Stim-based, Clifford gates)
with a coherent ZZ over-rotation after every CX (= R_Z(theta) on the target before it), the configuration of Hou and Ravi, uniform depolarising noise p.
Twirl: exact at all orders in p and q by a Walsh-Hadamard product (scripts/twirl_exact_wht.py).
Coherent: P_Pauli(p) + Z [B + sum_f u_f e_f + sum_{pairs} u_f u_g e_fg], with direct exact runs for the fault-free circuit (B), every single fault (e_f) and every fault pair
that completes a failing set with one ZZ insertion (e_fg); Z = prod over locations (1 - p_l), u_f = p w_f/(1 - p_l).  Accepted mass: a0 Z prod_l (1 + X_l/a0), X_l = sum_{f in l} u_f a_f.
Neglected: coherent corrections at order p^3 theta^2 and p^2 theta^4.
Usage: PYTHONPATH=. python scripts/hou_ravi_ratio.py"""
import json, numpy as np
from scripts.twirl_exact_wht import vectors, stats
TH = 0.02 * np.pi; q = np.sin(TH / 2) ** 2
S, zz, fl = vectors("cx"); NB = 21
base = json.load(open("results/sproxy_cx_0.02_base.json")); a0, B = base["a0"], base["e0"]
sing = {r["k"]: r for r in map(json.loads, open("results/sproxy_cx_0.02.jsonl"))}
pairs = [json.loads(l) for l in open("results/sproxy_pairs_cx_0.02.jsonl")]
W = np.array([f[2] for f in fl]); LOC = np.array([f[0] for f in fl]); ef = np.array([sing[k]["e"] for k in range(len(fl))]); af = np.array([sing[k]["a"] for k in range(len(fl))])
pa = np.array([r["a"] for r in pairs]); pb = np.array([r["b"] for r in pairs]); pe = np.array([r["e"] for r in pairs])
def coherent(p, P_pauli, use_pairs=True):
    pil = {l: p * W[LOC == l].sum() for l in np.unique(LOC)}; Z = np.prod([1 - x for x in pil.values()])
    u = np.array([p * W[k] / (1 - pil[LOC[k]]) for k in range(len(fl))])
    t1 = (u * ef).sum(); t2 = (u[pa] * u[pb] * pe).sum() if use_pairs else 0.0
    X = {l: (u[LOC == l] * af[LOC == l]).sum() for l in pil}; acc = a0 * Z * np.prod([1 + X[l] / a0 for l in pil])
    return P_pauli + Z * (B + t1 + t2), acc, dict(B=B, first=Z * t1, second=Z * t2)
out = dict(theta=TH, q=q, npairs=len(pairs), rows={})
for p in (1e-4, 2e-4, 5e-4, 1e-3, 2e-3):
    a_t, e_t = stats(fl, zz, NB, p, q)[0], stats(fl, zz, NB, p, q)[1]; a_p, e_p = stats(fl, zz, NB, p, 0)
    P_ex, acc_ex, parts = coherent(p, e_p); P_ex1, acc_ex1, _ = coherent(p, e_p, False)
    out["rows"][str(p)] = dict(P_pauli=e_p, acc_pauli=a_p, P_twirl=e_t, acc_twirl=a_t, P_exact=P_ex, acc_exact=acc_ex, parts=parts,
                              kept_pauli=e_p / a_p, kept_twirl=e_t / a_t, kept_exact=P_ex / acc_ex,
                              ratio_kept=(P_ex / acc_ex) / (e_t / a_t), ratio_joint=P_ex / e_t, ratio_kept_no_p2=(P_ex1 / acc_ex1) / (e_t / a_t), exact_over_pauli=(P_ex / acc_ex) / (e_p / a_p))
    print(p, {k: (round(v, 4) if isinstance(v, float) and v > 1e-3 else v) for k, v in out["rows"][str(p)].items() if k.startswith("ratio") or k.startswith("kept")}, flush=True)
json.dump(out, open("results/hou_ravi_ratio.json", "w"), indent=1)
