"""Estimate of the total exact/twirl logical-error ratio of the REAL-T CX circuit with the Z_cZ_t over-rotation (the operator of Hou and Ravi), theta=0.02 pi.
Inputs: S-proxy exact and twirl totals (results/hou_ravi_ratio.json); the first-order coefficients are identical for the two circuits (results/check_T_vs_S.json) and
the second-order pair terms agree in sum on a random sample (results/check_T_pairs.json).  The real-T circuit adds the Pauli background c2 p^2 (c2=32/75, a rate per kept shot, added to the proxy's per-kept-shot value),
the p^3 Pauli term being neglected (sensitivity: background doubled).  Writes results/realT_zz_total.json."""
import json
c2 = 32 / 75; R = json.load(open("results/hou_ravi_ratio.json"))["rows"]; out = {}
for p, r in R.items():
    pf = float(p); Pb = c2 * pf ** 2
    f = lambda m: (r["P_exact"] / r["acc_exact"] + m * Pb) / (r["P_twirl"] / r["acc_twirl"] + m * Pb)
    out[p] = dict(S_proxy=r["ratio_kept"], real_T=f(1), real_T_background_x2=f(2), pauli_background_over_twirl=Pb / r["P_twirl"])
json.dump(out, open("results/realT_zz_total.json", "w"), indent=1)
for p, v in out.items(): print(p, {k: round(x, 3) for k, x in v.items()})
