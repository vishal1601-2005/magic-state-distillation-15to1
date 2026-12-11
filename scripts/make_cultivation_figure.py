"""Injection alone vs injection + H_XY check(s) (d=3), from exact first-order and sampled second-order coefficients (k<=2 expansion)."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
CFG = [("one check, primitive controlled-h", "second_order_check.json", 128.90, "tab:orange"),
       ("one check, controlled-h = T, CNOT, T^dag", "second_order_check_decomposed.json", 142.6, "tab:red"),
       ("two checks, decomposed", "second_order_check_decomposed_x2.json", 188.2, "tab:purple")]      # R1 from first_order()
ps = np.logspace(-4, -2.7, 30)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].loglog(ps, 0.9333 * ps, "--", color="tab:gray", label="injection only: 0.93 p (exact)")
ax[1].semilogx(ps, (1 - ps) ** 63, "--", color="tab:gray", label="injection + 1 round (no check)")
for name, f, R1, col in CFG:
    c = json.load(open("scripts/" + f)); N, W, pa = c["locations"], c["W"], c["mean_pair_acceptance"]; A1 = W - R1
    acc = (1 - ps) ** N + ps * (1 - ps) ** (N - 1) * A1 + ps ** 2 * (1 - ps) ** (N - 2) * (W * W / 2) * pa
    out = c["c2"] * ps ** 2 * (1 - ps) ** (N - 2) / acc; e = c["c2_se"] / c["c2"]
    ax[0].loglog(ps, out, color=col, label=f"{name}: {c['c2']:.1f} p$^2$"); ax[0].fill_between(ps, out * (1 - 2 * e), out * (1 + 2 * e), color=col, alpha=0.2)
    ax[1].semilogx(ps, acc, color=col, label=name)
    p = 1e-3; a = (1 - p) ** N + p * (1 - p) ** (N - 1) * A1 + p ** 2 * (1 - p) ** (N - 2) * (W * W / 2) * pa
    print(f"{name}: c2={c['c2']:.2f}+-{c['c2_se']:.2f}; at p=1e-3 infidelity {c['c2']*p*p*(1-p)**(N-2)/a:.2e}, acceptance {a:.3f}")
ax[0].set(xlabel="physical error rate p", ylabel="infidelity of accepted |T>", title="Error (band = 2 s.e. of c2)"); ax[0].legend(fontsize=7)
ax[1].set(xlabel="physical error rate p", ylabel="acceptance", ylim=(0.4, 1.0), title="Acceptance (k<=2 expansion)"); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig("fig_cultivation.png", dpi=130)
