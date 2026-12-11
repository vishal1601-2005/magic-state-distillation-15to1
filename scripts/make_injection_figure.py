"""Injection error and acceptance vs physical error rate p (uniform circuit-level depolarising noise), default vs searched encoder."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from magic15.injection import build_ops, sample, exact_leading, OPTIMISED

ps = np.array([3e-4, 1e-3, 3e-3, 1e-2, 3e-2])
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for name, kw, col in (("default encoder", {}, "tab:gray"), ("searched encoder", OPTIMISED, "tab:blue")):
    c, _ = exact_leading(p1=1, p2=1, pm=1, pr=1, p_inject=1, **kw)
    res = [sample(build_ops(p, p, p, p, **kw), 6_000_000, seed=7) for p in ps]
    acc = [r[0] for r in res]; inf = np.array([r[1] for r in res]); se = np.array([r[2] for r in res])
    ax[0].errorbar(ps, inf, 3 * se, fmt="o", color=col, label=f"{name} (Monte Carlo)")
    ax[0].plot(ps, c * ps, "--", color=col, label=f"{name}: {c:.3f} p (exact first order)")
    ax[1].plot(ps, acc, "o-", color=col, label=name)
    print(name, "first-order coeff", round(c, 4)); [print(f"  p={p:g}  infid={i:.3e} +-{s:.1e}  acc={a:.4f}") for p, i, s, a in zip(ps, inf, se, acc)]
ax[0].set(xscale="log", yscale="log", xlabel="physical error rate p", ylabel="infidelity of accepted |T> (code space)", title="Injection error"); ax[0].legend(fontsize=7)
ax[1].set(xscale="log", xlabel="physical error rate p", ylabel="acceptance (incl. closing check)", title="Acceptance"); ax[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig("fig_injection.png", dpi=130)
