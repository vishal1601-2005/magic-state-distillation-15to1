"""Figures for the paper, drawn from the stored exact results (scripts/*.json, results/*.jsonl). Run from the repository root: python paper/make_figures.py"""
import json, collections, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
BLUE, ORANGE, GRAY, INK = "#257de0", "#f47230", "#9a9a9a", "#191919"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#666666", "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK, "ytick.color": INK,
                     "axes.labelcolor": INK, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "legend.frameon": False, "font.family": "serif", "mathtext.fontset": "cm", "pdf.fonttype": 3})
from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter
def ax_style(ax, ticks=None):
    ax.grid(True, which="major"); ax.set_axisbelow(True); ax.xaxis.set_minor_formatter(NullFormatter())
    if ticks: ax.xaxis.set_major_locator(FixedLocator(ticks)); ax.xaxis.set_major_formatter(FixedFormatter([f"{t:g}" for t in ticks]))

c = json.load(open("scripts/published_coherent.json")); tw = json.load(open("scripts/published_twirl.json")); pq = json.load(open("scripts/published_twirl_pqq_T.json"))
d = [0.02, 0.05, 0.1]; key = lambda x: f"same_sign_{x}"
floor_c = [c[key(x)]["floor"] / c[key(x)]["acc0"] for x in d]; floor_t = [tw["floor_twirl"][str(x)]["infid_per_accepted"] for x in d]
A_c = [pq[f"delta_{x}"]["A_coherent"] for x in d]; A_t = [pq[f"delta_{x}"]["A_twirl"] for x in d]
fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.7)); dd = np.logspace(np.log10(0.015), np.log10(0.14), 50)
a.plot(d, floor_c, "o", color=BLUE, ms=6, label="coherent"); a.plot(d, floor_t, "s", color=ORANGE, ms=6, label="Pauli twirl")
a.plot(dd, 19 * dd ** 6, "-", color=BLUE, lw=1, alpha=.55); a.plot(dd, 19 / 33.5 * dd ** 6, "-", color=ORANGE, lw=1, alpha=.55)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel(r"rotation error $\delta$ (rad)"); a.set_ylabel(r"logical error at $p=0$"); a.text(0.022, 3e-6, r"$\propto\delta^{6}$", color=INK); a.legend(loc="lower right"); ax_style(a, [0.02, 0.05, 0.1]); a.set_title("(a) floor", loc="left", fontsize=9)
b.plot(d, A_c, "o", color=BLUE, ms=6, label="coherent"); b.plot(d, A_t, "s", color=ORANGE, ms=6, label="Pauli twirl")
b.plot(dd, 70.85 * dd ** 4, "-", color=BLUE, lw=1, alpha=.55); b.plot(dd, 10.12 * dd ** 4, "-", color=ORANGE, lw=1, alpha=.55)
b.set_xscale("log"); b.set_yscale("log"); b.set_xlabel(r"rotation error $\delta$ (rad)"); b.set_ylabel(r"coefficient $A$ of $p$"); b.text(0.022, 4e-3, r"$\propto\delta^{4}$", color=INK); b.legend(loc="lower right"); ax_style(b, [0.02, 0.05, 0.1]); b.set_title("(b) first order in $p$", loc="left", fontsize=9)
fig.tight_layout(); fig.savefig("paper/figures/fig_T_gate.pdf"); plt.close(fig)

s = json.load(open("scripts/published_zz_scan.json")); f = json.load(open("scripts/published_zz_full.json"))
th = np.array([0.01, 0.015, 0.02]) * np.pi; Ac = [s["0.0100pi"]["A"], s["0.0150pi"]["A"], f["coh_A_all"]]; Fl = [s["0.0100pi"]["floor"], s["0.0150pi"]["floor"], f["coh_floor"][1]]
cpqq = json.load(open("scripts/published_twirl_pqq.json"))["c_pqq"]; At = [np.sin(t / 2) ** 4 * cpqq for t in th]; tt = np.logspace(np.log10(0.028), np.log10(0.07), 50)
fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.7))
a.plot(th, Fl, "o", color=BLUE, ms=6, label="coherent"); a.plot(tt, Fl[2] * (tt / th[2]) ** 8, "-", color=BLUE, lw=1, alpha=.55)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel(r"over-rotation $\theta$ (rad)"); a.set_ylabel(r"logical error at $p=0$"); a.text(0.03, 1e-10, r"$\propto\theta^{8}$", color=INK)
qq = np.sin(tt / 2) ** 2; a.plot(tt, 32.5 * qq ** 4 * (1 - qq) ** 77, "-", color=ORANGE, lw=1.2, label="Pauli twirl"); a.legend(loc="lower right"); ax_style(a, [0.03, 0.05, 0.07]); a.set_title("(a) floor", loc="left", fontsize=9)
b.plot(th, Ac, "o", color=BLUE, ms=6, label="coherent"); b.plot(th, At, "s", color=ORANGE, ms=6, label="Pauli twirl")
b.plot(tt, 5.83 * tt ** 4, "-", color=BLUE, lw=1, alpha=.55); b.plot(tt, cpqq / 16 * tt ** 4, "-", color=ORANGE, lw=1, alpha=.55)
b.set_xscale("log"); b.set_yscale("log"); b.set_xlabel(r"over-rotation $\theta$ (rad)"); b.set_ylabel(r"coefficient $A$ of $p$"); b.set_ylim(1.2e-6, 3e-4); b.text(0.0295, 6e-5, r"$\propto\theta^{4}$", color=INK); b.legend(loc="lower right"); ax_style(b, [0.03, 0.05, 0.07]); b.set_title("(b) first order in $p$", loc="left", fontsize=9)
fig.tight_layout(); fig.savefig("paper/figures/fig_two_qubit.pdf"); plt.close(fig)

rows = [json.loads(l) for l in open("results/interference_ZX.jsonl")]; nz = [r for r in rows if r["twirl"] > 1e-20]
dc = {r["k"]: r["direct"] for r in json.load(open("results/perfault_direct_check_ZX.json"))["rows"]}   # direct exact runs at theta=0.004 pi (amplitude-level sums are off for 13 faults)
ratios = np.array([dc[r["k"]] / r["twirl"] for r in nz]); wt = np.array([r["w"] * r["twirl"] for r in nz])
fig, b = plt.subplots(1, 1, figsize=(4.2, 2.6))
bins = np.array([0, 0.5, 1.5, 2.5, 5, 8]); lab = ["0 – 0.5", "0.5 – 1.5", "1.5 – 2.5", "2.5 – 5", "5 – 8"]; cnt = [int(((ratios >= lo) & (ratios < hi + (1e-9 if hi == 8 else 0))).sum()) for lo, hi in zip(bins[:-1], bins[1:])]
b.bar(range(5), cnt, width=0.6, color=BLUE); b.set_xticks(range(5)); b.set_xticklabels(lab); b.set_xlabel("exact / twirl"); ax_style(b); b.set_ylabel("number of faults")
for i, v in enumerate(cnt): b.text(i, v + 2, str(v), ha="center", fontsize=8)
fig.tight_layout(); fig.savefig("paper/figures/fig_interference.pdf"); plt.close(fig)
print("ok", cnt, len(nz))

# ---- Fig. circuit: where each error acts (CX circuit, real T) ----
def fig_circuit():
    import stim
    c = stim.Circuit.from_file("testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim").flattened().without_noise()
    layer = 0; cx = {}; tg = {}; ms = {}; dt = {}
    nrec = 0
    for inst in c:
        n = inst.name
        if n == "TICK": layer += 1; continue
        if n == "CX": cx[layer] = cx.get(layer, 0) + len(inst.targets_copy()) // 2
        elif n in ("S", "S_DAG", "C_XYZ", "C_ZYX", "SQRT_X_DAG"): tg[layer] = tg.get(layer, 0) + len(inst.targets_copy())
        elif n in ("M", "MX", "MPP", "MR", "MRX"): ms[layer] = ms.get(layer, 0) + inst.num_measurements
        elif n == "DETECTOR": dt[layer] = dt.get(layer, 0) + 1
    L = layer + 1
    fig, ax = plt.subplots(figsize=(7.0, 2.6))
    rows = [("CX gates", cx, "#1f77b4"), ("$T$ gates", tg, "#d62728"), ("measurements", ms, "#2ca02c"), ("detectors", dt, "#7f7f7f")]
    for k, (name, d, col) in enumerate(rows):
        y = len(rows) - 1 - k
        for l, v in d.items():
            ax.scatter([l], [y], s=18 + 14 * v, color=col, alpha=0.85, lw=0)
        ax.text(-1.0, y, name, ha="right", va="center", fontsize=8)
    # stages
    tl = sorted(tg); stages = [("injection", tl[0]), ("enter check ($7\\,T$)", tl[1]), ("leave check ($7\\,T$)", tl[-1])]
    for nm, l in stages: ax.axvline(l, color="k", lw=0.5, ls=":"); ax.text(l, len(rows) - 0.35, nm, ha="center", fontsize=7)
    ax.set_xlim(-1.5, L); ax.set_ylim(-0.6, len(rows) + 0.1); ax.set_yticks([]); ax.set_xlabel("time layer")
    ax.set_title("Where the errors act. Depolarising noise at every location; $T$ rotation $\\delta$ on each $T$ gate (15);\n"
                 "rotation $\\theta$ after each CX (81). Marker area grows with the number of gates in a layer.", fontsize=7.5)
    for sp in ("left", "right", "top"): ax.spines[sp].set_visible(False)
    fig.subplots_adjust(left=0.13, right=0.99, bottom=0.2, top=0.82); fig.savefig("paper/figures/fig_circuit.pdf"); plt.close(fig)
fig_circuit()
