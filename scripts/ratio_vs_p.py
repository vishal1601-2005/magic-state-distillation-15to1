"""Total logical error, exact vs Pauli twirl, as a function of p at theta = 0.02 pi (two-qubit over-rotation), using
  exact:  c2 p^2 + A p + B        twirl:  c2 p^2 + A_tw p + B_tw        (joint probabilities of acceptance and logical error)
c2, A (exact), A_tw = c_pqq q^2 and B (exact) come from the stored exact calculations; B_tw = 32.5 q^4 (1-q)^77 is the four-insertion twirl floor from scripts/twirl_floor.py (81 positions).
Usage: python scripts/ratio_vs_p.py"""
import json, numpy as np
th = 0.02 * np.pi; q = np.sin(th / 2) ** 2
tw = json.load(open("results/twirl_floor_cx.json"))["twirl_coeff_q4"]; Btw = tw * q ** 4 * (1 - q) ** 77
CASES = {"CX uniform": dict(c2=32 / 75, A=8.424293e-05, Atw=38.616667 * q ** 2, B=2.636533e-10),
         "CZ si1000": dict(c2=0.585, A=6.351e-05, Atw=35.325 * q ** 2, B=2.6365e-10)}
def ratio(c, p): return (c["c2"] * p ** 2 + c["A"] * p + c["B"]) / (c["c2"] * p ** 2 + c["Atw"] * p + Btw)
if __name__ == "__main__":
    print(f"q = {q:.4e}; twirl floor B_tw = {Btw:.3e}; exact floor B = 2.6365e-10; floor ratio = {2.6365e-10 / Btw:.2f}")
    out = {}
    for name, c in CASES.items():
        ps = np.logspace(-8, -3, 4000); r = np.array([ratio(c, p) for p in ps])
        p6 = float(ps[r >= 6].max()) if (r >= 6).any() else None
        row = {f"{p:g}": float(ratio(c, p)) for p in (2e-3, 1e-3, 5e-4, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8)}
        no_floor = lambda p: (c["c2"] * p ** 2 + c["A"] * p + c["B"]) / (c["c2"] * p ** 2 + c["Atw"] * p)
        p6nf = next((p for p in ps[::-1] if no_floor(p) >= 6), None)
        print(name, "ratio:", {k: round(v, 2) for k, v in row.items()}, " ratio reaches 6 at p =", f"{p6:.2e}", "| with twirl floor omitted: p =", f"{p6nf:.2e}" if p6nf else None)
        out[name] = dict(ratio=row, p_ratio_6=p6, asymptote=c["B"] / Btw)
    json.dump(dict(q=q, B_twirl=Btw, cases=out), open("results/ratio_vs_p.json", "w"), indent=1)
