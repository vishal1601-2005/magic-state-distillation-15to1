"""p=0 floor of the Pauli-twirled two-qubit over-rotation: lowest order is four Pauli insertions (w0 = 4), each with probability q = sin^2(theta/2).
Every candidate set (insertion signature in the span of the T-position Z signatures) is run exactly with the Pauli inserted; twirled floor = q^4 * sum over sets and records of the squared norm of the error part.
The coherent floor is taken from direct exact runs (results/mixed_floor_grid.json, B=2.6365e-10 at 0.02 pi, mass-weighted, ~1.088 theta^8): summing amplitudes over inserted-Pauli runs conflates the simulator's merged reset branches and is not used.  Usage: PYTHONPATH=. python scripts/twirl_floor.py {cx|cz}"""
import sys, json, itertools, numpy as np
from magic15.published import Sim, PairFilter, signature
CFG = {"cx": ("testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim", "CX", None),
       "cz": ("testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim", "CZ", 0.001)}
def run(which):
    P, op, p0 = CFG[which]; S = Sim(P, p0=p0) if p0 else Sim(P); PF = PairFilter(S)
    pos = [i for i, o in enumerate(S.ops) if o[0] == op]; xs = {c: signature(S, {}, None, {c}) for c in pos}
    cand = []
    for cs in itertools.combinations(pos, 4):
        v = 0
        for c in cs: v ^= xs[c]
        if PF.reduce(v) == 0: cand.append(cs)
    inc = 0.0; failing = 0
    for cs in cand:
        S.zzins = frozenset(cs); S.collect = []; S.run({}); bad = False
        for rc, ps in S.collect:
            e = S.err_part(ps); n = float(np.vdot(e, e).real)
            if n > 1e-20: bad = True
            inc += n
        failing += bad
    S.collect = None; S.zzins = frozenset()
    return dict(circuit=which, positions=len(pos), candidate_quads=len(cand), failing_quads=failing,
                twirl_coeff_q4=inc)
if __name__ == "__main__":
    r = run(sys.argv[1]); th = 0.02 * np.pi; q = np.sin(th / 2) ** 2
    r["theta"] = th; r["twirl_floor"] = r["twirl_coeff_q4"] * q ** 4 * (1 - q) ** (r["positions"] - 4); r["exact_floor"] = 2.6365e-10
    r["ratio_exact_over_twirl_at_0.02pi"] = r["exact_floor"] / r["twirl_floor"]
    json.dump(r, open(f"results/twirl_floor_{sys.argv[1]}.json", "w"), indent=1); print(json.dumps(r, indent=1))
