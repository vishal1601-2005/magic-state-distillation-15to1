"""Exact Pauli-twirl logical error of the S-proxy circuit at all orders in p and q, by a Walsh-Hadamard product over the syndrome group Z_2^21 (20 detectors + observable).
Sources: every ordinary fault location (prob p*w per code, mutually exclusive within a location) and an independent ZZ fault (prob q) after each two-qubit gate.
Writes results/twirl_wht_{cx|cz}.json with bit vectors cached."""
import sys, json, numpy as np, stim
from magic15.published import Sim, PairFilter, stim_skeleton, locations
def vectors(which):
    P = {"cx": "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim", "cz": "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"}[which]
    S = Sim(P, t_gates=False); S.zzkind = "ZZ"; PF = PairFilter(S)
    def bits(faults, xins=()):
        c = stim_skeleton(S, faults, None, xins, "ZZ")
        d, o = c.compile_detector_sampler().sample(1, separate_observables=True)
        v = 0
        for j, b in enumerate(d[0]):
            if b: v |= 1 << j
        if o[0, 0]: v |= 1 << len(d[0])
        return v
    gate_ops = [i for i, o in enumerate(S.ops) if o[0] in ("CX", "CZ")]
    zz = [bits({}, (i,)) for i in gate_ops]
    fl = [(i, c, w, bits({i: c})) for (i, c, w) in PF.faults]
    return S, zz, fl
def parity(vec, s):
    x = s & vec; x ^= x >> 16; x ^= x >> 8; x ^= x >> 4; x ^= x >> 2; x ^= x >> 1; return (x & 1).astype(np.int8)
def stats(fl, zz, nbits, p, q):
    s = np.arange(2 ** nbits, dtype=np.int64); F = np.ones(2 ** nbits)
    for v in zz:
        if q: F *= 1 - q + q * (1 - 2 * parity(v, s))
    loc = {}
    for (i, c, w, v) in fl: loc.setdefault(i, []).append((w, v))
    for i, codes in loc.items():
        pi_tot = sum(p * w for w, v in codes); t = np.full(2 ** nbits, 1 - pi_tot)
        for w, v in codes: t += p * w * (1 - 2 * parity(v, s))
        F *= t
    obs = 1 - 2 * ((s >> (nbits - 1)) & 1)
    p0 = F.sum() / 2 ** nbits; p1 = (F * obs).sum() / 2 ** nbits      # P(det=0, obs=0) and P(det=0, obs=1)
    acc = p0 + p1; err = p1
    return acc, err

if __name__ == "__main__":
    which = sys.argv[1]; S, zz, fl = vectors(which); nbits = 21
    print(len(zz), len(fl), flush=True)
    th = 0.02 * np.pi; q = np.sin(th / 2) ** 2; out = dict(q=q, theta=th, nzz=len(zz), nfaults=len(fl), runs={})
    for key, (p, qq) in {"p0q0": (0, 0), "p5e-4q0": (5e-4, 0), "p0q": (0, q), "p1e-6q": (1e-6, q), "p5e-4q": (5e-4, q), "p1e-6q0": (1e-6, 0)}.items():
        out["runs"][key] = stats(fl, zz, nbits, p, qq); print(key, out["runs"][key], flush=True)
    json.dump(out, open(f"results/twirl_wht_{which}.json", "w"), indent=1)
