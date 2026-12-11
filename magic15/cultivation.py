"""Injection + first H_XY check of magic-state cultivation at distance 3, with a real (non-Clifford) |T> in a state-vector simulator.

Sequence: inject |T> into the 7-qubit colour code (searched encoder from injection.py) -> one stabiliser round -> H_XY check using a
7-qubit cat state, each cat qubit controlling the transversal gate h = (X-Y)/sqrt2 on one data qubit, cat measured in X, parity must be
even -> one more stabiliser round -> noiseless closing stabiliser round. A shot is accepted iff every syndrome bit is 0, the cat parity is even,
and the closing round is trivial. Infidelity is measured against the ideally encoded |T> with the true state.

Why a state vector and not Stim: the check outcome depends on the logical state, e.g. a logical X or Y error on |T> is accepted with
probability 1/2 AND comes out as a perfect |T> after the projection, while Z is always rejected. The eigenstate-input shortcut used for
injection therefore does not apply. 14 qubits (7 data + 7 cat/ancilla, ancilla reuses a cat qubit) = 16384 amplitudes, cheap.

Fault model: depolarising noise after every gate (1q: 3 Paulis, 2q: 15 Paulis), reset flip, measurement flip, and a depolarising fault on
the injected qubit; all with the same probability p. The controlled-h gates are treated as primitive gates with a 2q depolarising fault
(the paper decomposes them further; that is NOT modelled). The cat state is built by a plain CNOT fan-out and is NOT verified.
Small p is handled by 'subset sampling': A(p) = P(accepted and wrong-weighted) = sum_k p^k (1-p)^(N-k) * sum over k-fault sets, with k=1 enumerated
and k=2 sampled (outcomes of the random cat measurements are sampled).
"""
import numpy as np
from .injection import build_ops, OPTIMISED, STABS, _in_codespace, ANC

NQ = 14                      # 0..6 data, 7 ancilla / cat0, 8..13 cat1..6
CAT = list(range(7, 14))
HP = np.array([[0, 1 + 1j], [1 - 1j, 0]]) / np.sqrt(2)           # h = (X-Y)/sqrt2 : transversal logical H_XY on this encoding
HM = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
PAULI = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1.0, -1.0])]
T1 = np.array([1, np.exp(1j * np.pi / 4)]) / np.sqrt(2)
TG = np.diag([1, np.exp(1j * np.pi / 4)])
UT = np.array([[T1[0], -np.conj(T1[1])], [T1[1], np.conj(T1[0])]])


def build(with_check=True, second_round=True, enc_kw=OPTIMISED, decompose=False, n_checks=1, twirl=False):
    """Ops list. Noise-location ops: F1(q), F2(a,b), FX(q) [X after reset], M(q) [measurement, may flip record]."""
    raw = build_ops(1, 1, 1, 1, **enc_kw)
    k = next(i for i, o in enumerate(raw) if o[0] == "R" and o[1] == ANC)
    def conv(seq):
        out = []
        for o in seq:
            t = o[0]
            if t == "DEP1": out.append(("F1", o[1]))
            elif t == "DEP2": out.append(("F2", o[1], o[2]))
            elif t == "XERR": out.append(("FX", o[1]))
            elif t == "M": out.append(("M", o[1], "syn"))
            else: out.append(o[:3] if t == "CX" else o[:2])
        return out
    enc, rnd = conv(raw[:k]), conv(raw[k:])
    ops = enc + rnd
    for ci in range(n_checks if with_check else 0):
        for q in CAT: ops += [("R", q), ("FX", q)]
        ops += [("H", CAT[0]), ("F1", CAT[0])]
        for q in CAT[1:]: ops += [("CX", CAT[0], q), ("F2", CAT[0], q)]
        if decompose:        # controlled-h = T^dag X T on the data qubit: T, CNOT from the cat qubit, T^dag (each a noisy gate)
            for d in range(7): ops += [("T", d), ("F1", d)] + ([("FZ", d)] if twirl else [])
            for d, q in enumerate(CAT): ops += [("CX", q, d), ("F2", q, d)]
            for d in range(7): ops += [("TD", d), ("F1", d)] + ([("FZ", d)] if twirl else [])
        else:
            for d, q in enumerate(CAT): ops += [("CH", q, d), ("F2", q, d)]
        for q in CAT: ops += [("H", q), ("F1", q)]
        for q in CAT: ops += [("M", q, f"cat{ci}")]
    if second_round: ops += rnd
    return ops


def locations(ops):
    """[(op index, kind, number of Pauli codes, weight of each code)]. Total fault probability of a location is p."""
    out = []
    for i, o in enumerate(ops):
        if o[0] == "F1": out.append((i, 3, 1 / 3))
        elif o[0] == "F2": out.append((i, 15, 1 / 15))
        elif o[0] in ("FX", "M"): out.append((i, 1, 1.0))
    return out


class Sim:
    def __init__(self, ops, t_err=(0.0, 0.0)):
        """t_err = (angle error added to T, angle error added to T^dag) in radians: coherent miscalibration of the check's physical T gates."""
        self.ops = ops
        self._cx = {}
        self.TG = np.diag([1, np.exp(1j * (np.pi / 4 + t_err[0]))])
        self.TD = np.diag([1, np.exp(-1j * (np.pi / 4 + t_err[1]))])

    def run(self, faults, rng, ideal=None, abort=True):
        """-> (accepted, data state or None). faults: {op index: pauli code}."""
        psi = np.zeros((2,) * NQ, complex); psi[(0,) * NQ] = 1
        def a1(U, q):
            nonlocal psi; psi = np.moveaxis(np.tensordot(U, psi, axes=([1], [q])), 0, q)
        def pauli(code, q):
            if code: a1(PAULI[code], q)
        def cx(c, t):
            nonlocal psi
            idx = [slice(None)] * NQ; idx[c] = 1; tt = t if t < c else t - 1
            sub = psi[tuple(idx)]; psi[tuple(idx)] = np.flip(sub, axis=tt).copy()
        def ch(c, t):
            idx = [slice(None)] * NQ; idx[c] = 1; tt = t if t < c else t - 1
            sub = psi[tuple(idx)]; psi[tuple(idx)] = np.moveaxis(np.tensordot(HP, sub, axes=([1], [tt])), 0, tt)
        def meas(q):
            nonlocal psi
            m = np.moveaxis(psi, q, 0); p0 = float(np.vdot(m[0], m[0]).real)
            b = 0 if rng.random() < p0 else 1
            keep = m[b] / np.sqrt(p0 if b == 0 else 1 - p0)
            psi = np.moveaxis(np.stack([keep, 0 * keep]) if b == 0 else np.stack([0 * keep, keep]), 0, q)
            return b
        syn_ok = True; cat_par = {}
        for i, o in enumerate(self.ops):
            k = o[0]
            if k == "PREP": a1(UT, o[1])
            elif k == "R":
                if meas(o[1]): a1(PAULI[1], o[1])
            elif k == "H": a1(HM, o[1])
            elif k == "CX": cx(o[1], o[2])
            elif k == "CH": ch(o[1], o[2])
            elif k == "T": a1(self.TG, o[1])
            elif k == "TD": a1(self.TD, o[1])
            elif k == "F1":
                pauli(faults.get(i, 0), o[1])
            elif k == "F2":
                c = faults.get(i, 0)
                if c: pa, pb = divmod(c, 4); pauli(pa, o[1]); pauli(pb, o[2])
            elif k == "FZ":                      # Pauli-twirled stand-in for a coherent T/T^dag angle error: Z with probability sin^2(delta/2)
                if faults.get(i, 0): a1(PAULI[3], o[1])
            elif k == "FX":
                if faults.get(i, 0): a1(PAULI[1], o[1])
            elif k == "M":
                b = meas(o[1]) ^ (1 if faults.get(i, 0) else 0)
                if o[2] == "syn":
                    if b: syn_ok = False
                    if abort and not syn_ok: return False, None
                else: cat_par[o[2]] = cat_par.get(o[2], 0) ^ b
        if any(cat_par.values()): return False, None
        if not syn_ok: return False, None
        for q in CAT: meas(q)                                    # collapse the aux qubits (already measured; makes them a basis state)
        # aux qubits are basis states; read the data vector
        for q in CAT:
            m = np.moveaxis(psi, q, 0)
            psi = np.moveaxis(np.stack([m[0], 0 * m[0]]) if np.linalg.norm(m[0]) > 0.5 else np.stack([0 * m[1], m[1]]), 0, q)
        idx = tuple(slice(None) if q < 7 else (0 if np.linalg.norm(np.moveaxis(psi, q, 0)[0]) > 0.5 else 1) for q in range(NQ))
        v = psi[idx]
        if not _in_codespace(v): return False, None
        return True, v

    def ideal(self, rng):
        ok, v = self.run({}, rng)
        assert ok, "noiseless run must be accepted"
        return v


def infidelity(v, ideal):
    return 1 - abs(np.vdot(ideal, v)) ** 2 / np.vdot(v, v).real


# ------------------------------------------------------------------------------------------------ fault statistics
def first_order(sim, ideal, rng, reps=4, kinds=None):
    """Exact sum over all single faults: returns (c1 = sum w*acc*(1-F), R1 = sum w*(1-acc), nfaults).
    Outcomes of random cat measurements are sampled `reps` times per fault."""
    c1 = R1 = 0.0; n = 0
    for (i, ncodes, w) in locations(sim.ops):
        if kinds is not None and sim.ops[i][0] not in kinds: continue
        for code in range(1, ncodes + 1):
            acc = inf = 0.0
            for _ in range(reps):
                ok, v = sim.run({i: code}, rng, ideal)
                if ok: acc += 1; inf += infidelity(v, ideal)
            c1 += w * inf / reps; R1 += w * (1 - acc / reps); n += 1
    return c1, R1, n


def second_order_sample(sim, ideal, rng, samples):
    """Importance-sample ordered fault pairs (f, g) at distinct locations with prob ~ w_f w_g. Returns (mean of acc*(1-F), mean of (1-acc), mean of acc, count)
    over the sampled pairs; multiply the first by W^2/2 to get c2 = sum over unordered pairs w_f w_g * acc*(1-F)."""
    locs = locations(sim.ops)
    flat = [(i, c, w) for (i, nc, w) in locs for c in range(1, nc + 1)]
    ws = np.array([f[2] for f in flat]); W = ws.sum(); pr = ws / W
    s_inf = s_acc = 0.0; s_inf2 = 0.0; n = 0
    while n < samples:
        a, b = rng.choice(len(flat), size=2, p=pr)
        if flat[a][0] == flat[b][0]: continue
        ok, v = sim.run({flat[a][0]: flat[a][1], flat[b][0]: flat[b][1]}, rng, ideal)
        n += 1
        if ok:
            s_acc += 1; f = infidelity(v, ideal); s_inf += f; s_inf2 += f * f
    return s_inf / n, s_acc / n, s_inf2 / n, n, W, len(locs)


def first_order_adaptive(sim, ideal, rng, pilot=12, deep=300, thresh=1e-6):
    """Like first_order, but the sampling of the random cat outcomes is concentrated where it matters: every fault gets `pilot` runs; faults that
    produced an accepted shot with infidelity > thresh get `deep` runs in total. Returns (c1, R1, number of deep faults, per-fault list).
    A fixed small number of repeats gives heavy-tailed estimates (rare outcome branches with large infidelity)."""
    c1 = R1 = 0.0; ndeep = 0; detail = []
    for (i, ncodes, w) in locations(sim.ops):
        for code in range(1, ncodes + 1):
            acc = inf = 0.0; n = pilot; hit = False
            for _ in range(pilot):
                ok, v = sim.run({i: code}, rng, ideal)
                if ok:
                    acc += 1; f = infidelity(v, ideal); inf += f; hit |= f > thresh
            if hit:
                ndeep += 1
                for _ in range(deep - pilot):
                    ok, v = sim.run({i: code}, rng, ideal)
                    if ok: acc += 1; inf += infidelity(v, ideal)
                n = deep
                detail.append((i, code, w * inf / n))
            c1 += w * inf / n; R1 += w * (1 - acc / n)
    return c1, R1, ndeep, detail
