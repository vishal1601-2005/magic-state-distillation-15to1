"""Circuit-level injection of |T> into the distance-3 colour (Steane) code, with one post-selected syndrome round.

What is simulated: a physical qubit holding |T> is encoded by a Clifford circuit into the 7-qubit code, then all six stabilisers
are measured once with one reused ancilla; shots with any non-trivial syndrome are discarded. Noise: depolarising after each gate,
reset flips, measurement flips, and (optionally) a depolarising error on the injected qubit itself.

The trick that keeps this inside a stabiliser simulator: after the physical T state is prepared, every gate is Clifford and every
noise source is a Pauli, so the circuit is a Pauli channel on the logical qubit plus a syndrome record, and BOTH are independent of
the input state. We therefore simulate eigenstate inputs (|+> and |+i>) in Stim and recover the |T> infidelity from
    infidelity = (P[accepted, anticommutes with X-bar] + P[accepted, anticommutes with Y-bar]) / (2 P[accepted]),
because X-bar errors and Y-bar errors each leave fidelity 1/2 with |T> and Z-bar errors leave 0. `statevector_check` verifies this
against a direct state-vector simulation with a real |T>.

What this does NOT cover: the cultivation (H_XY) check stage, growth to larger distance, escape, decoding of rejected-but-correctable
shots, idle noise, correlated noise, or the optimised injection circuit of the cultivation paper. The encoders here are generic.
"""
import itertools
import numpy as np
import stim

# Hamming parity-check matrix: column j (1..7) is the binary expansion of j. Qubit index = j - 1.
H3 = np.array([[(j >> k) & 1 for j in range(1, 8)] for k in range(3)], dtype=np.uint8)
STABS = [tuple(int(i) for i in np.nonzero(r)[0]) for r in H3]
ANC = 7


def _gf2_inv3(M):
    A = np.concatenate([M % 2, np.eye(3, dtype=np.uint8)], axis=1).astype(np.uint8)
    for c in range(3):
        p = [r for r in range(c, 3) if A[r, c]]
        if not p: return None
        A[[c, p[0]]] = A[[p[0], c]]
        for r in range(3):
            if r != c and A[r, c]: A[r] ^= A[c]
    return A[:, 3:]


def encoder_choices():
    """All (input qubit, pivots, fan-out targets, rows) giving a valid CNOT encoder of the Steane code.
    Input qubit starts as the state; pivots start in |+> and each controls its (row-reduced) X-stabiliser; fan-out targets copy the input."""
    out = []
    for q in range(7):
        others = [i for i in range(7) if i != q]
        for P in itertools.combinations(others, 3):
            inv = _gf2_inv3(H3[:, list(P)])
            if inv is None: continue
            R = (inv.astype(int) @ H3.astype(int)) % 2                   # row i has a 1 on pivot P[i] and 0 on the other pivots
            N = [i for i in range(7) if i not in P]                     # non-pivot qubits (includes q)
            # base word for logical 1: w supported on N with w_q = 1 and H w = 0
            for bits in itertools.product([0, 1], repeat=3):
                w = {q: 1, **{n: b for n, b in zip([n for n in N if n != q], bits)}}
                vec = np.zeros(7, dtype=int)
                for k, v in w.items(): vec[k] = v
                if not ((H3.astype(int) @ vec) % 2).any():
                    T = [k for k, v in w.items() if v and k != q]
                    rows = [[int(j) for j in np.nonzero(R[i])[0] if j != P[i]] for i in range(3)]
                    out.append(dict(q=q, P=P, T=T, rows=rows))
                    break
    return out


DEFAULT_ENCODER = next(e for e in encoder_choices() if e["q"] == 2 and e["P"] == (0, 1, 3))


DEFAULT_ROUND = [("Z", S) for S in STABS] + [("X", S) for S in STABS]


def build_ops(p1, p2, pm, pr, enc=DEFAULT_ENCODER, order=None, syndrome_round=True, p_inject=None, round_spec=None):
    """List of ops. ('PREP', q) = the injected state; ('R',q) reset; ('H',q); ('CX',c,t); ('M',q) Z-measure; plus noise ops.
    `order` (optional) = list of ('fan', t) / ('row', i, target) items fixing the CNOT order inside the encoder."""
    ops = []
    pin = p1 if p_inject is None else p_inject
    q, P = enc["q"], enc["P"]
    for d in range(7):
        if d == q:
            ops += [("PREP", d), ("DEP1", d, pin)]
        elif d in P:
            ops += [("R", d), ("XERR", d, pr), ("H", d), ("DEP1", d, p1)]
        else:
            ops += [("R", d), ("XERR", d, pr)]
    if order is None:
        order = [("fan", t) for t in enc["T"]] + [("row", i, t) for i in range(3) for t in enc["rows"][i]]
    for item in order:
        if item[0] == "fan": c, t = q, item[1]
        else: c, t = P[item[1]], item[2]
        ops += [("CX", c, t), ("DEP2", c, t, p2)]
    if syndrome_round:
        for typ, S in (round_spec or DEFAULT_ROUND):
            ops += [("R", ANC), ("XERR", ANC, pr)]
            if typ == "X": ops += [("H", ANC), ("DEP1", ANC, p1)]
            for d in S:
                c, t = (d, ANC) if typ == "Z" else (ANC, d)
                ops += [("CX", c, t), ("DEP2", c, t, p2)]
            if typ == "X": ops += [("H", ANC), ("DEP1", ANC, p1)]
            ops += [("M", ANC, pm)]
    return ops


def to_stim(ops, basis, final_check=True):
    """basis 'X' or 'Y': eigenstate input and matching logical observable (X^7 or Y^7), measured noiselessly at the end."""
    c = stim.Circuit(); nm = 0
    for op in ops:
        k = op[0]
        if k == "PREP": c.append({"X": "RX", "Y": "RY"}[basis], [op[1]])
        elif k == "R": c.append("R", [op[1]])
        elif k == "H": c.append("H", [op[1]])
        elif k == "CX": c.append("CX", [op[1], op[2]])
        elif k == "DEP1" and op[2] > 0: c.append("DEPOLARIZE1", [op[1]], op[2])
        elif k == "DEP2" and op[3] > 0: c.append("DEPOLARIZE2", [op[1], op[2]], op[3])
        elif k == "XERR" and op[2] > 0: c.append("X_ERROR", [op[1]], op[2])
        elif k == "M": c.append("M", [op[1]], op[2]); c.append("DETECTOR", [stim.target_rec(-1)]); nm += 1
    if final_check:                                  # noiseless closing round: stands in for the next stage's first stabiliser round
        for typ in "ZX":
            for S in STABS:
                c.append("MPP", [t for i, d in enumerate(S) for t in ((stim.target_combiner(),) if i else ()) + (stim.target_pauli(d, typ),)])
                c.append("DETECTOR", [stim.target_rec(-1)])
    c.append("MPP", _mpp_targets(basis))
    c.append("OBSERVABLE_INCLUDE", [stim.target_rec(-1)], 0)
    return c


def _mpp_targets(basis):
    t = []
    for i in range(7):
        if i: t.append(stim.target_combiner())
        t.append(stim.target_pauli(i, basis))
    return t


def exact_leading(p1=0.0, p2=0.0, pm=0.0, pr=0.0, p_inject=0.0, **kw):
    """First-order exact enumeration. Returns coefficients (per unit of the nonzero parameters, which are all set to the tiny value
    `eps` internally) of: logical infidelity with |T> among accepted shots, and rejection probability."""
    eps = 1e-8
    return leading_ops(build_ops(p1 * eps, p2 * eps, pm * eps, pr * eps, p_inject=p_inject * eps, **kw), eps)


def leading_ops(ops, eps):
    res = {}
    for b in "XY":
        dem = to_stim(ops, b).detector_error_model(approximate_disjoint_errors=True)
        flip = rej = 0.0
        for inst in dem:
            if inst.type != "error": continue
            prob = inst.args_copy()[0]
            dets = [t for t in inst.targets_copy() if t.is_relative_detector_id()]
            obs = [t for t in inst.targets_copy() if t.is_logical_observable_id()]
            if dets: rej += prob
            elif obs: flip += prob
        res[b] = (flip / eps, rej / eps)
    infid = 0.5 * (res["X"][0] + res["Y"][0])           # to first order P[accepted] = 1
    return infid, 0.5 * (res["X"][1] + res["Y"][1])


def sample(ops, shots, seed=None):
    """Monte Carlo with Stim. Returns (acceptance, infidelity with |T> among accepted, standard error of the infidelity)."""
    stats = {}
    for b in "XY":
        det, obs = to_stim(ops, b).compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
        acc = ~det.any(axis=1)
        stats[b] = (acc, acc & obs[:, 0])
    acc = stats["X"][0]
    # independent shots for X and Y runs: combine counts
    a_x, a_y = stats["X"][0].sum(), stats["Y"][0].sum()
    f_x, f_y = stats["X"][1].sum() / max(a_x, 1), stats["Y"][1].sum() / max(a_y, 1)
    infid = 0.5 * (f_x + f_y)
    se = 0.5 * np.sqrt(f_x * (1 - f_x) / max(a_x, 1) + f_y * (1 - f_y) / max(a_y, 1))
    return (a_x + a_y) / (2 * shots), infid, se


def _in_codespace(v):
    """v: 7-qubit state (a Pauli-error image of a code state, so each stabiliser has expectation +-1). True iff all are +1."""
    v = v / np.linalg.norm(v)
    for S in STABS:
        for P in ("X", "Z"):
            w = v.copy()
            for d in S:
                w = np.moveaxis(w, d, 0)
                w = np.stack([w[1], w[0]]) if P == "X" else np.stack([w[0], -w[1]])
                w = np.moveaxis(w, 0, d)
            if np.vdot(v, w).real < 0: return False
    return True


# ---------------------------------------------------------------- independent state-vector check with a real |T> -------------
def statevector_check(ops, shots, seed=0, prep="T", final_check=True):
    """Direct simulation of the same circuit on 8 qubits with the actual non-Clifford input |T> = T|+>.
    Returns (acceptance, infidelity of accepted shots against the ideally encoded |T>, standard error)."""
    rng = np.random.default_rng(seed); n = 8
    T1 = {"T": np.array([1, np.exp(1j * np.pi / 4)]), "+": np.array([1, 1]), "+i": np.array([1, 1j])}[prep] / np.sqrt(2)

    def apply1(psi, U, q):
        psi = np.moveaxis(psi, q, 0); psi = np.tensordot(U, psi, axes=(1, 0)); return np.moveaxis(psi, 0, q)

    def cx(psi, c, t):
        psi = psi.copy(); idx = [slice(None)] * n; idx[c] = 1
        sub = psi[tuple(idx)]; tt = t if t < c else t - 1
        psi[tuple(idx)] = np.flip(sub, axis=tt).copy(); return psi

    Hm = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    P1 = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    def run(noisy):
        psi = np.zeros((2,) * n, dtype=complex); psi[(0,) * n] = 1; syn = []
        for op in ops:
            k = op[0]
            if k == "PREP": psi = apply1(psi, np.outer(T1, [1, 0]) + np.outer(np.array([-np.conj(T1[1]), np.conj(T1[0])]), [0, 1]), op[1])
            elif k == "R":
                q = op[1]; m = np.moveaxis(psi, q, 0); p0 = np.linalg.norm(m[0]) ** 2
                if rng.random() < p0: m = np.stack([m[0] / np.sqrt(p0), 0 * m[0]])
                else: m = np.stack([m[1] / np.sqrt(1 - p0), 0 * m[1]])
                psi = np.moveaxis(m, 0, q)
            elif k == "H": psi = apply1(psi, Hm, op[1])
            elif k == "CX": psi = cx(psi, op[1], op[2])
            elif k == "XERR" and noisy and rng.random() < op[2]: psi = apply1(psi, P1[0], op[1])
            elif k == "DEP1" and noisy and rng.random() < op[2]: psi = apply1(psi, P1[rng.integers(3)], op[1])
            elif k == "DEP2" and noisy and rng.random() < op[3]:
                a = rng.integers(15) + 1
                pa, pb = divmod(a, 4)
                I2 = np.eye(2); Pm = [I2] + P1
                psi = apply1(apply1(psi, Pm[pa], op[1]), Pm[pb], op[2])
            elif k == "M":
                q = op[1]; m = np.moveaxis(psi, q, 0); p0 = np.linalg.norm(m[0]) ** 2
                out = 0 if rng.random() < p0 else 1
                m = np.stack([m[0], 0 * m[0]]) / np.sqrt(p0) if out == 0 else np.stack([0 * m[1], m[1]]) / np.sqrt(1 - p0)
                psi = np.moveaxis(m, 0, q)
                syn.append(out ^ (1 if (noisy and rng.random() < op[2]) else 0))
        return psi, syn
    ideal, syn0 = run(False)
    assert not any(syn0), "noiseless syndrome must be trivial"
    ideal = ideal[..., 0] if np.linalg.norm(ideal[..., 0]) > 0.5 else ideal[..., 1]   # drop the ancilla (a basis state after M)
    acc = 0; infid_sum = 0.0; sq = 0.0
    for _ in range(shots):
        psi, syn = run(True)
        if any(syn): continue
        v = psi[..., 0] if np.linalg.norm(psi[..., 0]) > 0.5 else psi[..., 1]
        if final_check and not _in_codespace(v): continue
        f = abs(np.vdot(ideal, v)) ** 2 / np.linalg.norm(v) ** 2
        acc += 1; infid_sum += 1 - f; sq += (1 - f) ** 2
    mean = infid_sum / max(acc, 1); var = sq / max(acc, 1) - mean ** 2
    return acc / shots, mean, np.sqrt(max(var, 0) / max(acc, 1))


# Encoder + CNOT order found by scripts/search_injection.py (hill-climb on the exact first-order p2 coefficient; 4/15 vs 2/3 for the default).
OPTIMISED = dict(
    enc={'q': 4, 'P': (2, 3, 5), 'T': [1, 6], 'rows': [[0, 4, 6], [0, 1, 6], [0, 1, 4]]},
    order=[('row', 2, 0), ('row', 2, 1), ('row', 1, 6), ('row', 1, 0), ('row', 0, 6), ('row', 0, 0), ('fan', 1), ('fan', 6),
           ('row', 1, 1), ('row', 2, 4), ('row', 0, 4)],
)
