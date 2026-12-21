"""Exact all-orders T-gate-error floor at any distance, record-resolved (works at d=5 where floor_macwilliams.py fails).

Setup. Measurements are deferred to ancillas (the logical-Y product MPP[0] is NOT measured: Sim reads that error from the state), so the S-proxy circuit is a unitary
Clifford circuit with stabiliser state psi_all.  T(delta) = S (aI+bZ), so the real-T output is  sum_M c_M P_M psi_all  over Z-insertion sets M, c_M = prod a^{1-m} b^m,
P_M the time-ordered product of the propagated Paulis.  Only M with undetected detector signature (kernel K_D, dim 53-14 at d=5) survive.
For every M in K_D we find  P_M psi_all = eps(M) Z_{S1(M)} P_*^{f(M)} psi_all  (exact state equality; S1 a set of record bits, P_* a fixed logical-flipping element).
The script verifies that eps is a character on K_D (basis, all pairs, random elements), so that S1, f and eps are linear / multiplicative and the sums over K_D reduce by
MacWilliams to 2^14 dual words, separately for every measurement record r.  Per record the state is A_0(r) chi_0(r) + A_1(r) chi_*(r), with chi_f(r) = <r|P_*^f psi_all>.
Infidelity is taken against the noiseless (delta=0) record state, and the Pauli twirl (Z after each T with q = sin^2(delta/2)) is computed with the same data.
Usage: PYTHONPATH=. python scripts/floor_exact_records.py <circuit.stim> [delta ...]"""
import sys, json, itertools, random, cmath
import numpy as np, stim
sys.path.insert(0, "scripts")
import kernel_phase_dN as K
from kernel_phase_dN import _z, zstring, anticommute

def build(path):
    # re-run deferred() but also record gate type of each mark
    src = stim.Circuit.from_file(path).flattened().without_noise()
    types = []
    j = 0
    for inst in src:
        if inst.name in K.SEQ:
            for t in inst.targets_copy():
                types.append(0 if inst.name == "C_ZYX" else 1)   # 0: T (S-type), 1: T^dagger (S_DAG-type)
    return types

def symp(p, N):
    xs, zs = p.to_numpy()
    v = 0
    for i in np.flatnonzero(xs): v |= 1 << int(i)
    for i in np.flatnonzero(zs): v |= 1 << (N + int(i))
    return v

class Elim:
    def __init__(self): self.rows = []  # (vec, combo) sorted by leading bit
    def add(self, vec, combo):
        for v, c in self.rows:
            if vec ^ v < vec: vec ^= v; combo ^= c
        if vec: self.rows.append((vec, combo)); self.rows.sort(key=lambda t: -t[0])
    def reduce(self, vec):
        combo = 0
        for v, c in self.rows:
            if vec ^ v < vec: vec ^= v; combo ^= c
        return vec, combo

def setup(path):
    circ, marks, dets, obs, N = K.deferred(path, skip_logical_product=True, frame_fix=bool(__import__('os').environ.get('FRAME_FIX')))
    NT = len(marks); types = build(path)
    assert len(types) == NT
    P = [stim.Tableau.from_circuit(circ[i:] + stim.Circuit("I %d" % (N - 1)))(_z(N, q)) for i, q in marks]
    import os
    drop = {int(x) for x in os.environ.get("DROP_DET", "").split(",") if x}
    Dop = [zstring(N, q) for i, q in enumerate(dets) if i not in drop]
    sim = stim.TableauSimulator(); sim.do(circ)
    gens = [sim.current_inverse_tableau().inverse().z_output(k) for k in range(N)]
    tg, ctrl = set(), set()
    for inst in circ:
        if inst.name == "CX":
            t = [x.value for x in inst.targets_copy()]
            for j in range(0, len(t), 2): ctrl.add(t[j]); tg.add(t[j + 1])
    anc = sorted(q for q in tg if q not in ctrl)
    return dict(circ=circ, marks=marks, dets=dets, N=N, NT=NT, types=types, P=P, Dop=Dop, sim=sim, gens=gens, anc=anc)

def analyse(path, ntest=2000, seed=1):
    S = setup(path); N, NT, P, marks = S["N"], S["NT"], S["P"], S["marks"]; sim, gens, anc = S["sim"], S["gens"], S["anc"]
    sD = [sum(1 << i for i, d in enumerate(S["Dop"]) if anticommute(p, d)) for p in P]
    basis, KD = [], []
    for i, v in enumerate(sD):
        c = 1 << i
        for bv, bc in basis:
            if v ^ bv < v: v ^= bv; c ^= bc
        if v: basis.append((v, c)); basis.sort(reverse=True)
        else: KD.append(c)
    rankD = NT - len(KD)
    def prod(m):
        idx = sorted([i for i in range(NT) if m >> i & 1], key=lambda i: marks[i][0], reverse=True)
        r = stim.PauliString(N)
        for i in idx: r = r * P[i]
        return r
    # E = <Stab, Z_anc>
    E = Elim(); ng = len(gens)
    for j, g in enumerate(gens): E.add(symp(g, N), 1 << j)
    for k, a in enumerate(anc): E.add(symp(_z(N, a), N), 1 << (ng + k))
    inE = lambda p: E.reduce(symp(p, N))[0] == 0
    cls = []
    star = None
    for c in KD:
        if not inE(prod(c)):
            star = c; break
    Pstar = prod(star) if star else None
    def decompose(m, f):
        p = prod(m)
        if f: p = Pstar * p
        vec, combo = E.reduce(symp(p, N))
        assert vec == 0, "element outside <Stab, Z_anc, P_*>"
        S1 = [anc[k] for k in range(len(anc)) if combo >> (ng + k) & 1]
        return S1
    def eps_of(m, f, S1):
        t = stim.PauliString(N)
        for a in S1: t = t * _z(N, a)
        if f: t = t * Pstar
        Q = t.__invert__() if False else (t * prod(m)) if False else None
        # Q = (Z_S1 P_*^f)^dagger P_M
        td = stim.PauliString(N)
        # dagger of a product of Hermitian Paulis = reversed product
        if f: td = td * Pstar
        for a in reversed(S1): td = td * _z(N, a)
        Q = td * prod(m)
        ph = Q.sign; Qh = Q * (1 / ph)
        e = sim.peek_observable_expectation(Qh)
        return e * ph
    fl, S1s, eps = [], [], []
    for c in KD:
        p = prod(c)
        f = 0 if inE(p) else 1
        S1 = decompose(c, f); fl.append(f); S1s.append(S1)
        eps.append(eps_of(c, f, S1))
    # character test
    def comb_state(sel):
        m = 0; f = 0; s = set()
        for j in sel: m ^= KD[j]; f ^= fl[j]; s ^= set(S1s[j])
        return m, f, sorted(s)
    def predicted(sel):
        e = 1
        for j in sel: e *= eps[j]
        return e
    bad = 0; tested = 0
    rnd = random.Random(seed)
    sels = [(a, b) for a, b in itertools.combinations(range(len(KD)), 2)]
    sels += [tuple(j for j in range(len(KD)) if rnd.random() < 0.5) for _ in range(ntest)]
    for sel in sels:
        m, f, s = comb_state(sel)
        # f must equal the true class of P_M
        if f != (0 if inE(prod(m)) else 1): bad += 1; continue
        e = eps_of(m, f, s); tested += 1
        if abs(e - predicted(sel)) > 1e-9: bad += 1
    info = dict(T_positions=NT, rank_detectors=rankD, dim_KD=len(KD), has_logical_class=star is not None, eps_values=sorted({str(complex(round(e.real), round(e.imag))) for e in eps}),
                character_tests=tested, character_failures=bad)
    return S, KD, fl, S1s, eps, star, info

# ---------------------------------------------------------------- evaluation
def per_position(S, KD, fl, S1s):
    """linear extension of f and S1 from K_D to single positions (complement basis maps to 0)"""
    NT = S["NT"]; anc = S["anc"]; ai = {a: i for i, a in enumerate(anc)}
    el = Elim()
    for j, c in enumerate(KD): el.add(c, 1 << j)
    comp = []
    for t in range(NT):
        if el.reduce(1 << t)[0]: el.add(1 << t, 0); comp.append(t)   # independent complement vector, combo 0 (maps to zero)
    f_t, sig_t = [], []
    for t in range(NT):
        v, combo = el.reduce(1 << t)
        assert v == 0
        f = 0; s = 0
        for j in range(len(KD)):
            if combo >> j & 1:
                f ^= fl[j]
                for a in S1s[j]: s ^= 1 << ai[a]
        f_t.append(f); sig_t.append(s)
    return f_t, sig_t

def records(S, star):
    """R_0 = supp(psi_all) records as ints over the ancilla list, and x* = record shift of P_*"""
    sim, gens, anc, N = S["sim"], S["gens"], S["anc"], S["N"]
    s2 = stim.TableauSimulator(); s2.do(S["circ"])
    ref = 0
    for i, a in enumerate(anc):
        if s2.measure(a): ref |= 1 << i
    xs = []
    for g in gens:
        x = 0
        for i, a in enumerate(anc):
            if g[a] in (1, 2): x |= 1 << i        # X or Y on that ancilla
        if x: xs.append(x)
    el = Elim()
    for x in xs: el.add(x, 0)
    span = [0]
    for v, _ in el.rows: span = span + [w ^ v for w in span]
    return ref, sorted(set(span)), el

_CACHE = {}
def evaluate(path, deltas, rec_limit=64, flip=()):
    if path not in _CACHE: _CACHE[path] = analyse(path)
    S, KD, fl, S1s, eps, star, info = _CACHE[path]
    S = dict(S); S['types'] = [t ^ (i in flip) for i, t in enumerate(S['types'])]
    assert info["character_failures"] == 0 and set(eps) == {1}
    NT, N, anc = S["NT"], S["N"], S["anc"]
    f_t, sig_t = per_position(S, KD, fl, S1s)
    ref, span, el = records(S, star)
    R0 = {ref ^ x for x in span}
    # x* : X-part of P_* on ancillas
    Pst = None
    idx = sorted([i for i in range(NT) if star >> i & 1], key=lambda i: S["marks"][i][0], reverse=True)
    Pst = stim.PauliString(N)
    for i in idx: Pst = Pst * S["P"][i]
    xstar = 0
    for i, a in enumerate(anc):
        if Pst[a] in (1, 2): xstar |= 1 << i
    nr = len(span).bit_length() - 1
    recs = sorted(R0 | {r ^ xstar for r in R0})
    s0 = np.array([r in R0 for r in recs], float); s1 = np.array([(r ^ xstar) in R0 for r in recs], float)
    # dual code of K_D = row space of detector signature matrix
    sD = [sum(1 << i for i, d in enumerate(S["Dop"]) if anticommute(p, d)) for p in S["P"]]
    nd = len(S["Dop"])
    rows = [sum(((sD[t] >> r) & 1) << t for t in range(NT)) for r in range(nd)]
    bas = []
    for v in rows:
        for b in bas: v = min(v, v ^ b)
        if v: bas.append(v)
    words = np.zeros(1, dtype=np.uint64)
    for b in bas: words = np.concatenate([words, words ^ np.uint64(b)])
    Y = np.array([[(int(w) >> t) & 1 for t in range(NT)] for w in words], dtype=np.int8)   # (2^r, NT)
    ysign = 1 - 2 * Y.astype(float)
    KDsize = 2.0 ** len(KD); scale = KDsize / 2.0 ** NT
    ftw = 1 - 2 * np.array(f_t, float)
    # record characters
    zeta = np.array([[1 - 2 * (bin(r & sig_t[t]).count("1") & 1) for t in range(NT)] for r in recs], float)   # (nrec, NT)
    types = S["types"]
    out = []
    for dl in deltas:
        u = [cmath.exp(1j * dl - 1j * np.pi / 4) if ty == 0 else cmath.exp(1j * dl + 1j * np.pi / 4) for ty in types]
        a = np.array([(1 + x) / 2 for x in u]); b = np.array([(1 - x) / 2 for x in u])
        def amps(a, b):
            Wf = []
            for h in (0, 1):
                tw = ftw if h else np.ones(NT)
                res = np.empty(len(recs), complex)
                for k in range(len(recs)):
                    w1 = zeta[k] * tw * b
                    res[k] = scale * np.prod(a[None, :] + ysign * w1[None, :], axis=1).sum()
                Wf.append(res)
            return [(Wf[0] + Wf[1]) / 2, (Wf[0] - Wf[1]) / 2]      # unmasked amplitudes A~_0, A~_1
        u0 = [cmath.exp(-1j * np.pi / 4) if ty == 0 else cmath.exp(1j * np.pi / 4) for ty in types]
        a0 = np.array([(1 + x) / 2 for x in u0]); b0 = np.array([(1 - x) / 2 for x in u0])
        A = amps(a, b); A0 = amps(a0, b0)
        v = np.stack([s0 * A[0], s1 * A[1]]); v0 = np.stack([s0 * A0[0], s1 * A0[1]])
        w = 2.0 ** (-nr)
        pacc = w * (np.abs(v) ** 2).sum()
        ov = (np.conj(v0) * v).sum(0); n0 = (np.abs(v0) ** 2).sum(0)
        perp = (np.abs(v) ** 2).sum(0) - np.abs(ov) ** 2 / n0
        # stable perpendicular norm
        vp = v - (ov / n0)[None, :] * v0
        inf_exact = w * (np.abs(vp) ** 2).sum() / pacc
        p0 = w * (np.abs(v0) ** 2).sum()
        # twirl on the S-proxy circuit: independent Z with q; error = logical flip (f=1)
        q = np.sin(dl / 2) ** 2
        def tw(h):
            tws = ftw if h else np.ones(NT)
            return scale * np.prod((1 - q) + ysign * (q * tws)[None, :], axis=1).sum()
        P0, P1 = (tw(0) + tw(1)) / 2, (tw(0) - tw(1)) / 2
        out.append(dict(delta=dl, p_accept=pacc.real, p_accept_ideal=p0.real, eps_exact=float(inf_exact), eps_twirl=float((P1 / (P0 + P1)).real),
                        ratio=float(inf_exact / (P1 / (P0 + P1)).real), n_records=len(recs), n_random_bits=nr, x_star_in_support=bool(s0.min() == 1 and s1.min() == 1)))
    return info, out

if __name__ == "__main__":
    path = sys.argv[1]; ds = [float(x) for x in sys.argv[2:]] or [0.0, 0.02, 0.05, 0.1]
    info, out = evaluate(path, ds); print(json.dumps(info)); 
    for o in out: print(json.dumps(o))
