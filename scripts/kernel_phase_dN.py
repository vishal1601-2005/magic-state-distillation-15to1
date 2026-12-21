"""Sign property of the accepted Z-insertion terms for any distance, by Pauli algebra on the stabiliser state (no state vector).

Measurements are deferred to ancillas and resets to fresh qubits, so the S-proxy circuit is a unitary Clifford circuit U on N qubits with state psi = U|0>.
A Z insertion at T position i becomes, at the end of the circuit, a signed Pauli P_i = U_after Z U_after^dagger.  A set M of insertions gives P_M psi with
P_M the time-ordered product.  M is undetected iff P_M commutes with every detector parity (Z on the ancillas of its measurements); it flips the logical iff
P_M anticommutes with the observable parity O.  The property needed for the closed form is t(M) = <psi| P_M P_*^{flip(M)} |psi> = +1 for all undetected M,
where P_* is a fixed undetected set that flips O.  t is (-1)^{quadratic form} on the undetected code K, so t = +1 on K iff it holds on a basis and on all sums
of two basis elements; both are checked.  Random elements are checked as a cross-validation.

Usage: PYTHONPATH=. python scripts/kernel_phase_dN.py <circuit.stim> [out.json]"""
import sys, json, itertools, random, stim

SEQ = {"C_XYZ": ["S_DAG", "MARK", "H"], "C_ZYX": ["H", "S", "MARK"], "SQRT_X_DAG": ["H", "S_DAG", "MARK", "H"]}


def deferred(path, skip_logical_product=False, frame_fix=False):
    src = stim.Circuit.from_file(path).flattened().without_noise()
    qmap = {}
    nq = [0]

    def fresh():
        nq[0] += 1
        return nq[0] - 1

    def m(q):
        if q not in qmap: qmap[q] = fresh()
        return qmap[q]

    out = stim.Circuit()
    tsim = stim.TableauSimulator(); tsim.set_num_qubits(src.num_qubits + 1)
    fixes = []
    def pstr(pairs):
        p = stim.PauliString(src.num_qubits + 1)
        for letter, q in pairs: p[q] = {"X": 1, "Y": 2, "Z": 3}[letter]
        return p
    def correction(a, pairs):
        # if the measurement of this Pauli product is random, flip a stabiliser element that anticommutes with it when the (deferred) outcome bit is 1
        Q = pstr(pairs)
        if tsim.peek_observable_expectation(Q) != 0: return
        for g in tsim.canonical_stabilizers():
            if not g.commutes(Q):
                for q in range(len(g)):
                    l = g[q]
                    if l: out.append({1: "CX", 2: "CY", 3: "CZ"}[l], [a, m(q)])
                fixes.append(len(anc)); return
    marks = []  # (instruction index in `out` at which Z is inserted, qubit)
    anc = []    # ancilla qubit of each measurement record
    dets, obs = [], []
    for inst in src:
        n = inst.name
        ts = inst.targets_copy()
        if n in ("TICK", "QUBIT_COORDS"): continue
        if frame_fix and n in ("R", "RX", "H", "S", "S_DAG", "CZ", "CX", "SQRT_X") + tuple(SEQ):
            c1 = stim.Circuit(); c1.append(n, [t.value for t in ts]); tsim.do(c1)
        if n == "R":
            for t in ts: qmap[t.value] = fresh()
        elif n == "RX":
            for t in ts:
                qmap[t.value] = fresh(); out.append("H", [qmap[t.value]])
        elif n in ("H", "S", "S_DAG", "CZ", "CX", "SQRT_X", "SQRT_X_DAG_PLAIN"):
            out.append(n, [m(t.value) for t in ts])
        elif n in SEQ:
            for t in ts:
                q = m(t.value)
                for g in SEQ[n]:
                    if g == "MARK": marks.append((len(out), q))
                    else: out.append(g, [q])
        elif n == "M":
            for t in ts:
                a = fresh(); out.append("CX", [m(t.value), a]); anc.append(a)
                if frame_fix:
                    correction(a, [("Z", t.value)]); c1 = stim.Circuit(); c1.append("M", [t.value]); tsim.do(c1)
        elif n == "MX":
            for t in ts:
                a = fresh(); q = m(t.value); out.append("H", [q]); out.append("CX", [q, a]); out.append("H", [q]); anc.append(a)
                if frame_fix:
                    correction(a, [("X", t.value)]); c1 = stim.Circuit(); c1.append("MX", [t.value]); tsim.do(c1)
        elif n == "MPP":
            prods, cur, glue = [], [], False
            for t in ts:
                if t.is_combiner: glue = True; continue
                if glue and cur: cur.append(t)
                else:
                    if cur: prods.append(cur)
                    cur = [t]
                glue = False
            if cur: prods.append(cur)
            for pi, pr in enumerate(prods):
                a = fresh()
                if skip_logical_product and pi == 0 and not any(getattr(x, '_done', False) for x in []):
                    for t in pr: m(t.value)
                    anc.append(a); continue
                for t in pr:
                    q = m(t.value)
                    if t.is_x_target: out.append("H", [q])
                    elif t.is_y_target: out.append("H_YZ", [q])
                    out.append("CX", [q, a])
                    if t.is_x_target: out.append("H", [q])
                    elif t.is_y_target: out.append("H_YZ", [q])
                anc.append(a)
                if frame_fix:
                    pairs = [("XYZ"[0 if t.is_x_target else 1 if t.is_y_target else 2], t.value) for t in pr]
                    correction(a, pairs)
                    c1 = stim.Circuit(); tg = []
                    for i, (l, q0) in enumerate(pairs):
                        if i: tg.append(stim.target_combiner())
                        tg.append({"X": stim.target_x, "Y": stim.target_y, "Z": stim.target_z}[l](q0))
                    c1.append("MPP", tg); tsim.do(c1)
        elif n == "DETECTOR":
            dets.append([anc[len(anc) + t.value] for t in ts])
        elif n == "OBSERVABLE_INCLUDE":
            obs += [anc[len(anc) + t.value] for t in ts]
        else:
            raise ValueError("unhandled instruction " + n)
    return out, marks, dets, obs, nq[0]


def zstring(N, qs):
    p = stim.PauliString(N)
    for q in qs: p *= stim.PauliString({q: "Z"}) if False else _z(N, q)
    return p


def _z(N, q):
    p = stim.PauliString(N); p[q] = 3; return p


def anticommute(a, b): return not a.commutes(b)


def main(path, outpath=None, nrandom=3000):
    circ, marks, dets, obs, N = deferred(path)
    NT = len(marks)
    Dop = [zstring(N, qs) for qs in dets]
    Oop = zstring(N, obs)
    P = []
    for idx, q in marks:
        tab = stim.Tableau.from_circuit(circ[idx:] + stim.Circuit("I %d" % (N - 1)))
        P.append(tab(_z(N, q)))
    # signatures
    sigD = []
    for p in P:
        v = 0
        for i, d in enumerate(Dop):
            if anticommute(p, d): v |= 1 << i
        sigD.append(v)
    sigO = [int(anticommute(p, Oop)) for p in P]
    # kernel of detector signatures over F2 (positions 0..NT-1)
    rows = []  # (sig, combo)
    basis = []
    kernel = []
    for i in range(NT):
        v, c = sigD[i], 1 << i
        for bv, bc in basis:
            if v ^ bv < v: v ^= bv; c ^= bc
        if v: basis.append((v, c)); basis.sort(reverse=True)
        else: kernel.append(c)
    rankD = len(basis)

    def flip(c): return sum(sigO[i] for i in range(NT) if c >> i & 1) & 1

    def product(c):
        # later insertions on the left
        idxs = sorted([i for i in range(NT) if c >> i & 1], key=lambda i: marks[i][0], reverse=True)
        r = stim.PauliString(N)
        for i in idxs: r = r * P[i]
        return r

    sim = stim.TableauSimulator(); sim.do(circ)
    star = next(c for c in kernel + [a ^ b for a, b in itertools.combinations(kernel, 2)] if flip(c))
    Pstar = product(star)

    def t(c):
        r = product(c)
        if flip(c): r = r * Pstar
        e = sim.peek_observable_expectation(r) if r.sign in (1, -1) else None
        return e, r.sign

    res = {"T_positions": NT, "qubits_deferred": N, "rank_detector_signatures": rankD, "kernel_dim": len(kernel),
           "checks": {}}
    bad = []; cnt = 0
    for c in kernel:
        e, s = t(c); cnt += 1
        if e != 1: bad.append(("basis", bin(c), e, str(s)))
    for a, b in itertools.combinations(kernel, 2):
        e, s = t(a ^ b); cnt += 1
        if e != 1: bad.append(("pair", bin(a ^ b), e, str(s)))
    rnd = random.Random(1)
    for _ in range(nrandom):
        c = 0
        for k in kernel:
            if rnd.random() < 0.5: c ^= k
        e, s = t(c); cnt += 1
        if e != 1: bad.append(("random", bin(c), e, str(s)))
    res["checks"] = {"evaluated": cnt, "failures": len(bad), "first_failures": bad[:5]}
    res["sign_property_holds"] = len(bad) == 0
    res["observable_flip_bit_independent_of_detectors"] = bool(star)
    print(json.dumps(res, indent=1))
    if outpath: json.dump(res, open(outpath, "w"), indent=1)
    return res, (circ, marks, P, sigD, sigO, kernel)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
