"""Exact all-orders T-gate-error floor from Clifford signatures and code duality.

Expansion about the S-proxy: T(delta) = S (a I + b Z), a=(1+e^{-i pi/4}e^{i delta})/2, b=1-a.
A set M of Z insertions is accepted iff its detector signatures XOR to zero (M in the kernel K of the detector map)
and flips the logical iff the observable bits XOR to 1. If every accepted term carries phase +1 (verified exhaustively at d=3:
all 2048 terms), the accepted state is A0 |psi> + A1 |W>, with A0 + A1 = S, A0 - A1 = D,
  S = sum_{M in K} prod a^{1-m} b^m,   D = sum_{M in K} prod a^{1-m} ((-1)^lam b)^m.
The indicator of K is the Fourier average over the dual code R (row space of the detector map), so S and D are sums over 2^rank(R) codewords.
Conditional infidelity: eps(delta) = 1 - |<Psi0|Psi>|^2 / <Psi|Psi>,  Psi0 = Psi(delta=0).
Pauli-twirled counterpart: independent Z with probability q = sin^2(delta/2); eps_tw = (S_tw - D_tw) / (2 S_tw).
VALID ONLY WHERE THE CIRCUIT HAS A SINGLE ACCEPTED RECORD AND THE SIGN PROPERTY HOLDS (distance 3: verified exhaustively, scripts/kernel_phase_d3.py).
At distance 5 it fails its own consistency check (accepted mass at delta -> 0 is 0.25, not 1): that circuit has 4 random measurement bits (16 accepted records),
and kernel terms land in logical classes beyond Z-bar, so the two-class model above is incomplete there. A per-record variant with simple record characters also fails (mass 2.5).
Usage: python scripts/floor_macwilliams.py <circuit.stim> [delta ...]"""
import sys, numpy as np
sys.path.insert(0, "scripts")
from signature_counts_T import build, sig
import stim

def signatures(path):
    nd = stim.Circuit.from_file(path).flattened().num_detectors
    _, NT = build(path, -1)
    T = [sig(build(path, k)[0], nd) for k in range(NT)]
    return nd, NT, [t & ((1 << nd) - 1) for t in T], [(t >> nd) & 1 for t in T]

def dual_codewords(det, NT):
    """all codewords of R = row space of the detector map, as 0/1 arrays over the NT positions"""
    nd = max(max(d.bit_length() for d in det), 1)
    rows = [sum(((det[t] >> r) & 1) << t for t in range(NT)) for r in range(nd)]
    basis = []
    for v in rows:
        for b in basis: v = min(v, v ^ b)
        if v: basis.append(v)
    r = len(basis)
    words = np.zeros(1, dtype=np.uint64)
    for b in basis: words = np.concatenate([words, words ^ np.uint64(b)])
    return r, words

def gate_types(path):
    """+1 for T-type positions (S replaced by T), -1 for T^dagger-type, in the order of signature_counts_T.build"""
    out = []
    for inst in stim.Circuit.from_file(path).flattened().without_noise():
        n = inst.name; k = len(inst.targets_copy())
        if n in ("C_XYZ", "SQRT_X_DAG", "S_DAG"): out += [-1] * k      # S_DAG-type: T^dagger
        elif n in ("C_ZYX", "S"): out += [+1] * k                       # S-type: T
    return out
def tables(path):
    nd, NT, det, lam = signatures(path)
    r, words = dual_codewords(det, NT)
    lamv = sum(l << t for t, l in enumerate(lam))
    # number of positions with c_t xor lam_t = 1, and with c_t = 1, per codeword
    def pop(x):
        x = x.copy(); n = np.zeros(len(x), dtype=np.int64)
        for t in range(NT): n += ((x >> np.uint64(t)) & np.uint64(1)).astype(np.int64)
        return n
    wc = pop(words); wd = pop(words ^ np.uint64(lamv))
    ty = gate_types(path); assert len(ty) == NT, (len(ty), NT)
    # sum over the support of the (-1)^type * pi/4 phases, for c and for c xor lam
    def tsum(x):
        z = np.zeros(len(x), dtype=np.int64)
        for t in range(NT): z += ((x >> np.uint64(t)) & np.uint64(1)).astype(np.int64) * (-ty[t])
        return z
    return NT, r, wc, wd, sum(lam), tsum(words), tsum(words ^ np.uint64(lamv))

def eps_exact(tab, delta):
    NT, r, wc, wd, _, sc, sd = tab
    u = np.exp(-1j * np.pi / 4) * np.exp(1j * delta); a = (1 + u) / 2; b = 1 - a
    def amps(d):
        # a_t - b_t = u_t = exp(-/+ i pi/4) exp(i d): product over the support of the codeword; sc = sum of (-type_t) over support
        S = np.mean(np.exp(1j * (np.pi / 4 * sc + d * wc)))
        D = np.mean(np.exp(1j * (np.pi / 4 * sd + d * wd)))
        return (S + D) / 2, (S - D) / 2
    A0, A1 = amps(delta); B0, B1 = amps(0.0)
    mass = abs(A0) ** 2 + abs(A1) ** 2
    ov = np.conj(B0) * A0 + np.conj(B1) * A1
    norm0 = abs(B0) ** 2 + abs(B1) ** 2
    return 1 - abs(ov) ** 2 / (mass * norm0), mass

def eps_twirl(tab, delta):
    NT, r, wc, wd = tab[:4]
    q = np.sin(delta / 2) ** 2
    S = np.mean((1 - 2 * q) ** wc * 1.0)      # sum_K prod (1-q, q) = mean over R of prod (1-q+(-1)^c q)
    D = np.mean((1 - 2 * q) ** wd * 1.0)
    return (S - D) / (2 * S)

if __name__ == "__main__":
    path = sys.argv[1]; tab = tables(path)
    print("positions", tab[0], "dual rank", tab[1], "sum of observable bits", tab[4])
    for d in [float(x) for x in sys.argv[2:]] or [0.02, 0.05, 0.1]:
        e, m = eps_exact(tab, d); t = eps_twirl(tab, d)
        print(f"delta={d}: exact floor {e:.6e}  twirl {t:.6e}  ratio {e/t:.4f}  accepted mass {m:.6f}")
