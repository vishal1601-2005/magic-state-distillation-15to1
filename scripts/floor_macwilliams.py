"""Exact all-orders T-gate-error floor from Clifford signatures and code duality.

Expansion about the S-proxy: T(delta) = S (a I + b Z), a=(1+e^{-i pi/4}e^{i delta})/2, b=1-a.
A set M of Z insertions is accepted iff its detector signatures XOR to zero (M in the kernel K of the detector map)
and flips the logical iff the observable bits XOR to 1. If every accepted term carries phase +1 (verified exhaustively at d=3:
all 2048 terms), the accepted state is A0 |psi> + A1 |W>, with A0 + A1 = S, A0 - A1 = D,
  S = sum_{M in K} prod a^{1-m} b^m,   D = sum_{M in K} prod a^{1-m} ((-1)^lam b)^m.
The indicator of K is the Fourier average over the dual code R (row space of the detector map), so S and D are sums over 2^rank(R) codewords.
Conditional infidelity: eps(delta) = 1 - |<Psi0|Psi>|^2 / <Psi|Psi>,  Psi0 = Psi(delta=0).
Pauli-twirled counterpart: independent Z with probability q = sin^2(delta/2); eps_tw = (S_tw - D_tw) / (2 S_tw).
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
    return NT, r, wc, wd, sum(lam)

def eps_exact(tab, delta):
    NT, r, wc, wd, _ = tab
    u = np.exp(-1j * np.pi / 4) * np.exp(1j * delta); a = (1 + u) / 2; b = 1 - a
    def amps(d):
        u = np.exp(-1j * np.pi / 4) * np.exp(1j * d); a = (1 + u) / 2; b = 1 - a
        S = np.mean((a + b) ** (NT - wc) * (a - b) ** wc)
        D = np.mean((a + b) ** (NT - wd) * (a - b) ** wd)
        return (S + D) / 2, (S - D) / 2
    A0, A1 = amps(delta); B0, B1 = amps(0.0)
    mass = abs(A0) ** 2 + abs(A1) ** 2
    ov = np.conj(B0) * A0 + np.conj(B1) * A1
    norm0 = abs(B0) ** 2 + abs(B1) ** 2
    return 1 - abs(ov) ** 2 / (mass * norm0), mass

def eps_twirl(tab, delta):
    NT, r, wc, wd, _ = tab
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
