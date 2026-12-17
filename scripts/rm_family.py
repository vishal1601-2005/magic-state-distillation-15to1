"""Coherent rotation errors in transversal-gate distillation with the [[2^m-1,1,3]] quantum Reed-Muller family (m=3 Steane/S, m=4 15-to-1/T, m=5 31-to-1/pi-8).

Accepted state after transversal R(phi + delta_t) on |+_L>, X-stabiliser projection:  A0 |ideal> + A1 |ideal flipped>, with
  A0 = 2^-m sum_c cos Phi(c),  A1 = 2^-m sum_c sin Phi(c),   Phi(c) = (1/2) sum_t (-1)^{c_t} delta_t,
c over the 2^m words of the simplex code (X-stabiliser group).  Conditional infidelity eps = A1^2/(A0^2+A1^2).
Uniform delta:  eps = [n sin(d/2) - sin(n d/2)]^2 / (n^2 + 1 + 2 n cos(2^(m-1) d)),  n = 2^m - 1;  leading (N3 d^3/8)^2, N3 = n(2^(m-1)-1)/3 = number of lines of PG(m-1,2).
Leading order for non-uniform delta_t:  eps = e3^2/64,  e3 = sum over lines {a,b,c} of PG(m-1,2) of delta_a delta_b delta_c.
Twirl: Z on qubit t with prob sin^2(delta_t/2).  Usage: python scripts/rm_family.py   (verifies m=3,4 by state vector)"""
import numpy as np, itertools
def simplex(m):
    n = (1 << m) - 1
    return np.array([[bin(c & t).count("1") & 1 for t in range(1, n + 1)] for c in range(1 << m)], dtype=np.int8)   # 2^m x n, row c = word
def eps_formula(m, delta):
    S = simplex(m); d = np.broadcast_to(np.asarray(delta, float), (S.shape[1],))
    Phi = 0.5 * ((1 - 2 * S) @ d); A0 = np.cos(Phi).mean(); A1 = np.sin(Phi).mean()
    return A1 ** 2 / (A0 ** 2 + A1 ** 2), A0 ** 2 + A1 ** 2
def eps_uniform(m, d):
    n = (1 << m) - 1
    return (n * np.sin(d / 2) - np.sin(n * d / 2)) ** 2 / (n * n + 1 + 2 * n * np.cos((1 << (m - 1)) * d))
def lines(m):
    n = (1 << m) - 1; return [(a, b, a ^ b) for a in range(1, n + 1) for b in range(a + 1, n + 1) if (a ^ b) > b]
def e3(m, delta):
    n = (1 << m) - 1; d = np.broadcast_to(np.asarray(delta, float), (n,))
    return sum(d[a - 1] * d[b - 1] * d[c - 1] for a, b, c in lines(m))
def eps_twirl(m, delta):
    """Pauli twirl: Z on qubit t with probability q_t = sin^2(delta_t/2); undetected = pattern in Hamming kernel, logical error = odd weight (Fourier over the simplex code)"""
    S = simplex(m); n = S.shape[1]; d = np.broadcast_to(np.asarray(delta, float), (n,)); r = 1 - 2 * np.sin(d / 2) ** 2
    f0 = np.mean([np.prod(r[S[c] == 1]) for c in range(1 << m)]); f1 = np.mean([np.prod(r[S[c] == 0]) for c in range(1 << m)])
    return (f0 - f1) / (2 * f0)
def n_lines(m): return ((1 << m) - 1) * ((1 << (m - 1)) - 1) // 3
def amplification(m, x):
    """E[coherent leading floor]/E[twirl leading floor] for delta_t = mu + xi_t, independent zero-mean xi, x = mu^2/(mu^2+sigma^2)"""
    N = n_lines(m); meet = 3 * ((1 << (m - 1)) - 2); disj = N - 1 - meet
    return (N + N * meet * x ** 2 + N * disj * x ** 3) / N
def statevector_eps(m, delta):
    """independent check: transversal gate on the explicit code state, then X-stabiliser projection and logical readout"""
    n = (1 << m) - 1; N = 1 << n; S = simplex(m)
    words = [sum(int(S[c, t]) << t for t in range(n)) for c in range(1 << m)]; ones = N - 1
    zero_L = np.zeros(N, complex); one_L = np.zeros(N, complex)
    for w in words: zero_L[w] = 2 ** (-m / 2); one_L[w ^ ones] = 2 ** (-m / 2)
    psi = (zero_L + one_L) / np.sqrt(2)
    phi = np.pi / 2 ** (m - 2); idx = np.arange(N)
    d = np.broadcast_to(np.asarray(delta, float), (n,)); ph = np.zeros(N)
    for t in range(n): ph += ((idx >> t) & 1) * (phi + d[t])
    psi = psi * np.exp(1j * ph)
    out = np.zeros(N, complex)
    for w in words: out += psi[idx ^ w]
    out /= 2 ** m
    a, b = np.vdot(zero_L, out), np.vdot(one_L, out)
    # ideal logical state: (|0> + e^{i phi (2^m -1)}|1>)/sqrt2
    ide = np.array([1, np.exp(1j * phi * n)]) / np.sqrt(2); v = np.array([a, b]); mass = np.vdot(v, v).real
    return 1 - abs(np.vdot(ide, v)) ** 2 / mass, mass
if __name__ == "__main__":
    rng = np.random.default_rng(1)
    for m in (3, 4):
        n = (1 << m) - 1
        for d in (0.02, 0.1):
            print(m, d, "statevec", statevector_eps(m, d), "formula", eps_formula(m, d)[0], "closed", eps_uniform(m, d))
        dd = rng.normal(0.03, 0.03, n)
        print(m, "random delta_t: statevec", statevector_eps(m, dd)[0], "Fourier formula", eps_formula(m, dd)[0])
    print("lines", {m: n_lines(m) for m in (3, 4, 5)}, "line enumeration check", len(lines(3)), len(lines(4)), len(lines(5)))
    d = rng.normal(0.0, 0.01, 15) + 0.01
    print("leading e3^2/64:", e3(4, d) ** 2 / 64, "exact:", eps_formula(4, d)[0])
    for x in (0.0, 0.5, 1.0):
        mu = np.sqrt(x) * 0.01; sg = np.sqrt(1 - x) * 0.01; ratios = []
        c = t = 0.0
        for _ in range(4000):
            dd = mu + rng.normal(0, sg, 15); c += e3(4, dd) ** 2 / 64; t += sum((dd[a-1] * dd[b-1] * dd[cc-1]) ** 2 for a, b, cc in lines(4)) / 64
        print("x", x, "MC amplification", c / t, "formula", amplification(4, x))
