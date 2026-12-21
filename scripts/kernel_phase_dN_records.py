"""Record-resolved sign property (any distance). Terms interfere only if they leave the same measurement record, i.e. P_M psi proportional to P_R psi.
K_D = insertion sets commuting with all detectors.  v(M) = commutation of P_M with the N stabiliser generators of psi (linear in M).  K_s = {M in K_D: v(M) in {0, v*}} with v* the
vector of a fixed logical-flipping set.  Cosets of K_s in K_D are orthogonal output classes.  For each class representative R we check that
P_{R+N} psi = +P_R P_*^{flip(N)} psi for N in K_s (basis and all pair sums; the sign is a quadratic form in N)."""
import sys, json, itertools, random, stim
sys.path.insert(0, "scripts")
from kernel_phase_dN import deferred, zstring, _z, anticommute

def run(path, ncos=40, seed=1):
    circ, marks, dets, obs, N = deferred(path); NT = len(marks)
    Dop = [zstring(N, q) for q in dets]; Oop = zstring(N, obs)
    P = [stim.Tableau.from_circuit(circ[i:] + stim.Circuit("I %d" % (N - 1)))(_z(N, q)) for i, q in marks]
    sim = stim.TableauSimulator(); sim.do(circ)
    gens = [sim.current_inverse_tableau().inverse().z_output(k) for k in range(N)]
    def vec(p, ops):
        v = 0
        for i, g in enumerate(ops):
            if anticommute(p, g): v |= 1 << i
        return v
    sD = [vec(p, Dop) for p in P]; sS = [vec(p, gens) for p in P]; sO = [int(anticommute(p, Oop)) for p in P]
    def nullspace(vecs):  # combos c (bitmask over NT) with xor of vecs = 0
        basis, ker = [], []
        for i, v in enumerate(vecs):
            c = 1 << i
            for bv, bc in basis:
                if v ^ bv < v: v ^= bv; c ^= bc
            if v: basis.append((v, c)); basis.sort(reverse=True)
            else: ker.append(c)
        return ker
    KD = nullspace(sD)
    def comb(c, arr):
        v = 0
        for i in range(NT):
            if c >> i & 1: v ^= arr[i]
        return v
    star = next(c for c in KD + [a ^ b for a, b in itertools.combinations(KD, 2)] if comb(c, sO))
    vstar = comb(star, sS)
    # K_s: M in K_D with comb(M,sS) in {0,vstar}: nullspace of K_D basis under map c -> comb(c,sS) modulo vstar
    vv = [comb(c, sS) for c in KD]
    # find combos of KD basis whose image is 0 or vstar
    basis, Ks = [], []
    # include vstar as a pivot to allow image == vstar
    piv = [(vstar, None)] if vstar else []
    for j, v in enumerate(vv):
        c = 1 << j
        for bv, bc in sorted(piv + basis, key=lambda x: -x[0]):
            if v ^ bv < v:
                v ^= bv
                if bc is not None: c ^= bc
        if v: basis.append((v, c))
        else: Ks.append(c)
    def expand(cc): 
        m = 0
        for j in range(len(KD)):
            if cc >> j & 1: m ^= KD[j]
        return m
    KS = [expand(c) for c in Ks]
    def prod(m):
        idx = sorted([i for i in range(NT) if m >> i & 1], key=lambda i: marks[i][0], reverse=True)
        r = stim.PauliString(N)
        for i in idx: r = r * P[i]
        return r
    Pstar = prod(star)
    def flip(m): return comb(m, sO) & 1
    def lam(R, Nn):
        Q = prod(R ^ Nn)
        Q = (Pstar if flip(Nn) else stim.PauliString(N)) * prod(R) * Q   # P_*^f P_R P_{R+N}
        ph = Q.sign; Qh = Q * (1 / ph)
        e = sim.peek_observable_expectation(Qh)
        return e * ph
    rnd = random.Random(seed)
    out = {"T": NT, "rank_detectors": NT - len(KD), "dim_KD": len(KD), "dim_Ks": len(KS), "classes": 2 ** (len(KD) - len(KS)), "flip_in_Ks": any(flip(k) for k in KS), "tests": 0, "failures": 0, "examples": []}
    reps = [0] + [expand(rnd.getrandbits(len(KD))) for _ in range(ncos - 1)]
    for R in reps:
        tests = list(KS) + [a ^ b for a, b in itertools.combinations(KS, 2)]
        for Nn in tests:
            l = lam(R, Nn); out["tests"] += 1
            if abs(l - 1) > 1e-9:
                out["failures"] += 1
                if len(out["examples"]) < 5: out["examples"].append([bin(R), bin(Nn), str(l)])
    out["sign_property_holds"] = out["failures"] == 0
    # weight statistics of K_s for the floor
    print(json.dumps(out, indent=1)); return out
if __name__ == "__main__":
    r = run(sys.argv[1]); 
    if len(sys.argv) > 2: json.dump(r, open(sys.argv[2], "w"), indent=1)
