"""Combine the tagged amplitude sums: floor = a^T G a, a = (delta^3, delta theta^2, theta^4)/ norm factors; compare with the fitted G (results/floor_form.json) and with exact direct runs.
Each insertion contributes (-i/2): T3 and T1Z2 carry (1/2)^3, Z4 carries (1/2)^4 ; G_ij = sum_keys <A_i, A_j> with these factors included."""
import glob, pickle, json, numpy as np
def load(fam):
    fs = sorted(glob.glob(f"results/amp_cache/{fam}.pkl")) or sorted(glob.glob(f"results/amp_cache/{fam}_shard*.pkl"))
    tot = {}; done = 0
    for f in fs:
        st = pickle.load(open(f, "rb")); done += st["done"]
        for k, v in st["sums"].items(): tot[k] = tot.get(k, 0) + v
    return tot, done
A = {}; D = {}
for fam, fac in (("T3", 1 / 8), ("T1Z2", 1 / 8), ("Z4", 1 / 16)):
    A[fam], D[fam] = load(fam); A[fam] = {k: v * fac for k, v in A[fam].items()}
print("sets done", D)
fams = ["T3", "T1Z2", "Z4"]; keys = set().union(*[set(A[f]) for f in fams])
G = np.zeros((3, 3))
for k in keys:
    v = [A[f].get(k) for f in fams]
    for i in range(3):
        for j in range(3):
            if v[i] is not None and v[j] is not None: G[i, j] += float(np.vdot(v[i], v[j]).real)
# acceptance normalisation at p = 0: use conditional on accepted mass ~ 1 at these orders (acc factor handled below)
print("G (joint, leading order) =\n", G)
fit = np.array(json.load(open("results/floor_form.json"))["G"]); print("fitted G (conditional, CZ circuit) =\n", fit)
json.dump(dict(G=G.tolist(), sets=D, Z4_over_theta8=G[2, 2]), open("results/amp_floor_G.json", "w"), indent=1)
print("theta^8 coefficient (Z4 alone):", G[2, 2], " T^6 coefficient:", G[0, 0], " expected 1225/64 =", 1225 / 64)
