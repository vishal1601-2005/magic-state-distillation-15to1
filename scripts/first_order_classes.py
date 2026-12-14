"""First-order amplitude classes for T-gate error delta and two-qubit error theta acting together (CZ circuit, si1000 weights, real T).
For every single fault f (weight w_f) and the insertion classes (2 T, 0 ZZ) ~ delta^2, (1 T, 1 ZZ) ~ delta*theta, (0 T, 2 ZZ) ~ theta^2 (units (-i/2)^n),
the accepted error amplitudes are summed per measurement record: c20, c11, c02. Per fault the 3x3 real Gram matrix G_ij = sum_records Re<c_i, c_j> is stored, so that
A(delta, theta) = sum_f w_f (u^T G_f u), u = (delta^2, delta*theta, theta^2), to leading order. Results append to results/first_order_classes.jsonl (resumable: finished faults are skipped).
Usage: PYTHONPATH=. python scripts/first_order_classes.py"""
import sys, os, json, itertools, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter, signature
P = "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"; OUT = "results/first_order_classes.jsonl"
S = PF = F = T = CZ = ZS = XS = None
def init():
    global S, PF, F, T, CZ, ZS, XS
    S = Sim(P, p0=0.001); PF = PairFilter(S); F = PF.faults; T = PF.tpos; CZ = [i for i, o in enumerate(S.ops) if o[0] == "CZ"]
    ZS = dict(zip(T, PF.zsig)); XS = {c: signature(S, {}, None, {c}) for c in CZ}
def classes(i):
    f = {F[i][0]: F[i][1]}; sf = PF.sig[i]; red = PF.reduce; cand = {"20": [], "11": [], "02": []}
    for a, b in itertools.combinations(T, 2):
        if red(ZS[a] ^ ZS[b] ^ sf) == 0: cand["20"].append(((a, b), ()))
    for t in T:
        for c in CZ:
            if red(ZS[t] ^ XS[c] ^ sf) == 0: cand["11"].append(((t,), (c,)))
    for a, b in itertools.combinations(CZ, 2):
        if red(XS[a] ^ XS[b] ^ sf) == 0: cand["02"].append(((), (a, b)))
    C = {}
    for k, lst in cand.items():
        d = {}
        for zs, cs in lst:
            S.zins = frozenset(zs); S.zzins = frozenset(cs); S.collect = []; S.run(f)
            for rc, ps in S.collect: d[rc] = d.get(rc, 0) + S.err_part(ps) * (-0.5j) ** (len(zs) + len(cs))
        C[k] = d
    recs = set().union(*[set(v) for v in C.values()]); ks = ("20", "11", "02"); G = np.zeros((3, 3))
    for r in recs:
        v = [C[k].get(r) for k in ks]
        for a in range(3):
            for b in range(3):
                if v[a] is not None and v[b] is not None: G[a, b] += float(np.vdot(v[a], v[b]).real)
    return i, F[i][2], G.tolist(), {k: len(v) for k, v in cand.items()}
def main():
    done = set()
    if os.path.exists(OUT):
        for line in open(OUT):
            try: done.add(json.loads(line)["i"])
            except Exception: pass
    todo = [i for i in range(3581) if i not in done]; print(f"{len(done)} done, {len(todo)} to do", flush=True)
    with Pool(2, initializer=init) as pool, open(OUT, "a") as fh:
        for n, (i, w, G, nc) in enumerate(pool.imap(classes, todo, chunksize=4)):
            fh.write(json.dumps({"i": i, "w": w, "G": G, "n": nc}) + "\n"); fh.flush()
            if n % 100 == 0: print(f"{n + len(done)}/3581", flush=True)
def total():
    W = np.zeros((3, 3))
    for line in open(OUT):
        r = json.loads(line); W += r["w"] * np.array(r["G"])
    return W
def predict(d, t, W=None):
    W = total() if W is None else W; u = np.array([d ** 2, d * t, t ** 2]); return float(u @ W @ u)
if __name__ == "__main__": main()
