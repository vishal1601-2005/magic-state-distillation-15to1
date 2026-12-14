"""Exact real-T study of Gidney's CZ-gateset d=3 inject+cultivate circuit (noise model: every noise location of the circuit fails with the same probability p, weights as in published.py).
Stages, each resumable (same command continues after a crash; results in results/cz_t/*.json):
  c2      ideal second-order coefficient (no coherent error), exact over filtered fault pairs
  pqq     twirl first-order term: sum_f w_f sum_{a<b} inf(f, Z_aZ_b) over CZ-position pairs (twirl of the CZ-native coherent error)
  floor   coherent floor at p=0 for each theta
  A       coherent first-order coefficient for each theta: sum_f w_f inf_f(theta), all faults
Usage: PYTHONPATH=. python scripts/cz_t_study.py [stage ...]   (default: all stages, thetas 0.02pi then 0.01pi)"""
import sys, json, os, itertools, collections, numpy as np
from magic15.published import Sim, PairFilter, signature
from magic15.checkpoint import resumable_sum
P = "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"; SI = os.environ.get("NOISE") == "si1000"   # NOISE=si1000: weight each location by its probability in the circuit file / 0.001
OUT = "results/cz_t_si1000" if SI else "results/cz_t"; os.makedirs(OUT, exist_ok=True)
S = Sim(P, p0=0.001 if SI else None); PF = PairFilter(S); F = PF.faults; CZ = [i for i, o in enumerate(S.ops) if o[0] == "CZ"]
THETAS = [0.02 * np.pi]   # a second angle (0.01 pi) can be added; ~4.5 h each
TH = [0.0]
def pair_cands(): return [(a, b) for a in range(len(F)) for b in range(a + 1, len(F)) if PF.cls[a] == PF.cls[b] and F[a][0] != F[b][0]]
def triple_cands():
    xs = {t: signature(S, {}, None, {t}) for t in CZ}; by = collections.defaultdict(list)
    for k, c in enumerate(PF.cls): by[c].append(k)
    return [(k, a, b) for a, b in itertools.combinations(CZ, 2) for k in by.get(PF.reduce(xs[a] ^ xs[b]), [])]
PC = TC = None
def w_c2(i): a, b = PC[i]; S.zz = 0.0; S.zzins = frozenset(); return F[a][2] * F[b][2] * S.run({F[a][0]: F[a][1], F[b][0]: F[b][1]})[1]
def w_pqq(i): k, a, b = TC[i]; S.zz = 0.0; S.zzins = frozenset([a, b]); return F[k][2] * S.run({F[k][0]: F[k][1]})[1]
def w_A(i): S.zz = TH[0]; S.zzins = frozenset(); return F[i][2] * S.run({F[i][0]: F[i][1]})[1]
def main(stages):
    global PC, TC
    if "c2" in stages:
        PC = pair_cands(); tot, _ = resumable_sum(f"{OUT}/c2.json", len(PC), w_c2, chunk=2000, signature=f"c2:{len(PC)}")
    if "pqq" in stages:
        TC = triple_cands(); tot, _ = resumable_sum(f"{OUT}/pqq.json", len(TC), w_pqq, chunk=2000, signature=f"pqq:{len(TC)}")
    for th in THETAS:
        k = f"{th/np.pi:.3f}pi"; TH[0] = th
        if "floor" in stages and not os.path.exists(f"{OUT}/floor_{k}.json"):
            S.zz = th; S.zzins = frozenset(); acc, inf = S.run({}); json.dump({"theta": th, "acc": acc, "floor": inf}, open(f"{OUT}/floor_{k}.json", "w"))
        if "A" in stages: tot, _ = resumable_sum(f"{OUT}/A_{k}.json", len(F), w_A, chunk=60, signature=f"A:{th:.6f}:{len(F)}")
if __name__ == "__main__": main(set(sys.argv[1:]) or {"c2", "pqq", "floor", "A"})
