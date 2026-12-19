"""Second-order (p^2) coherent coefficient of the S-proxy circuit with ZZ over-rotation after every CX.
Candidate pairs: fault pairs at different locations for which a ZZ insertion t completes an undetected set that flips the observable (these are the sets that fail in the twirl).
Each pair is run directly at the full angle: (accepted mass, accepted-and-logical-error mass).  Output: JSON lines, resumable.
Usage: PYTHONPATH=. python scripts/s_proxy_pairs.py cx [theta_over_pi=0.02] [nproc=2]"""
import sys, os, json, time, numpy as np
from multiprocessing import Pool
from magic15.published import Sim, PairFilter
from scripts.twirl_exact_wht import vectors
which = sys.argv[1]; thp = float(sys.argv[2]) if len(sys.argv) > 2 else 0.02; npr = int(sys.argv[3]) if len(sys.argv) > 3 else 2
S, zz, fl = vectors(which); S.zzkind = "ZZ"; TH = thp * np.pi
def pairs():
    loc = np.array([f[0] for f in fl]); v = np.array([f[3] for f in fl], dtype=np.int64); M = (1 << 20) - 1; zs = sorted(set(zz)); out = []
    for a in range(len(fl)):
        x = v[a] ^ v[a + 1:]; ok = loc[a + 1:] != loc[a]; hit = np.zeros(len(x), bool)
        for tv in zs: hit |= ok & ((x & M) == (tv & M)) & ((((x >> 20) & 1) ^ ((tv >> 20) & 1)) == 1)
        out += [(a, a + 1 + int(j)) for j in np.nonzero(hit)[0]]
    return out
def run(ab):
    a, b = ab; S.zz = TH; fa, fb = fl[a], fl[b]; acc, e = S.run({fa[0]: fa[1], fb[0]: fb[1]}); return a, b, acc, e
if __name__ == "__main__":
    out = f"results/sproxy_pairs_{which}_{thp}.jsonl"; done = set()
    if os.path.exists(out):
        for l in open(out): r = json.loads(l); done.add((r["a"], r["b"]))
    P = pairs(); todo = [ab for ab in P if ab not in done]; print(len(P), len(todo), flush=True); t0 = time.time()
    with Pool(npr) as pool, open(out, "a") as fh:
        for n, (a, b, acc, e) in enumerate(pool.imap_unordered(run, todo, chunksize=4)):
            fh.write(json.dumps(dict(a=a, b=b, acc=acc, e=e)) + "\n"); fh.flush()
            if n % 200 == 0: print(n, len(todo), time.time() - t0, flush=True)
