"""w1: smallest number k of coherent-error insertions (Z_c X_t after CX, or Z_a Z_b after CZ) that together with ONE depolarising/measurement fault of the S-proxy circuit form an undetected
logical error. Predicts the first-order-in-p exponent of the coherent error: A ~ theta^(2*w1). Exhaustive for k <= 3 using detector-error-model mechanisms and meet-in-the-middle
(depolarising mechanisms are taken from Stim's detector error model with insertions removed; insertions from a model containing only them). Reports the first k at which a failing set exists, up to --kmax."""
import sys, itertools, time, collections, stim
sys.path.insert(0, "scripts")
from insertion_distance import build

def mechs(dem):
    out = []
    for ins in dem.flattened():
        if ins.type != "error": continue
        d = 0; o = 0
        for t in ins.targets_copy():
            if t.is_relative_detector_id(): d ^= 1 << t.val
            elif t.is_logical_observable_id(): o ^= 1
        out.append((d, o))
    return out

def main(path, kmax=3):
    gate = "CZ" if "cz" in path.split("/")[-1] else "CX"
    c = stim.Circuit(open(path).read()); noise_only = stim.Circuit()
    for ins in c.flattened(): noise_only.append(ins)
    F = set(mechs(noise_only.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True, ignore_decomposition_failures=True, allow_gauge_detectors=True)))
    ic = build(path, gate); I = mechs(ic.detector_error_model(decompose_errors=False, ignore_decomposition_failures=True, allow_gauge_detectors=True))
    print(path.split("/")[-1], f"depolarising mechanisms {len(F)}, insertion mechanisms {len(I)}")
    t = time.time(); pairs = collections.Counter(); singles = set(I)
    for (d1, o1), (d2, o2) in itertools.combinations(I, 2): pairs[(d1 ^ d2, o1 ^ o2)] += 1
    first = None
    for f in F:
        if (f[0], f[1] ^ 1) in {(0, 0)} and first is None: pass
    for k, lookup in ((1, set(I)), (2, set(pairs))):
        hit = sum(1 for f in F if (f[0], f[1] ^ 1) in lookup)
        print(f"  one fault + {k} insertion(s): {hit} failing fault mechanisms"); 
        if hit and first is None: first = k
    if first is None and kmax >= 3:
        hit = 0
        for f in F:
            for a in I:
                if (f[0] ^ a[0], f[1] ^ a[1] ^ 1) in pairs: hit += 1; break
            if hit: break
        print("  one fault + 3 insertions: failing set exists" if hit else "  one fault + 3 insertions: none"); first = 3 if hit else None
    print("  w1 =", first if first else f"> {kmax}", f"({time.time()-t:.0f}s)")
if __name__ == "__main__":
    for p in sys.argv[1:]: main(p)
