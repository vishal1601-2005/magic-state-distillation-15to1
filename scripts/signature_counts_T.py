"""T-gate error only: insertion counts from Clifford detector signatures, any distance (no state vector).
A set J of Z insertions after T-type gates is a candidate undetected logical error when the detector signatures of its members XOR to zero and the observable flips.
With one ordinary fault f: sig(J) ^ sig(f) = observable flip only. This is a necessary condition; at d = 3 it is exact (35 failing triples; 105 = 15 fault signatures x 7 pairs,
matching the exact simulation, see scripts/floor_triples_T.py and t_geometry.py). At larger distance the counts are candidates, hence upper bounds on the number of failing sets.
Usage: python scripts/signature_counts_T.py <circuit.stim> [out.json]   (CZ-gateset circuit)"""
import sys, json, itertools, collections, stim
def build(path, mark):
    new = stim.Circuit(); j = 0
    for inst in stim.Circuit.from_file(path).flattened().without_noise():
        n = inst.name
        if n in ("C_XYZ", "C_ZYX", "SQRT_X_DAG"):
            for t in inst.targets_copy():
                q = t.value; seq = {"C_XYZ": ["S_DAG", "M", "H"], "C_ZYX": ["H", "S", "M"], "SQRT_X_DAG": ["H", "S_DAG", "M", "H"]}[n]
                for s in seq:
                    if s == "M":
                        if j == mark: new.append("Z_ERROR", [q], 0.5)
                    else: new.append(s, [q])
                j += 1
        else: new.append(inst)
    return new, j
def sig(circ, nd):
    v = 0
    for e in circ.detector_error_model(allow_gauge_detectors=True, approximate_disjoint_errors=True).flattened():
        if e.type == "error" and e.args_copy()[0] > 0:
            for t in e.targets_copy():
                v ^= (1 << t.val) if t.is_relative_detector_id() else (1 << nd)
    return v
def analyse(path, wmax_floor=6, kmax_first=4):
    nd = stim.Circuit.from_file(path).flattened().num_detectors; OBS = 1 << nd
    _, NT = build(path, -1); T = [sig(build(path, k)[0], nd) for k in range(NT)]
    F = set()
    for e in stim.Circuit.from_file(path).flattened().detector_error_model(allow_gauge_detectors=True, approximate_disjoint_errors=True).flattened():
        if e.type == "error":
            v = 0
            for t in e.targets_copy(): v ^= (1 << t.val) if t.is_relative_detector_id() else (1 << nd)
            if v: F.add(v)
    def table(k):
        d = collections.defaultdict(list)
        for sub in itertools.combinations(range(NT), k):
            v = 0
            for i in sub: v ^= T[i]
            d[v].append(sub)
        return d
    out = {"T_positions": NT, "rank_of_T_signatures_with_observable_bit": None, "floor": None, "first_order": None}
    basis = []
    for v in T:
        for b in basis: v = min(v, v ^ b)
        if v: basis.append(v)
    out["rank_of_T_signatures_with_observable_bit"] = len(basis)
    for w in range(1, wmax_floor + 1):
        h = w // 2; L = table(h); found = set()
        for sub in itertools.combinations(range(NT), w - h):
            v = 0
            for i in sub: v ^= T[i]
            for s2 in L.get(v ^ OBS, []):
                if not set(sub) & set(s2): found.add(tuple(sorted(set(sub) | set(s2))))
        if found: out["floor"] = {"w0": w, "minimal_sets": len(found)}; break
    for k in range(0, kmax_first + 1):
        tab = table(k); n = 0; sigs = set()
        for f in F:
            c = len(tab.get(f ^ OBS, []))
            if c: n += c; sigs.add(f)
        if n: out["first_order"] = {"k": k, "set_fault_pairs": n, "distinct_fault_signatures": len(sigs)}; break
    return out
if __name__ == "__main__":
    r = analyse(sys.argv[1]); print(json.dumps(r))
    if len(sys.argv) > 2: json.dump(r, open(sys.argv[2], "w"), indent=1)
