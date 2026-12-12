"""Minimum number of Z_c X_t insertions (one possible after each CX; the twirl faults of the CZ-native coherent error) that form an undetected logical error in the
S-proxy (Clifford) version of Gidney's inject+cultivate circuit: w0. Predicts the p=0 floor exponent of the coherent error: floor ~ theta^(2*w0).
Uses Stim's exact search over the detector error model of the circuit with only these insertions (all other noise removed)."""
import sys, time, stim
def build(path, gate="CX"):
    c = stim.Circuit(open(path).read()); out = stim.Circuit()
    for ins in c.flattened():
        n = ins.name
        if n in ("DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Z_ERROR"): continue
        if n == "M" or n == "MX": out.append(n, ins.targets_copy(), 0)
        else: out.append(ins)
        if n == gate:
            t = ins.targets_copy()
            for i in range(0, len(t), 2):
                second = stim.target_x if gate == "CX" else stim.target_z        # CX: Z_c X_t (CZ-native over-rotation); CZ: Z_a Z_b
                out.append("CORRELATED_ERROR", [stim.target_z(t[i].value), second(t[i + 1].value)], 0.01)
    return out
if __name__ == "__main__":
    for p in sys.argv[1:]:
        c = build(p, "CZ" if "cz" in p.split("/")[-1] else "CX"); t = time.time()
        try: e = c.search_for_undetectable_logical_errors(dont_explore_detection_event_sets_with_size_above=12, dont_explore_edges_with_degree_above=12, dont_explore_edges_increasing_symptom_degree=True, canonicalize_circuit_errors=True)
        except Exception as ex: print(p, "no logical error found within limits:", str(ex)[:120]); continue
        print(p.split("/")[-1], "w0 =", len(e), f"({time.time()-t:.1f}s)")
