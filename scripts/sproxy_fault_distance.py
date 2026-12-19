"""Fault distance of the S-proxy circuit (Stim detectors + Y-readout observable), by exact enumeration of fault pairs.
Counts single faults and pairs (different locations) that are undetected and flip the observable: the S-proxy circuit has c2 = 0 (Pauli failures start at p^3),
so the real-T value c2 = 32/75 comes from the T gates.  Writes results/sproxy_fault_distance.json."""
import json, numpy as np
from scripts.twirl_exact_wht import vectors
S, zz, fl = vectors("cx")
loc = np.array([f[0] for f in fl]); v = np.array([f[3] for f in fl], dtype=np.int64); M = (1 << 20) - 1; O = 1 << 20
singles = int((((v & M) == 0) & ((v & O) != 0)).sum()); pairs = 0
for a in range(len(fl)):
    x = v[a] ^ v[a + 1:]; pairs += int((((x & M) == 0) & ((x & O) != 0) & (loc[a + 1:] != loc[a])).sum())
out = dict(n_faults=len(fl), undetected_flip_single=singles, undetected_flip_pairs=pairs, undetected_single=int(((v & M) == 0).sum()))
json.dump(out, open("results/sproxy_fault_distance.json", "w"), indent=1); print(out)
