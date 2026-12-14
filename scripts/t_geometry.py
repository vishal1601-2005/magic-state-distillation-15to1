"""Combinatorial origin of the factors 35 and 7. The detector signatures of Z at the 15 T gates are the 15 nonzero vectors of GF(2)^4.
Zero-sum triples (lines of PG(3,2)): 35. For a fault whose signature s is a nonzero element of the span, the Z-insertion pairs {a, b} with sig_a ^ sig_b = s number 7. 489 faults have signature 0 and 107 have nonzero signature in the span."""
import collections
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
def run():
    F = PairFilter(Sim(P)); z = F.zsig; span = {0}
    for b in F.basis: span |= {s ^ b for s in span}
    pairs = collections.Counter()
    for s in F.sig:
        if s in span: pairs[(s != 0, sum(z[i] ^ z[j] == s for i in range(15) for j in range(i + 1, 15)))] += 1
    trip = sum(z[i] ^ z[j] ^ z[k] == 0 for i in range(15) for j in range(i + 1, 15) for k in range(j + 1, 15))
    return dict(distinct=len(set(z)), rank=len(F.basis), covers=set(z) == span - {0}, triples=trip, pairs=dict(pairs))
if __name__ == "__main__": print(run())
