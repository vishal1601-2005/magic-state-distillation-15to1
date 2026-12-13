"""Exact p = 0 floor of the T-gate rotation error at leading order. The accepted, logically wrong part of the final state is sum over triples of Z insertions (-i d/2)^3 psi(Z_a Z_b Z_c),
added within each measurement record. Prints the number of failing triples, the coherent coefficient (units d^6) and the Pauli-twirl coefficient: 1225/64 and 35/64."""
import itertools, numpy as np
from magic15.published import Sim, PairFilter
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"
def run():
    S = Sim(P); T = PairFilter(S).tpos; recs = {}; inc = 0.0; nfail = 0
    for sub in itertools.combinations(T, 3):
        S.zins = frozenset(sub); S.collect = []; S.run({}); f = False
        for rc, ps in S.collect:
            e = S.err_part(ps) * (-0.5j) ** 3; recs[rc] = recs.get(rc, 0) + e; n = float(np.vdot(e, e).real); inc += n; f |= n > 1e-20
        nfail += f
    return nfail, sum(float(np.vdot(v, v).real) for v in recs.values()), inc
if __name__ == "__main__":
    n, coh, inc = run(); print(f"failing triples {n}; coherent {coh} (1225/64 = {1225/64}); twirl {inc} (35/64 = {35/64}); ratio {coh/inc}")
