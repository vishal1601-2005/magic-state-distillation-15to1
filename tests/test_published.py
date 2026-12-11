import json, os
from magic15.published import Sim
P = "testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim"

def test_noiseless_T_circuit_accepts_perfectly():
    acc, inf = Sim(P).run({})
    assert abs(acc - 1) < 1e-9 and abs(inf) < 1e-9

def test_exact_c2_matches_published_32_over_75():
    # produced by scripts/reproduce_published_d3.py (exact, ~26 min on 2 cores)
    d = json.load(open("scripts/published_d3_c2.json"))
    assert abs(d["c2"] - 32 / 75) < 1e-9
