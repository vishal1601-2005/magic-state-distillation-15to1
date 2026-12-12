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

def test_coherent_floor_scaling_and_twirl_gap():
    c = json.load(open("scripts/published_coherent.json")); t = json.load(open("scripts/published_twirl.json"))
    for k in ("same_sign_0.05", "exact_inverse_Tdag_0.05"):
        assert 17 < c[k]["floor"] / 0.05 ** 6 < 21          # delta^6 floor
        assert c[k]["c1"] > 1e-4                              # first-order term appears
    assert abs(t["cpq"]) < 1e-9                               # twirl has no p*q coupling
    assert c["same_sign_0.05"]["floor"] > 20 * t["floor_twirl"]["0.05"]["infid_per_accepted"]

def test_coherent_two_qubit_error_first_order_term_and_twirl_blindness():
    z = json.load(open("scripts/published_zz_full.json"))
    assert abs(z["twirl_cpq_all"]) < 1e-9 and abs(z["twirl_cqq"]) < 1e-9     # twirl has no p*q / q^2 term
    assert 7e-5 < z["coh_A_all"] < 1e-4                                       # exact coherent first-order coefficient
    assert 1e-10 < z["coh_floor"][1] < 1e-9
