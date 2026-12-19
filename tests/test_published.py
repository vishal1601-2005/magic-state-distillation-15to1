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


def test_theta_scan_power_laws():
    import math
    d = json.load(open("scripts/published_zz_scan.json")); f = json.load(open("scripts/published_zz_full.json"))
    a = [d["0.0100pi"]["A"], d["0.0150pi"]["A"], f["coh_A_all"]]; b = [d["0.0100pi"]["floor"], d["0.0150pi"]["floor"], f["coh_floor"][1]]
    assert 3.7 < math.log(a[2] / a[0]) / math.log(2) < 4.1       # A ~ theta^4
    assert 7.7 < math.log(b[2] / b[0]) / math.log(2) < 8.3       # floor ~ theta^8


def test_twirl_first_order_term_is_nonzero_and_smaller_than_exact():
    z = json.load(open("scripts/published_twirl_pqq.json")); full = json.load(open("scripts/published_zz_full.json"))
    assert abs(z["c_pqq"] - 38.6166667) < 1e-3 and z["excluded_max_contribution"] == 0.0
    assert 2.0 < full["coh_A_all"] / z["A_twirl_0.020pi"] < 2.6
    zt = json.load(open("scripts/published_twirl_pqq_T.json"))
    assert abs(zt["c_pqq_T"] - 161.9333333) < 1e-3 and all(6 < zt[k]["ratio"] < 10 for k in ("delta_0.02", "delta_0.05", "delta_0.1"))


def test_insertion_distance_d3_predicts_theta8_floor():
    import sys; sys.path.insert(0, "scripts")
    from insertion_distance import build
    c = build("testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim")
    e = c.search_for_undetectable_logical_errors(dont_explore_detection_event_sets_with_size_above=12, dont_explore_edges_with_degree_above=12, dont_explore_edges_increasing_symptom_degree=True, canonicalize_circuit_errors=True)
    assert len(e) == 4                                           # 2*4 = the measured theta^8 floor exponent


def test_one_fault_insertion_distance():
    import sys, io, contextlib; sys.path.insert(0, "scripts")
    import one_fault_distance as o
    def w1(p):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf): o.main(p)
        return buf.getvalue().strip().splitlines()[-1].strip()
    assert w1("testdata/gidney_d3_unitary_inject_cultivate_p0.001_Yproxy.stim").startswith("w1 = 2")      # A ~ theta^4, as measured exactly
    assert w1("testdata/cz/gidney_cz_d5_si1000_p0.001_Yproxy.stim").startswith("w1 = > 3")                # d=5: A ~ theta^8 or smaller


def test_cz_gateset_circuit_noiseless_and_filter():
    from magic15.published import PairFilter, stim_outcome
    P2 = "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"
    for tg in (False, True):
        acc, inf = Sim(P2, t_gates=tg).run({})
        assert abs(acc - 1) < 1e-9 and abs(inf) < 1e-9
    s = Sim(P2, t_gates=False); f = PairFilter(Sim(P2))
    assert len(f.tpos) == 15 and len(f.basis) == 4
    for op, code, w in f.faults[::40]:                             # spot check against Stim on the S proxy
        acc, inf = s.run({op: code}); a, l = stim_outcome(s, {op: code})
        assert (acc > 0.5) == a and (not a or (inf > 0.5) == l)


def test_interference_decomposition_matches_exact_and_twirl_terms():
    rows = [json.loads(l) for l in open("results/interference_T.jsonl")]
    A = sum(r["w"] * r["coh"] for r in rows); B = sum(r["w"] * r["twirl"] for r in rows)
    assert abs(B - json.load(open("scripts/published_twirl_pqq_T.json"))["c_pqq_T"] / 16) < 1e-9      # reproduces the independently computed twirl p*q^2 term
    assert abs(A / B - 7.0) < 1e-9                                                                    # exact interference factor 7
    assert all(abs(r["coh"] / r["twirl"] - 7.0) < 1e-9 for r in rows if r["twirl"] > 1e-20)           # for every contributing fault
    ex = json.load(open("scripts/published_coherent.json"))["same_sign_0.02"]["c1"] / 0.02 ** 4
    assert abs(A - ex) / A < 0.03                                                                     # amplitude model vs the exact delta=0.02 run (higher orders ~1%)
    z = [json.loads(l) for l in open("results/interference_ZX.jsonl")]
    Az = sum(r["w"] * r["coh"] for r in z); Bz = sum(r["w"] * r["twirl"] for r in z)
    assert abs(Bz - json.load(open("scripts/published_twirl_pqq.json"))["c_pqq"] / 16) < 1e-9
    assert 2.3 < Az / Bz < 2.5


def test_cz_circuit_exact_results_stored():
    import math
    c2 = json.load(open("results/cz_t/c2.json")); pq = json.load(open("results/cz_t/pqq.json")); A = json.load(open("results/cz_t/A_0.020pi.json"))
    fl = json.load(open("results/cz_t/floor_0.020pi.json"))
    assert c2["done"] == 473445 and abs(c2["total"] - 506 / 225) < 1e-8
    assert pq["done"] == 69630 and abs(pq["total"] - 68.45) < 1e-6
    assert A["done"] == 3581 and 1.2e-4 < A["total"] < 1.3e-4
    assert abs(fl["floor"] - json.load(open("scripts/published_zz_full.json"))["coh_floor"][1]) / fl["floor"] < 1e-4     # same ideal unitary as the CX circuit
    q = math.sin(0.02 * math.pi / 2) ** 2
    assert 1.8 < A["total"] / (q * q * pq["total"]) < 2.0


def test_t_gate_floor_is_35_triples_in_phase():
    import sys; sys.path.insert(0, "scripts")
    import floor_triples_T as m
    n, coh, inc = m.run()
    assert n == 35 and abs(coh - 1225 / 64) < 1e-9 and abs(inc - 35 / 64) < 1e-9


def test_t_signatures_are_gf2_4_and_give_35_and_7():
    import sys; sys.path.insert(0, "scripts")
    import t_geometry as g
    r = g.run()
    assert r["distinct"] == 15 and r["rank"] == 4 and r["covers"] and r["triples"] == 35
    assert r["pairs"] == {(False, 0): 489, (True, 7): 107}


def test_si1000_weights_scale_with_circuit_probabilities():
    from magic15.published import Sim, PairFilter
    P = "testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim"
    ws = {round(f[2], 5) for f in PairFilter(Sim(P, p0=0.001)).faults}
    assert ws == {0.03333, 0.06667, 0.66667, 0.33333, 2.0, 5.0}
    assert {round(f[2], 5) for f in PairFilter(Sim(P)).faults} == {0.33333, 0.06667, 1.0}


def test_mixed_floor_leading_order_matches_exact_grid_at_small_angles():
    import json
    pred = json.load(open("results/mixed_floor.json"))["predicted_floor"]
    grid = {(g["delta"], g["theta_over_pi"]): g["floor"] for g in json.load(open("results/mixed_floor_grid.json"))}
    assert abs(pred["0.005_0.0025"] / grid[(0.005, 0.0025)] - 1) < 0.01
    assert abs(pred["0.01_0.01"] / grid[(0.01, 0.01)] - 1) < 0.02


def test_first_order_classes_reproduce_exact_combined_coefficient():
    import json, sys, numpy as np; sys.path.insert(0, "."); 
    from scripts.first_order_classes import total, predict
    W = total()
    assert abs(W[0, 2] - 147 / 16) < 1e-9 and abs(W[0, 1]) < 1e-12 and abs(W[1, 2]) < 1e-12
    exact = json.load(open("results/cz_comb/A_both_small.json"))["total"]
    assert abs(predict(0.01, 0.01 * np.pi, W) / exact - 1) < 0.02


def test_signature_counts_T_distance3_matches_exact_and_distance5_stored():
    import sys, json; sys.path.insert(0, "scripts")
    import signature_counts_T as m
    r = m.analyse("testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim")
    assert r["floor"] == {"w0": 3, "minimal_sets": 35}
    assert r["first_order"] == {"k": 2, "set_fault_pairs": 105, "distinct_fault_signatures": 15}   # 15 signatures x 7 pairs
    d5 = json.load(open("results/signature_counts_T_d5.json"))
    assert d5["T_positions"] == 53 and d5["floor"] == {"w0": 5, "minimal_sets": 1241} and d5["first_order"]["k"] == 4

def test_kernel_phases_d3_all_plus_one_and_hamming_weights():
    d = json.load(open("results/kernel_phase_d3.json"))
    assert d["kernel_size"] == 2048 and d["all_phases_plus_one_and_flip_equals_weight_parity"]
    assert d["weight_distribution"]["3"] == 35 and d["weight_distribution"]["4"] == 105     # [15,11] Hamming code

def test_closed_form_floor_matches_exact_and_code_duality():
    import numpy as np, sys
    sys.path.insert(0, "scripts")
    import floor_macwilliams as fm
    tab = fm.tables("testdata/cz/gidney_cz_d3_si1000_p0.001_Yproxy.stim")
    assert tab[1] == 4                                                   # simplex dual, 2^4 words
    exact = {0.02: 1.224e-9, 0.05: 2.976e-7, 0.1: 1.876e-5}              # exact simulation
    for d, e in exact.items():
        eps = 1 - (np.cos(7.5 * d) + 15 * np.cos(d / 2)) ** 2 / (226 + 30 * np.cos(8 * d))
        assert abs(eps / e - 1) < 2e-3 and abs(fm.eps_exact(tab, d)[0] / eps - 1) < 1e-6
    d = 1e-2; c = np.cos(d)
    tw = (1 + 15 * c ** 8 - c ** 15 - 15 * c ** 7) / (2 * (1 + 15 * c ** 8))
    assert abs(fm.eps_twirl(tab, 0.1) / ((1 + 15 * np.cos(.1) ** 8 - np.cos(.1) ** 15 - 15 * np.cos(.1) ** 7) / (2 * (1 + 15 * np.cos(.1) ** 8))) - 1) < 1e-6
    assert abs(tw / (35 / 64 * d ** 6) - 1) < 0.02
    assert abs(fm.eps_exact(tab, d)[0] / (1225 / 64 * d ** 6) - 1) < 0.02

def test_design_rule_tolerances():
    import sys; sys.path.insert(0, "."); import scripts.design_rule as dr
    o = json.load(open("results/design_rule.json"))["0.1_0.001"]
    assert abs(o["delta_only"] - 0.0294) < 5e-4 and abs(o["theta_only_over_pi"] - 0.0192) < 5e-4
    assert 2.5 < o["exact_over_target_at_half_budget_pair"] < 3.1
    assert o["floor_exact_at_half_budget_pair"] / o["floor_additive_at_half_budget_pair"] > 10
    assert abs(dr.F(0.02, 0.02 * 3.141592653589793) / 8.060e-8 - 1) < 1e-3

def test_reed_muller_family_formula_matches_statevector_and_cultivation():
    import sys; sys.path.insert(0, "scripts"); import numpy as np, rm_family as rm
    rng = np.random.default_rng(7)
    for m in (3, 4):
        for d in (0.02, 0.1):
            e, _ = rm.statevector_eps(m, d)
            assert abs(rm.eps_formula(m, d)[0] / e - 1) < 1e-5 and abs(rm.eps_uniform(m, d) / e - 1) < 1e-5
        dd = rng.normal(0.03, 0.03, (1 << m) - 1)
        assert abs(rm.eps_formula(m, dd)[0] / rm.statevector_eps(m, dd)[0] - 1) < 1e-5
    assert abs(rm.statevector_eps(4, 0.02)[0] / 1.224067e-9 - 1) < 1e-6         # equals the d=3 cultivation floor
    assert [rm.n_lines(m) for m in (3, 4, 5)] == [7, 35, 155] and [len(rm.lines(m)) for m in (3, 4, 5)] == [7, 35, 155]
    assert abs(rm.eps_twirl(4, 0.1) / 5.496341e-7 - 1) < 1e-5                    # twirl value of the cultivation analysis
    for m in (3, 4, 5):
        d = 0.01; N = rm.n_lines(m); assert abs(rm.eps_uniform(m, d) / (N * d ** 3 / 8) ** 2 - 1) < 0.01

def test_systematic_versus_random_amplification():
    import sys; sys.path.insert(0, "scripts"); import numpy as np, rm_family as rm
    assert rm.amplification(4, 0.0) == 1 and rm.amplification(4, 1.0) == 35 and abs(rm.amplification(4, 0.5) - 7.5) < 1e-12
    rng = np.random.default_rng(3); x = 0.5; mu = np.sqrt(x) * 0.01; sg = np.sqrt(1 - x) * 0.01; c = t = 0.0
    for _ in range(3000):
        d = mu + rng.normal(0, sg, 15); c += rm.e3(4, d) ** 2; t += sum((d[a-1] * d[b-1] * d[k-1]) ** 2 for a, b, k in rm.lines(4))
    assert abs(c / t / 7.5 - 1) < 0.08


def test_twirl_floor_two_qubit_is_four_insertion_term():
    import json, numpy as np
    for c in ("cx", "cz"):
        r = json.load(open(f"results/twirl_floor_{c}.json"))
        assert r["candidate_quads"] == 2688 and r["failing_quads"] == 108
        assert abs(r["twirl_coeff_q4"] - 32.5) < 1e-6
        assert 9.2 < r["ratio_exact_over_twirl_at_0.02pi"] < 9.3
    q = np.sin(0.02 * np.pi / 2) ** 2
    assert abs(32.5 * q ** 4 * (1 - q) ** 77 - 2.854e-11) < 2e-14


def test_total_ratio_reaches_six_near_6e7():
    import json
    r = json.load(open("results/ratio_vs_p.json"))
    for c in r["cases"].values():
        assert 5.5e-7 < c["p_ratio_6"] < 7e-7 and 9.1 < c["asymptote"] < 9.3
    assert abs(r["cases"]["CX uniform"]["ratio"]["0.0005"] - 1.19) < 0.01


def test_coherent_zz_path_matches_stim_sqrt_zz():
    """theta = pi/2: exp(-i theta/2 ZZ) = SQRT_ZZ, so Stim samples the coherent circuit exactly (S proxy)."""
    import numpy as np
    from scripts import stim_clifford_check as sc
    for k, tol in ((8, 0.02), (30, 0.01)):
        mask = set(sc.cx[:k]); sc.S.zzmask = mask
        sa, se = sc.S.run({}); ta, te = sc.stim_stats(sc.build(mask), 100000)
        assert abs(sa - ta) < tol * 0.5 + 3 * np.sqrt(sa / 100000) and abs(se - te) < 1e-3


def test_sproxy_has_no_failing_single_or_pair_fault():
    import json
    r = json.load(open("results/sproxy_fault_distance.json"))
    assert r["undetected_flip_single"] == 0 and r["undetected_flip_pairs"] == 0 and r["n_faults"] == 2444


def test_hou_ravi_sproxy_ratio():
    import json
    r = json.load(open("results/hou_ravi_ratio.json"))["rows"]
    assert 3.8 < r["0.0005"]["ratio_kept"] < 4.4 and 6.5 < r["0.0002"]["ratio_kept"] < 7.6
    assert r["0.0005"]["ratio_kept"] > r["0.001"]["ratio_kept"] > r["0.002"]["ratio_kept"]


def test_perfault_direct_checks():
    import json
    t = json.load(open("results/perfault_direct_check_T.json"))["summary"]; z = json.load(open("results/perfault_direct_check_ZX.json"))["summary"]
    assert t["n_coh_nonzero"] == 107 and t["max_abs_rel"] < 2e-3
    assert abs(z["sum_direct"] / z["sum_coh"] - 1) < 0.01 and abs(z["sum_direct"] / z["sum_twirl"] - 2.42) < 0.02


def test_operator_confound_results():
    import json
    r = {k: json.load(open(f"results/confound_{k}.json")) for k in ("S_ZZ", "T_ZZ", "S_ZX")}
    assert abs(r["S_ZZ"]["A_exact_over_th4"] - r["T_ZZ"]["A_exact_over_th4"]) < 1e-3 * r["S_ZZ"]["A_exact_over_th4"]
    assert abs(r["S_ZZ"]["ratio"] - 13.25) < 0.1 and abs(r["S_ZX"]["ratio"] - 3.57) < 0.05


def test_realT_vs_sproxy_zz():
    import json
    c = json.load(open("results/check_T_vs_S.json")); assert c["max_abs_diff_direct"] < 1e-6 and c["max_abs_diff_twirl"] < 1e-20 and c["only_T_contribution"] == 0.0
    p = json.load(open("results/check_T_pairs.json"))["summary"]; assert abs(p["sum_eT"] / p["sum_eS"] - 1) < 0.02
    r = json.load(open("results/realT_zz_total.json"))["0.0005"]; assert 2.5 < r["real_T"] < 3.0


def test_failing_sets_are_ZL():
    import json
    c = json.load(open("results/classify_logical_action.json")); assert set(c["counts"]) <= {"none", "Z_L"} and c["counts"]["Z_L"] == 481
