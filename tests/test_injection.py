import numpy as np
from magic15.injection import (build_ops, to_stim, exact_leading, sample, statevector_check, OPTIMISED, encoder_choices)

def test_all_encoders_are_valid_and_noiseless_circuit_is_deterministic():
    for enc in encoder_choices():
        for b in "XY":
            to_stim(build_ops(0, 0, 0, 0, enc=enc), b).compile_detector_sampler()   # raises if a detector/observable is random

def test_noiseless_injection_is_perfect():
    acc, inf, _ = sample(build_ops(0, 0, 0, 0), 20000, seed=0)
    assert acc == 1.0 and inf == 0.0

def test_first_order_coefficients_are_exact():
    assert np.isclose(exact_leading(p_inject=1)[0], 2 / 3, atol=1e-6)            # a fault on the injected qubit is always logical
    assert np.isclose(exact_leading(p2=1)[0], 2 / 3, atol=1e-6)                  # default encoder
    assert np.isclose(exact_leading(p2=1, **OPTIMISED)[0], 4 / 15, atol=1e-6)    # searched encoder
    assert exact_leading(pm=1)[0] == 0 and exact_leading(pr=1)[0] == 0 and exact_leading(p1=1)[0] == 0

def test_monte_carlo_matches_first_order_at_small_p():
    p = 1e-3
    for kw in ({}, OPTIMISED):
        c, _ = exact_leading(p1=1, p2=1, pm=1, pr=1, p_inject=1, **kw)
        acc, inf, se = sample(build_ops(p, p, p, p, **kw), 4_000_000, seed=1)
        assert abs(inf - c * p) < 5 * se + 0.05 * c * p              # second-order terms are O(p^2)

def test_stim_with_eigenstate_inputs_matches_state_vector_with_real_T():
    p = 0.02
    for kw in ({}, OPTIMISED):
        ops = build_ops(p, p, p, p, **kw)
        a, f, se = sample(ops, 400_000, seed=3)
        a2, f2, se2 = statevector_check(ops, 4000, seed=4)
        assert abs(f - f2) < 4.5 * np.hypot(se, se2)
        assert abs(a - a2) < 0.04
