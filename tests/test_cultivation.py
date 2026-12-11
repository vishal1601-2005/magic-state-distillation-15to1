import numpy as np
from magic15.cultivation import Sim, build, first_order, locations, infidelity

def test_noiseless_pipeline_accepts_and_reproduces_the_ideal_state():
    rng = np.random.default_rng(0); sim = Sim(build())
    a, b = sim.ideal(rng), sim.ideal(rng)            # random cat outcomes must not change the data state
    assert abs(abs(np.vdot(a, b)) - 1) < 1e-9

def test_engine_reproduces_stim_first_order_without_check():
    rng = np.random.default_rng(1); sim = Sim(build(with_check=False, second_round=False)); ideal = sim.ideal(rng)
    c1, _, _ = first_order(sim, ideal, rng, reps=1)
    assert np.isclose(c1, 14 / 15, atol=1e-6)         # 0.9333 from the Stim detector-error-model enumeration in test_injection
    c1p2, _, _ = first_order(sim, ideal, rng, reps=1, kinds=("F2",))
    assert np.isclose(c1p2, 4 / 15, atol=1e-6)

def test_check_removes_all_first_order_errors():
    rng = np.random.default_rng(2); sim = Sim(build()); ideal = sim.ideal(rng)
    c1, R1, n = first_order(sim, ideal, rng, reps=2)
    assert c1 < 1e-9 and n == sum(nc for _, nc, _ in locations(sim.ops)) and R1 > 100

def test_decomposed_gate_matches_primitive_and_two_checks_keep_first_order_zero():
    rng = np.random.default_rng(5)
    a, b = Sim(build()).ideal(rng), Sim(build(decompose=True, n_checks=2)).ideal(rng)
    assert abs(abs(np.vdot(a, b)) - 1) < 1e-9                      # T, CNOT, T^dag really is the controlled-h
    sim = Sim(build(decompose=True, n_checks=2)); ideal = sim.ideal(rng)
    assert first_order(sim, ideal, rng, reps=1)[0] < 1e-9         # regression: per-check parity (a shared parity let two flips cancel)

def test_coherent_miscalibration_of_check_gates_scales_as_delta_to_the_sixth():
    rng = np.random.default_rng(6); ideal = Sim(build(decompose=True)).ideal(rng)
    def infid(d, shots=150):
        sim = Sim(build(decompose=True), t_err=(d, -d)); tot = n = 0
        for _ in range(shots):
            ok, v = sim.run({}, rng, ideal, abort=False)
            if ok: n += 1; tot += infidelity(v, ideal)
        return tot / n
    a, b = infid(0.03), infid(0.1)
    assert 700 < b / a < 2200                  # (0.1/0.03)^6 = 1372; a delta^4 law would give 123
    assert Sim(build(decompose=True), t_err=(0.0, 0.0)).ideal(rng) is not None

def test_twirled_stand_in_has_no_first_order_or_pure_twirl_second_order_terms():
    import itertools
    rng = np.random.default_rng(7); sim = Sim(build(decompose=True, n_checks=2, twirl=True)); ideal = sim.ideal(rng)
    fz = [i for i, o in enumerate(sim.ops) if o[0] == "FZ"]
    assert len(fz) == 28
    assert all(not (lambda ok_v: ok_v[0] and infidelity(ok_v[1], ideal) > 1e-9)(sim.run({i: 1}, rng, ideal)) for i in fz)
    assert all(not (lambda ok_v: ok_v[0] and infidelity(ok_v[1], ideal) > 1e-9)(sim.run({i: 1, j: 1}, rng, ideal)) for i, j in itertools.combinations(fz, 2))
