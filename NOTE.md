# Coherent rotation errors in magic-state cultivation: exact scaling and the limits of Pauli twirling at distance 3

*Working draft. Numbers marked **[pending]** are still being computed. Everything else is reproduced by the code and data in this repository (see "Reproducing").*

## Summary

We study the distance-3 "inject + cultivate" circuit of Gidney, Shutty and Jones (arXiv:2409.17595) with real T gates, not the S-gate proxy, under *coherent* errors: a small rotation error δ on every T/T† gate, and a small over-rotation θ of every two-qubit gate (CZ-native Z⊗Z or the equivalent Z⊗X on CX). Using an exact state-vector simulator with outcome branching and an exact filter that discards fault pairs that cannot contribute, we find:

1. The simulator reproduces the published leading coefficient: the logical error per accepted shot is 32/75·p² + …, matching Wan and Zapirain (arXiv:2609.18922), summed exactly over 205,842 candidate fault pairs.
2. For coherent errors the p = 0 floor scales as δ⁶ for T-gate rotation errors and θ⁸ for two-qubit over-rotations, and the first-order term in the depolarising rate p scales as δ⁴ and θ⁴ respectively. The ideal circuit has no first-order term (fault distance 2), so both are new first-order contributions created by coherence.
3. The exponents follow from the smallest failing Pauli-insertion sets: a rotation exp(−iθ/2·P) = cos(θ/2) − i sin(θ/2)·P contributes a Pauli insertion with amplitude ∝ θ, and a failing set of size k gives probability ∝ θ^(2k). The relevant sizes (floor: 3 insertions for T, 4 for two-qubit; first order: 2 insertions plus one fault, for both) can be found with Stim's search.
4. A Pauli-twirled model of the same errors gets the exponents right but the constants wrong. At first order the exact coefficient exceeds the twirl's by a factor that is **exactly 7** for T-gate errors (for each of the 107 contributing faults) and **2.4 on average, with large per-fault spread** (0 to 7.7) for two-qubit errors. The factor is quantified by an amplitude-level decomposition: exact errors add amplitudes of failing insertion configurations within a measurement record before squaring, the twirl adds probabilities. For the T-gate floor the twirl is 35× too low at leading order (1225/64 vs 35/64 in units of δ⁶).
5. Practical consequence for this circuit: at p = 1e-3 the two-qubit coherent term stays below 10% of the ideal logical error only for θ ≲ 0.053 rad, and it exceeds the ideal p² term whenever p ≲ 13·θ⁴.

## What is and is not new

Related work: Hines et al. (arXiv:2603.18457) show that coherent errors can raise cultivation logical error rates well above stochastic estimates using the S proxy; QuasiStim (arXiv:2610.15975) simulates coherent ZZ errors on the cultivation circuit and reports twirl gaps up to about 6×; Wan and Zapirain (arXiv:2609.18922), Clifft (arXiv:2604.27058) and others give exact or high-throughput simulation of the real-T circuit under Pauli noise; Chan et al. (arXiv:2609.17706) explain the T versus S fault-distance difference. We did not find, in the papers we read, (i) rotation errors on the non-Clifford gates themselves, (ii) exact scaling exponents and prefactors derived from Pauli-insertion sets, or (iii) the exact interference factors above. That is a statement about what we read, not a proof of absence. Our two-qubit twirl gap at p = 5e-4 is 1.2×, smaller than QuasiStim's reported 6×; the difference is unexplained (error placement, noise model and circuit stages all differ).

## Method

*Exact simulator* (`magic15/published.py`). State-vector simulation of the 15 qubits with every measurement outcome branched exactly, detector-based pruning, and the logical infidelity read from the state at a noiseless final readout. S gates of the published Stim circuit are replaced by T gates (noiseless circuit: acceptance 1, infidelity 0). Validated against Stim on the S proxy: all single faults and random fault pairs agree.

*Exact pair filter.* T^± = S^±(aI + bZ), so the T circuit is a sum of Clifford circuits with Z insertions; a fault pair can have nonzero accepted amplitude only if the XOR of their S-proxy detector signatures lies in the GF(2) span of the single-Z signatures at the T positions (rank 4 here). 4000 random excluded pairs all had zero contribution.

*Coherent and twirled errors.* The coherent error is applied as an exact unitary. The twirl replaces exp(−iθ/2·P) by a Pauli-P fault of probability sin²(θ/2). Orders p, pq, q² and pq² of the twirl are computed exactly with the same filter.

*Insertion distance* (`scripts/insertion_distance.py`, `one_fault_distance.py`): minimum number of insertions that is an undetected logical error (w0) or fails together with one ordinary fault (w1); predicted exponents 2·w0 and 2·w1 (checked against the exact runs at d = 3).

## Results (d = 3, uniform depolarising noise p on every location)

| quantity | T-gate error δ | two-qubit error θ |
|---|---|---|
| floor exponent / coefficient | δ⁶, ≈ 19·δ⁶ (twirl 35× lower: 1225/64 vs 35/64) | θ⁸, e.g. 2.6e-10 at θ = 0.02π |
| first-order exponent | δ⁴, ≈ 71·δ⁴ | θ⁴, ≈ 5.8·θ⁴ |
| twirl first-order coefficient | 10.1·δ⁴ | 2.41·θ⁴ |
| exact / twirl at first order | exactly 7 (all contributing faults) | 2.4 average, per fault 0 to 7.7 |
| w0, w1 (smallest failing insertion sets) | 3, 2 (from exact twirl enumeration) | 4, 2 (Stim search and exact) |

CZ-gate version of the circuit (Gidney's `cz` gateset with explicit CZ gates, real T, coherent error exp(−iθ/2·Z⊗Z) per CZ, probability p at every noise location of the circuit), θ = 0.02π, exact over all 3581 single faults:

| quantity | CZ circuit | CX circuit (for comparison) |
|---|---|---|
| ideal second-order coefficient c2 | 2.249 | 0.427 (= 32/75) |
| coherent floor at p = 0 | 2.64e-10 | 2.64e-10 |
| coherent first-order coefficient A | 1.25e-4 (= 8.05·θ⁴) | 8.4e-5 (= 5.8·θ⁴ at leading order) |
| twirl first-order coefficient (q²·c_pqq, c_pqq = 68.45) | 6.66e-5 | 3.8e-5 |
| exact ÷ twirl, first order | 1.88 | 2.2 |
| coherent term ÷ ideal c2·p² at p = 10⁻³ | 5.6 % | 20 % |

The floor is identical in the two circuits (they implement the same ideal unitary), and the first-order term has the same θ⁴ structure with a similar interference factor. The coherent term is relatively smaller in the CZ circuit only because its ideal c2 is five times larger (more noise locations at which fault pairs fail); the absolute coherent coefficient is larger. A single angle was run on the CZ circuit, so the θ⁴ scaling there is inferred, not measured (CX circuit: measured at three angles); under that law the 10 % tolerance at p = 10⁻³ would be θ ≈ 0.073 rad. The table above uses probability p at every location. With the circuit's native si1000 rates (location probability / 10⁻³ as weight; two-qubit p, idle p/10, resets 2p, measurements 5p), same CZ circuit and θ = 0.02π: c2 = 0.585 (= 117/200), twirl c_pqq = 35.33, floor 2.6365e-10 (unchanged), first-order A = 6.351e-5 = 4.08·θ⁴ against 2.21·θ⁴ for the twirl, ratio 1.85 (1.88 with uniform weights). At p = 10⁻³ the coherent term is 10.9 % of c2·p² (crossover p* = 1.09e-4) and exact/twirl total = 1.047. The ratio is nearly independent of the noise weighting, so the weighting does not explain the smaller twirl gap relative to QuasiStim. Reproduce: `NOISE=si1000 PYTHONPATH=. python scripts/cz_t_study.py` (results in `results/cz_t_si1000/`).

## Limits

One code distance (d = 3), one circuit family, uniform error angles, Pauli noise otherwise. The first-order statements are leading order in the angle (the factor of 7 drifts to ≈ 9 by δ = 0.1). The d = 5 S-proxy insertion distances (floor ≤ θ¹⁸, first order ≥ θ⁸ with CZ gates) are for the Clifford proxy only and say nothing about the real-T circuit, whose Pauli fault distance is lower. A real-T d = 5 study needs a non-Clifford backend at a scale this work did not have. The factors 35 and 7 follow from the geometry of the T-gate signatures: they are the 15 nonzero vectors of GF(2)⁴ (35 zero-sum triples, 7 pairs summing to a given nonzero vector); see `scripts/t_geometry.py`. The in-phase addition of the 7 pairs is confirmed numerically, not derived.

## Reproducing

`pip install numpy stim pytest`, `python -m pytest -q` (the long exact runs are stored under `scripts/*.json` and `results/`; regeneration scripts are named in the README). The published circuits are generated by Gidney et al.'s code (Apache-2.0) and stored under `testdata/`.


## Combined T-gate and two-qubit errors (CZ circuit, si1000 weights, real T)

With both errors acting at once the floor is not additive. At δ = 0.02, θ = 0.02π: floor 7.38e-8, against 1.22e-9 (δ alone) and 2.64e-10 (θ alone), about 50× their sum. Mixed insertion sets fail: 1 T-insertion + 2 ZZ-insertions gives 44 undetected logical errors (none for 1+1 or 2+1), so the amplitude has the terms c30·δ³ (35 pure T triples), c12·δθ² (44 mixed sets) and c04·θ⁴ (108 pure ZZ sets), and floor = Σ_records |c30 δ³ + c12 δθ² + c04 θ⁴|². This leading-order expression reproduces the exact floor grid to 0.06 % at the smallest angles, 1 % at (0.01, 0.01π) and 4 % at (0.02, 0.02π) (`scripts/mixed_floor.py`, `results/mixed_floor*.json`). First-order coefficient: A = 1.0315e-4 for both together, against 9.95e-6 (δ alone) + 6.351e-5 (θ alone) = 7.35e-5, i.e. 40 % above additive; at p = 1e-3 the coherent term is 17.6 % of c2·p² (12.6 % if additive). Reproduce: `PYTHONPATH=. python scripts/cz_combined_study.py` (results in `results/cz_comb/`). One (δ, θ) point for the first-order term; the floor was scanned on a 4×4 grid.

First-order law (scripts/first_order_classes.py, results/first_order_classes.jsonl): A(δ,θ) = W00·δ⁴ + (W11 + 2·W02)·δ²θ² + W22·θ⁴ with W00 = 61.96, W11 = 1.148, W02 = 147/16 = 9.1875, W22 = 4.387 (W01 = W12 = 0). The cross term is mostly interference between the δ² T-pair amplitude and the θ² ZZ-pair amplitude (2·W02 = 18.4 against W11 = 1.15). Checks: A_T 9.91e-6 vs exact 9.95e-6; both at (0.02, 0.02π) 1.091e-4 vs exact 1.0315e-4 (6 % high, higher orders); prediction fixed in advance for (0.01, 0.01π) 6.820e-6 vs exact 6.744e-6 (1.1 %). Exponent between the two exact points 3.94.

## Distance five, T-gate error (signature level, no state vector)
`scripts/signature_counts_T.py` (results in `results/signature_counts_T_d3.json`, `_d5.json`). d = 3: 35 minimal floor sets, first order 15 fault signatures x 7 pairs (equal to the exact simulation). d = 5 (53 T gates): minimal floor sets have 5 insertions, 1241 of them, so the floor ~ δ¹⁰ and exact/twirl ≤ 1241; first order needs 4 insertions + 1 fault (6205 set-fault pairs over 53 fault signatures), ~ δ⁸. Candidates from a necessary condition (exact at d = 3), so exponents and upper bounds on counts, not rates. Not valid for two-qubit insertions (they propagate through later T gates; the signature counts were checked to disagree with the exact d = 3 counts), so nothing is claimed for them at d = 5.

## QuasiStim comparison at their stated parameters (stages 1-2, p = 5e-4, θ = 0.02π, "about 6x")
Our total exact/twirl ratios there: 1.19 (CX, uniform), 1.05 (CZ, uniform), 1.09 (CZ, si1000). Unresolved; would need their circuit and the definition of the compared quantity.

## Exact all-orders T-gate floor at d=3 (Hamming code) and calibration tolerances

**Closed form.** With T = S(aI + bZ), the Z-insertion sets that reach the all-quiet record form the kernel of the detector map on the 15 T positions: the [15,11] Hamming code (dual: simplex, all nonzero words weight 8). `scripts/kernel_phase_d3.py` checks all 2048 terms exhaustively: each S-proxy output equals psi (|M| even) or a fixed orthogonal state W (|M| odd), phase +1 (`results/kernel_phase_d3.json`). MacWilliams then gives A0+A1 = (1+15e^{8iδ})/16, A0−A1 = u^7(u^8+15)/16, u = e^{-iπ/4}e^{iδ}, and

    ε(δ) = 1 − [cos(15δ/2) + 15 cos(δ/2)]² / (226 + 30 cos 8δ) = (1225/64) δ⁶ + O(δ⁸)

(accepted mass (226+30cos 8δ)/256). It matches the exact floors 1.224e-9, 2.976e-7, 1.876e-5 at δ = 0.02, 0.05, 0.1. Twirl: ε_tw = [1+15c⁸−c¹⁵−15c⁷] / [2(1+15c⁸)], c = cos δ = (35/64)δ⁶. The 35 is the number of weight-3 words of the Hamming code, adding coherently. `scripts/floor_macwilliams.py` evaluates the same sums from Clifford signatures only.

**Not extended to d=5.** The d=5 circuit has 4 random (non-detector) measurement bits, hence 16 accepted records, and kernel terms reach logical classes beyond Z̄. The two-class formula gives accepted mass 0.25 at δ→0 (should be 1); a per-record variant with simple record characters gives 2.5 and a δ² floor. Both fail unitarity, so nothing is claimed at d=5. A correct treatment needs the full signed Pauli algebra (ordered products of the 53 propagated Z insertions, quadratic phase over the 2^39-element kernel) and is not done.

**Calibration tolerances** (`scripts/design_rule.py`, CZ si1000, E = A p + F ≤ 0.1·c₂p², c₂ = 0.585; F = vᵀGv, v = (δ³, δθ², θ⁴), G fitted to the 16-point grid with 3e-15 residual):

| p | δ_max | θ_max/π | joint δ=θ | additive-estimate joint | exact excess / target at half-budget pair |
|---|---|---|---|---|---|
| 1e-4 | 0.0153 | 0.0108 | 0.0132 | 0.0152 | 4.8 |
| 3e-4 | 0.0210 | 0.0142 | 0.0184 | 0.0208 | 3.6 |
| 1e-3 | 0.0294 | 0.0192 | 0.0261 | 0.0290 | 2.8 |

Splitting the budget equally between the two sources gives a floor 16–20× the sum of the separate floors. Tolerances scale as p^{1/4}.

## Generality: the d=3 floor is the 15-to-1 coherent output error; Reed-Muller family; gate-dependent angles

`scripts/rm_family.py`. The Hamming-code function above is the output infidelity of 15-to-1 distillation with every input rotated by δ: an independent 15-qubit state-vector simulation of the protocol gives 1.224067e-9 at δ = 0.02, equal to the cultivation floor. Family [[2^m−1,1,3]], n = 2^m−1:

    ε_m(δ) = [n sin(δ/2) − sin(nδ/2)]² / (n² + 1 + 2n cos(2^{m−1}δ)) = (N₃δ³/8)² + …,   N₃ = n(2^{m−1}−1)/3 = 7, 35, 155,

twirl N₃δ⁶/64, so the floor ratio is the number of lines of PG(m−1,2). Verified against state vectors for m = 3, 4.

Gate-dependent angles: A₀ = 2^{-m} Σ_c cos Φ(c), A₁ = 2^{-m} Σ_c sin Φ(c), Φ(c) = ½ Σ_t (−1)^{c_t} δ_t over the 2^m simplex words; ε = A₁²/(A₀²+A₁²) (checked against state vector with random δ_t). Leading order ε = e₃²/64, e₃ = Σ_lines δ_aδ_bδ_c. For δ_t = μ + ξ_t with independent zero-mean ξ_t and x = μ²/(μ²+σ²): mean exact/twirl floor ratio = 1 + 18x² + 16x³ (m = 4; Monte Carlo confirmed). Random gate-to-gate spread behaves like the twirl; only the systematic part is amplified.

## Review round: twirl floor, tolerances, conventions
- Two-qubit twirl floor: 2688 candidate 4-insertion sets, 108 failing, `32.5 q^4 (1-q)^77` (`scripts/twirl_floor.py`); ratio to the exact floor 9.2 at 0.02 pi (8.6 asymptotically). Total exact/twirl ratio reaches 6 at p~6.4e-7 and saturates near 9.2 (`results/ratio_vs_p.json`).
- Summing amplitudes over inserted-Pauli runs conflates the simulator's merged reset branches (`Sim.run` is valid for a single run only): the class-based "04" amplitude (2.55 theta^8) is wrong; exact is 1.088 theta^8. The mixed floor is the quadratic form of `results/floor_form.json` (corners fixed, cross entries fitted, 0.55%).
- Conventions: T-gate floors and the combined floors F are conditional on acceptance; ZZ-only A, B and the first-order A are joint probabilities (acc = 0.915 at 0.02 pi).

## Review round 2
- S-proxy configuration of Hou and Ravi (ZZ after each CX, p=5e-4, theta=0.02 pi): exact/twirl per kept shot 4.1 (7.1 at 2e-4, 8.7 at 1e-4). Scripts: `s_proxy_runs.py` (single faults, direct), `s_proxy_pairs.py` (5104 fault pairs), `twirl_exact_wht.py` (exact twirl, all orders), `hou_ravi_ratio.py`. Results in `results/`.
- The S proxy has no failing fault pair (c2 = 0, `sproxy_fault_distance.py`), so c2 = 32/75 of the real-T circuit tests the T placement; its first-order coherent term starts at theta^2.
- Stim check of the coherent two-qubit path at theta = pi/2 (SQRT_ZZ): `stim_clifford_check.py`. Stim fuses adjacent CX instructions; append the rotation per CX pair.
- Per-fault amplitude-sum coefficients checked against direct runs (`validate_perfault_direct.py`): T gates agree to 0.1%; 13 of 134 two-qubit coefficients are off (sum agrees to 0.3%); Fig. inter now uses the direct runs.
- Litinski (1905.06903): 1.22e-9 at phi = arcsin(1/100) equals the closed form at delta = 2 phi (1.2242e-9).

## Review round 3
- S-proxy first-order term starts at theta^4 (no failing fault+one ZZ set); corrected in the paper. A = 68 theta^4 exact vs 5.8 theta^4 twirl; floor ~ q^3 for the twirl.
- Stim checks at theta=pi/2 extended to fault cross terms (`results/stim_clifford_faults.json`, `stim_clifford_interference.json`). Faults with the largest enhancement have zero acceptance at pi/2, so the enhancement itself is not tested at that angle.
- Fig. 3 per-fault ratios now come from direct runs. W entries and 5.83 theta^4 are validated in aggregate only.
- Bibliography moved to `paper/refs.bib` (unsrt, first-citation order). Use apsrev4-2 for REVTeX.

## Review round 4: operator versus T gates
`scripts/operator_confound.py {S|T} {ZX|ZZ}`: first-order coefficient A (direct runs at 0.005 pi) and twirl (insertion pairs), CX circuit.
S/ZZ 81.9 vs 6.18 (13.3); T/ZZ identical; S/ZX 5.10 vs 1.43 (3.6); T/ZX 5.83 vs 2.41 (2.4). The enhancement is set by the operator.
`signature()` now honours `sim.zzkind`. Figures use Type 3 PDF fonts (Type 42 theta rendered as mu in some viewers).

## Review round 5
Real-T and S-proxy Z_cZ_t agree per fault (`results/check_T_vs_S.json`) and in the sum over 150 sampled second-order pairs (`check_T_pairs.json`); `scripts/realT_zz_total.py`: real-T total ratio 2.7 at p=5e-4 (c2 p^2 background, p^3 neglected). Tolerances for Z_cZ_t on CX are 1.9x tighter than Z_cX_t.

## Review round 6
`scripts/classify_logical_action.py`: all 481 failing (fault, ZZ pair) sets of the CX circuit act as Z_L (ratio of T to S error mass exactly 1; none X_L/Y_L), which explains the identity of the real-T and S-proxy Z_cZ_t coefficients. Sec. 4.13 split into "Comparison with Hou and Ravi" and "Operator dependence".

## Distance-five sign check (exploratory, not in the paper)

`scripts/kernel_phase_dN.py` and `scripts/kernel_phase_dN_records.py` test the sign property of undetected T-gate Z insertions by Pauli algebra on the
deferred-measurement stabiliser state (no state vector), for any distance. Results (CZ circuits, S proxy):
- d=3: detector rank 4, kernel dimension 11, sign property holds (3066 strict checks, 2640 record-resolved checks).
- d=5: 53 T positions, detector rank 14 (15 with the observable), kernel dimension 39. The strict two-class property fails (2631 of 3780 checks have zero expectation,
  i.e. those terms leave a different state): consistent with the failed two-class formula in `floor_macwilliams.py`.
  Record-resolved: the subgroup K_s of terms that act as the identity or as a fixed logical flip on psi has dimension 37 (index 4 in the kernel), and the sign
  property holds on all of it (28120 checks on 40 cosets: basis and all pair sums, which suffices because the sign is a quadratic form).
  A single sign flip at one T position is detected (negative control: 1480 to 8680 failures), so the test is sensitive to signs.
- Open: the four classes of K_D/K_s interfere record by record, so the d=5 closed form needs the cross-class terms (16 records, dual code of dimension 16 for K_s).

### Record-resolved exact T-gate floor (`scripts/floor_exact_records.py`, exploratory, not in the paper)
With the logical-Y product left unmeasured (as in `Sim`), every undetected Z-insertion set M satisfies P_M psi = Z_{S1(M)} P_*^{f(M)} psi exactly (S1 a set of record bits,
f the logical-flip bit, eps = +1; character tests on all basis pairs and 2000 random sets, d=3 and d=5). The accepted state therefore reduces, per measurement record, to
MacWilliams sums over the dual code (2^14 words at d=5). Three independent computations of the norm of a restricted sum agree to 1e-12 (stabiliser-expectation Gram matrix,
class formula, MacWilliams). d=3 reproduces the paper (eps = 1.2241e-9 at delta=0.02, twirl 3.5007e-11, ratio 34.97).
d=5 weight enumerator of the undetected sets: f=0 only even weights (348 of weight 4), f=1 only odd weights (1241 of weight 5), matching the Stim count of 1241.
Unresolved: for the circuit file as given (S -> T, S_DAG -> T_DAG, 53 positions) the exact result at d=5 has (i) noiseless acceptance 1/4 (uniform over the 16 records, ideal T direction in each)
and (ii) eps = 1225/64 delta^6, identical to d=3, against the twirl's delta^10. Neither is explained; do not use before the circuit mapping is checked against the published T circuit.

## Distance five: Pauli-frame correction (exploratory)

`deferred(..., frame_fix=True)` adds, after each random measurement, a controlled stabiliser element that anticommutes with the measured product (Clifford-only), following the correction missing after the d=3 -> d=5 growth (Gidney et al., arXiv:2409.17595, Sec. 2.6; arXiv:2512.23037). With `FRAME_FIX=1`, `floor_exact_records.py` on the d=5 Yproxy file gives:

- no random record bits (before: 4); character tests pass (2666, 0 failures); detector rank 16, dim K_D = 37;
- noiseless acceptance 0.1200 (not 1);
- with T/T-dagger orientation as given: exact eps ~ delta^10 (1.36e-11 at 0.04, 1.38e-8 at 0.08), twirl ~ delta^10, ratio ~ 2.3e3;
- flipping the orientation at positions 42 and 23 raises acceptance to 0.41 (greedy ascent finds nothing further) but gives eps ~ delta^4, i.e. the noiseless record state is then not the target state.

Acceptance below 1 means the T circuit still fails its own checks at zero noise, so these d=5 numbers are not yet a statement about cultivation. Open: the correct T/T-dagger assignment and H_XY sign convention at the growth step.
