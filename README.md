# magic15: 15-to-1 magic-state distillation, simulated and checked

A small, tested reproduction of the Bravyi-Kitaev 15-to-1 distillation protocol at the protocol level: exact enumeration of all
undetected error patterns, a Monte Carlo cross-check, and multi-round error/cost curves.

![figure](fig_distillation.png)

## Highlights of the circuit-level extensions (details and limits in the sections below)
- **Injection into the d = 3 colour code** (Stim, validated fault-by-fault against a real-|T> state vector): first-order infidelity 0.93 p after a search over encoders and CNOT orders (default circuit: 1.33 p).
- **First H_XY check** (true-T state vector, controlled-h as T, CNOT, T^dag): the first-order error vanishes; second order 17.8 +- 1.0 p^2 with one check and 1.9 +- 0.4 p^2 with two, at 83% acceptance for p = 1e-3.
- **Coherent T-gate miscalibration versus its Pauli twirl:** the twirl reproduces the stochastic terms to within a few times but has no p-independent floor; the real floor (about delta^6) sets the calibration requirement, reaching the twirl-predicted infidelity at delta of roughly 0.02 to 0.08 rad depending on p and error type. Novelty is not confirmed against the 2026 literature; see the limits.
- 27 tests; every simulator is cross-checked against an independent one, and a few estimator errors made on the way (and their fixes) are documented in the text.

## Model (and what it does not cover)
- 15 noisy T states, independent Z errors with probability eps (twirled noise).
- Perfect Clifford gates and measurements in the base results (the toy extension below adds Clifford noise); no circuit-level simulation.
- Accept iff the Hamming syndrome H e = 0; an accepted pattern is a logical error iff its weight is odd.

## Results (checked by `pytest`)
- 2048 undetected patterns, of which 35 have weight 3 (minimum distance 3).
- Output error = 35 eps^3 + O(eps^4)-order corrections; acceptance = 1 - 15 eps + O(eps^2).
- Monte Carlo agrees with exact enumeration within 5 standard errors.
- Example (eps0 = 0.01): round 1 -> 3.6e-5 (17.4 raw T per output), round 2 -> 1.6e-12 (about 262), round 3 -> 1.6e-34 (about 3900).

## Run
    pip install numpy matplotlib pytest stim scipy
    python -m pytest -q
    PYTHONPATH=. python scripts/make_figures.py

## Extension: a noise floor from imperfect Cliffords (toy model)
`magic15/noisy.py` adds one parameter p for the noise of the Clifford operations: every input qubit gets an extra independent Z error with
probability p (encoding noise) and the output qubit gets one more with probability p (output noise).

![noise floor](fig_noise_floor.png)

- With p = 0 it reproduces the ideal results exactly (tested).
- With p > 0 the output error stops improving at about p: starting from 0.01, five rounds give 1.0e-5, 1.0e-4 and 1.0e-3 for p = 1e-5, 1e-4, 1e-3, against 1e-34 and below for ideal Cliffords. To leading order the output error is 35 eps_eff^3 + p.
- Monte Carlo agrees with the exact calculation within 5 standard errors (tested).

**This is a phenomenological toy model, not a circuit-level simulation.** It does not say where faults occur in a real distillation circuit, ignores correlated
faults and measurement errors, and its floor of exactly p is a property of the model. It illustrates why the noise of the operations sets
the achievable output error; realistic numbers need a circuit-level treatment.

Run: `PYTHONPATH=. python scripts/make_noisy_figure.py` (Windows: `set PYTHONPATH=.` first).

## Extension: circuit-level injection into the distance-3 colour code (Stim)
`magic15/injection.py` simulates the first stage of magic-state cultivation at the circuit level: a physical |T> is encoded into the 7-qubit colour (Steane) code by a CNOT circuit, then all six stabilisers are measured once with one reused ancilla and shots with any non-trivial syndrome are discarded. Noise: depolarising after every gate, reset flips, measurement flips, and a depolarising fault on the injected qubit.

![injection](fig_injection.png)

**The trick that keeps it in a stabiliser simulator.** T is non-Clifford, but everything after the T state is Clifford and all noise is Pauli, so the circuit is a Pauli channel on the logical qubit plus a syndrome record, both independent of the input state. Stim therefore simulates eigenstate inputs (|+>, |+i>) and the |T> infidelity follows from infidelity = (P[accepted, anticommutes with X-bar] + P[accepted, anticommutes with Y-bar]) / (2 P[accepted]) (Z-bar errors leave fidelity 0 with |T>, X-bar and Y-bar leave 1/2).

**How it was checked.**
- A direct state-vector simulation with the real non-Clifford |T> (`statevector_check`) agrees with the Stim route, both per fault (all 525 two-qubit Pauli faults at all 35 CNOTs: identical accept/reject and identical infidelity) and in aggregate (tested).
- The exact first-order coefficients come from fault enumeration through Stim's detector error model, and the Monte Carlo agrees with them at p = 1e-3 (tested).
- A bug caught on the way: my first metric only asked whether the residual error anticommutes with a logical operator. That counts a detectable weight-1 error left by a late fault as "logical", and the state-vector check disagreed (0.147 vs 0.093). The fix is a noiseless closing stabiliser round as extra post-selection (it stands in for the next stage's first round), so that "accepted" means "in the code space". Every number here uses that definition.

**Results (uniform noise p on every operation).**
- To first order, infidelity = (2/3) p_inject + (2/3) p2 for a straightforward encoder. Measurement and reset noise do not enter at first order, because they only cause rejections.
- A hill-climb over the encoder choice and the CNOT order (`scripts/search_injection.py`, exact objective, 84 encoders) cuts the p2 coefficient from 2/3 to 4/15. The searched circuit is `OPTIMISED` in the module. Total infidelity goes from 1.33 p to 0.93 p (1.35e-3 to 0.94e-3 at p = 1e-3) at the same acceptance (94.4%).
- What remains is dominated by the (2/3) p fault on the injected qubit itself, which no encoder ordering can remove: it is a logical error before any code exists. That is the quantitative reason the cultivation stage has to follow injection.

**Limits.**
- This is not the optimised unitary-injection circuit of the cultivation paper. The paper's quoted linear coefficient for its circuit is lower than my 4/15 p2, but I could not confirm that its noise model and error definition match mine, so I make no claim of beating or matching it.
- Only injection plus one round (and the ideal closing round). The H_XY cultivation checks, growth to larger distance and escape are not simulated. The H_XY check outcome depends on the logical state, so the eigenstate-input shortcut stops being valid there; that stage needs the linear-map (Bloch-vector) generalisation or a small state-vector region.
- No idle noise, no biased or correlated noise. The Pauli-channel argument also requires all noise to be Pauli.
- Bare-ancilla extraction with no flag qubits; the closing round is noiseless by construction, so the quoted infidelities are optimistic for a real next round.

Run: `PYTHONPATH=. python scripts/search_injection.py p2 2500`, `PYTHONPATH=. python scripts/make_injection_figure.py`.

## Extension: the first H_XY cultivation check at distance 3 (state-vector, real |T>)
`magic15/cultivation.py` continues the injection pipeline: injection, one stabiliser round, then a check that measures the logical H_XY with a 7-qubit cat state (each cat qubit controls the transversal gate (X-Y)/sqrt2 on one data qubit, cat measured in X, parity must be even), one more stabiliser round, and the noiseless closing round. Post-select on everything.

![cultivation](fig_cultivation.png)

**Why the Stim shortcut had to go.** The check outcome depends on the logical state: a logical X or Y error on |T> is accepted with probability 1/2 and is *projected back to a perfect |T>*, while Z is always rejected. So eigenstate inputs are not enough. The simulator is a 14-qubit state vector (7 data + 7 cat, the stabiliser ancilla reuses a cat qubit) with the true |T>. Small p is reached by subset sampling: all single faults are enumerated exactly (1196 of them) and fault pairs are importance-sampled, with the random cat outcomes sampled.

**Results (uniform noise p, every operation including the controlled-h gates).**
- First order: **0 of 1196 single faults** leave any infidelity in an accepted shot (injection alone: 0.93 p). The check makes the pipeline fault-distance 2 in this model.
- Second order: infidelity of accepted states = **14.9 +- 0.7 p^2** (300k sampled pairs). At p = 1e-3 that is about 1.5e-5 (injection alone: 9.3e-4), at acceptance about 0.88 (injection alone: 0.94). At p = 1e-4: 1.5e-7.
- The price is acceptance: the single-fault rejection coefficient rises from about 57 to about 129.

**How it was checked.**
- With the check switched off, the new engine reproduces the Stim-verified first-order coefficients exactly (14/15 for all noise, 4/15 for two-qubit noise only; tested).
- The pair-sampling estimator, with the check off, reproduces Stim's Monte Carlo to within 1% at p = 3e-3 and p = 1e-2 (ratio 0.996 and 0.993).
- The transversal gate (X-Y)/sqrt2 was confirmed numerically to leave the encoded |T> unchanged with eigenvalue +1 (the other sign gives 0).

**Follow-up: a more realistic gate, and a second check.**
- Controlled-h decomposed: h = (X-Y)/sqrt2 = T^dag X T, so a cat-controlled h is T on each data qubit, a CNOT from each cat qubit, then T^dag (each gate with its own fault; the noiseless result is identical, tested). The second-order coefficient moves from 14.9 +- 0.7 to **17.8 +- 1.0**; the first-order coefficient stays exactly 0. So the earlier number was not an artefact of the primitive-gate shortcut.
- Where the remaining errors come from (50k sampled pairs, one check): 75% are one fault in injection/encoding plus one fault on the cat readout (a logical Z error is always rejected, unless a flipped cat measurement hides it). Faults in cat preparation account for only about 13%, so verifying the cat state would help little; a repeated check attacks the dominant term directly.
- **Two checks: 1.9 +- 0.4 p^2** (240k pairs), about 9 times lower than one check, still exactly 0 at first order. At p = 1e-3: infidelity about 1.9e-6 at acceptance about 0.83 (one decomposed check: 1.8e-5 at 0.87). The residual pairs (rough tally, few events) are a late fault in the check block plus a fault in the final round, partly an artefact of this model ending with a noisy round followed by an ideal closing round; I have not identified a cleaner mechanism.
- A bug caught on the way: the simulator first XORed all cat outcomes into one parity bit, so a single fault that flipped both checks cancelled and showed a spurious first-order error of 0.78. Parity is now tracked per check (regression test).

**Limits, stated plainly.**
- Each T, T^dag and CNOT in the check is a noisy primitive gate with an ideal-gate-plus-Pauli-fault model; T gates are assumed available as physical gates on the 7 data qubits (true at this stage, where the code qubits are physical). How the paper implements this check is not something I verified, so no claim of matching its circuit.
- The cat state is built by a plain CNOT fan-out, unverified, no flag qubits (the tally above says this is not the dominant term, which is not the same as proving it harmless).
- The closing round is noiseless; only k <= 2 faults are expanded, so the curves are reliable for p <= 1e-3 and drift above that. Acceptance uses the same expansion.
- Only the d = 3 stage. No growth to d = 5, no escape into a surface code, no decoding of rejected shots, no idle noise, no comparison with the paper's end-to-end figures: no claim to match or beat them.

Run: `PYTHONPATH=. python scripts/cultivation_second_order.py 300000 check` (about 9 minutes on 2 cores; add `decomposed 2` for the decomposed gate with two checks), `scripts/dominant_pairs.py` for the error tally, then `PYTHONPATH=. python scripts/make_cultivation_figure.py`.

## Extension: coherent miscalibration of the check's T gates, versus its Pauli twirl (true-T state vector)
Fault-distance analyses of cultivation are Pauli-only and assume ideal T gates. The state-vector simulator can give the physical T and T^dag gates inside the check an angle error: `Sim(..., t_err=(dT, dTdag))`. Two error types are studied, both with the controlled-h built as T, CNOT, T^dag on the data qubit:
- **same-sign Z rotation** (`t_err=(d,-d)`, script mode `matched`): every T and T^dag is followed by the same Z rotation by delta. This is exactly the error that Pauli twirling replaces by a Z fault with probability q = sin^2(delta/2).
- **angle-scale** (`t_err=(d,d)`, mode `inverse`): T^dag is the exact inverse of the miscalibrated T.

**The Pauli-twirled model (exact enumeration, `scripts/twirl_comparison.py`).** The 28 twirl locations (14 gates x two checks) give no accepted wrong state alone or in pairs (c_q = c_qq = 0, tested); one twirl fault plus one ordinary fault gives coefficient c_pq = 1.00. So the twirl predicts infidelity = q p + 1.93 p^2 and **exactly zero at p = 0**.

**The coherent model has three terms:** a floor independent of p, a first-order term c1(delta) p and a second-order term c2(delta) p^2.
- **Floor** (noiseless, exact): about 195 delta^6 (same-sign) and 12 delta^6 (angle-scale). Same-sign, two checks: 1.4e-7 / 3.0e-6 / 1.8e-4 at delta = 0.03 / 0.05 / 0.1; angle-scale: 8.9e-9 / 1.9e-7 / 1.2e-5. Each factor 3 in delta gives about 730x, i.e. delta^6. A second check makes the same-sign floor about 16x larger than with one check.
- **First-order term c1**, adaptive outcome sampling, two seeds (half-difference 1 to 12%): same-sign 8.6e-4 (delta 0.05) and 9.0e-3 (0.1) against the twirl's q = 6.2e-4 and 2.5e-3 (1.4x and 3.6x); angle-scale 8.1e-4 and 3.3e-3 (1.3x at both). At delta = 0.03 same-sign, 3.2e-4 from a fixed-repeat run (1.4x q). So the first-order term is close to the twirl's.
- **Second-order term c2** (200k sampled pairs, two checks): perfect gates 1.9 +- 0.4; same-sign 1.9 +- 0.4 / 2.5 +- 0.5 / 3.4 +- 0.5 at delta = 0.03 / 0.05 / 0.1 (a modest rise, about 2 sigma at the end); angle-scale at 0.1: 2.0 +- 0.4 (no change). With one check, c2 (17.8 +- 1.0 for perfect gates) did not change at delta = 0.03 or 0.1.

![twirl](fig_twirl.png)

P(accepted) x infidelity, k <= 2 expansion (divide both columns by the acceptance, about 0.8, for per-accepted values):

| error type | delta | p | coherent | twirled | ratio |
|---|---|---|---|---|---|
| same-sign | 0.03 | 1e-3 | 2.3e-6 | 2.2e-6 | 1.1x |
| same-sign | 0.05 | 1e-3 | 6.4e-6 | 2.6e-6 | 2.5x |
| same-sign | 0.05 | 1e-4 | 3.1e-6 | 8.2e-8 | 38x |
| same-sign | 0.10 | 1e-3 | 1.9e-4 | 4.4e-6 | 43x |
| angle-scale | 0.05 | 1e-3 | 2.9e-6 | 2.6e-6 | 1.1x |
| angle-scale | 0.05 | 1e-4 | 2.9e-7 | 8.2e-8 | 3.6x |
| angle-scale | 0.10 | 1e-3 | 1.7e-5 | 4.4e-6 | 3.9x |
| angle-scale | 0.10 | 1e-4 | 1.2e-5 | 2.7e-7 | 46x |

**Finding.** In this model the Pauli twirl reproduces the stochastic terms of a T-gate calibration error to within a few times, but it contains **no p-independent floor**, and the real coherent floor (about delta^6) is what dominates once p is low or delta is not small. The floor reaches the twirl-predicted infidelity at delta of about 0.048 rad (2.7 degrees) at p = 1e-3 and 0.024 rad at p = 1e-4 for same-sign errors, and 0.082 rad (4.7 degrees) and 0.042 rad for angle-scale errors (two checks). So a twirled analysis would pass a calibration that is in fact limited by a floor; the floor, not the stochastic terms, sets the T-gate calibration requirement. Postselection suppresses coherent error strongly (delta^6), but a second check increases the floor's prefactor.

**A correction made on the way** (kept as a warning about this kind of estimate): early fixed-repeat estimates of c1 swung by factors of 3 between runs because the random cat-measurement outcomes make c1 heavy-tailed; the "15x" and "fault distance drops to 1" statements I first drew from them were artefacts and are withdrawn. The adaptive estimator (`first_order_adaptive`) replaces them. An earlier README also mislabelled the same-sign error as an exact-inverse pair.

Limits: only the check's T and T^dag gates are miscalibrated, systematically (the same delta on all 14 gates, no spread; mismatched T/T^dag beyond the two cases and random per-gate spread were not studied); the injected state's own angle error is not studied (the check projects it away); no coherent two-qubit errors (studied by others on S-state proxies), no leakage, d = 3 only; the closing round is noiseless; the k <= 2 expansion omits cross terms between several coherent gates and several stochastic faults; one twirling convention (q = sin^2(delta/2) per gate). I have not found prior work that does this exact calculation (true-T state vector, miscalibrated check T gates, twirl comparison), but my searches were limited, so novelty is unconfirmed.

Run: `scripts/coherent_second_order.py`, `scripts/coherent_first_order_adaptive.py`, `scripts/twirl_comparison.py`, `scripts/make_twirl_figure.py` (each documents its arguments).

## Other protocols: what extends easily and what does not
`magic15/css.py` replaces the hardcoded 15-qubit logic with a general description. A protocol is a pair of binary matrices: `Hx` (X stabilisers: a Z-error pattern is accepted iff `Hx e = 0`) and `K` (X-type operators commuting with every Z stabiliser: an accepted pattern is harmless iff `K e = 0`). Triorthogonal-matrix protocols (Bravyi-Haah) and any CSS code with a known transversal gate plug in directly. Exact enumeration, Monte Carlo, round-chaining and heterogeneous per-qubit noise then come for free.

![protocols](fig_protocols.png)

| protocol | inputs -> outputs | leading error | acceptance at eps = 1% | one-round threshold |
|---|---|---|---|---|
| 15-to-1 (Bravyi-Kitaev) | 15 T -> 1 T | 35 eps^3 | 0.860 | 0.1415 |
| 14-to-2, triorthogonal | 14 T -> 2 T | 7 eps^2 | 0.869 | 0.076 |
| 8T-to-CCZ, cube code | 8 T -> 1 CCZ | 28 eps^2 | 0.925 | 0.034 |

How these were checked:
- The general code reproduces the original 15-to-1 results to 1e-12 and the 0.1415 threshold (the commonly quoted figure for this protocol with ideal Cliffords is about 14.1%).
- The 14-to-2 matrix was found by a randomised search in this repo, not copied from a paper. It is triorthogonal (checked) and its leading error 7 eps^2 equals the published Bravyi-Haah coefficient (1 + 3k) eps^2 for k = 2. Searches for k = 1, 3, 4 found nothing in the time I gave them: that is a weakness of the search, not evidence about the formula. It is not claimed to be the paper's exact matrix.
- The cube code's 28 eps^2 agrees with the value I recall from the literature for 8T-to-CCZ; I have not re-checked it against the paper.
- A negative control: the 7-qubit Steane code is refused, because it is not triorthogonal (transversal T is not a logical T there). Without that check the framework would confidently report 7 eps^3 for a protocol that does not work.

Limits, stated plainly:
- The analysis assumes the protocol is valid (the circuit really implements the target gate). The code checks triorthogonality for T-type protocols; it cannot check a circuit.
- Independent Z noise on the inputs, perfect Cliffords and measurements. Real error floors need a circuit-level model; the `noisy` toy model is not that.
- Output blocks with k > 1 outputs are scored as "any output wrong"; per-output errors and their correlations are not modelled, so chaining rounds of multi-output protocols is only approximate.
- The comparison table counts raw input states, not space-time volume, so it does not rank protocols for real hardware. CCZ outputs and T outputs are not directly comparable.
- Magic state cultivation does not fit this framework: it relies on post-selection during growth of a code and on circuit-level fault propagation. The injection stage is now covered separately in `magic15/injection.py` (Stim); the cultivation checks are not.

## Next steps (not done)
Growth to distance 5 and the second H_XY check; decomposing the controlled-H_XY and verifying the cat state; flag qubits in the extraction round; a stronger search or the published construction for other Bravyi-Haah sizes; connection to qLDPC code constructions.

## References
Bravyi and Kitaev, "Universal quantum computation with ideal Clifford gates and noisy ancillas" (2005); Litinski, "Magic state distillation: not as costly as you think" (2019); Gidney, Shutty and Jones, "Magic state cultivation: growing T states as cheap as CNOT gates" (arXiv:2409.17595, 2024).

## Exact reproduction of a published cultivation number

`magic15/published.py` is an exact state-vector simulator for Stim circuits in which the S-proxy
gates are replaced by real T / T† gates (noiseless output: acceptance 1, infidelity 0). It is validated
against Stim on the S-proxy circuit (all 2444 single faults and 2500 random fault pairs, 0 mismatches).

Applied to the d=3 cultivation circuit of Gidney–Shutty–Jones (circuit generated with their `make_circuits`,
p = 0.001, unitary injection; copied to `testdata/`, Apache-2.0, attribution to the original authors):

* first order: c1 = 0 exactly (fault distance 2);
* second order, summed exactly over all 205,842 candidate fault pairs (pairs outside an exact GF(2)
  necessary condition provably contribute nothing; spot-checked on 4000 excluded pairs):
  **c2 = 0.42666666666 = 32/75**, matching the leading term 32/75 · x² of Wan & Zapirain
  (arXiv:2609.18922). Run with `scripts/reproduce_published_d3.py` (about 26 min on 2 cores).

This is an independent reproduction of a published coefficient, not a new result. The coherent-error
study above has not yet been repeated on this circuit.

## Coherent T-gate error vs its Pauli twirl on the published circuit

Every T / T† in the published d=3 circuit is given a Z-rotation error δ (`scripts/published_coherent.py`,
`published_twirl.py`; exact, no sampling). Twirl model: a Z fault with q = sin²(δ/2) after each T/T†.

| | δ=0.02 | δ=0.05 | δ=0.10 |
|---|---|---|---|
| coherent floor at p=0 (per accepted) | 1.2e-9 | 2.9e-7 | 1.8e-5 (≈19·δ⁶) |
| twirl-model floor at p=0 | 3.5e-11 | 8.6e-9 | 5.5e-7 |
| coherent first-order term c1 (coefficient of p) | 1.1e-5 | 4.7e-4 | 9.0e-3 (≈72–90·δ⁴) |
| twirl first-order term (p·q² order; the p·q coupling is 0, c_pqq = 161.9) | 1.6e-6 | 6.3e-5 | 1.0e-3 |
| exact / twirl at first order | 7.1× | 7.5× | 8.9× |

* Same-sign errors and "T† is the exact inverse of T" give identical numbers (a conjugation symmetry of this circuit).
* The twirl underestimates the p=0 floor ~33× (same δ⁶ scaling, so the gap is a constant factor). At first order in p both the exact
  and the twirl terms scale as δ⁴ (c1 = 0 for the ideal circuit, fault distance 2; the twirl's p·q coupling vanishes, so its leading
  term is p·q²); the exact term is 7–9× larger than the twirl's. (An earlier version said the twirl "misses this term entirely";
  that was wrong, it came from not computing the twirl's p·q² term.)
* At p = 1e-3 the coherent floor equals the ideal logical error 8.98e-7 at δ ≈ 0.06 rad; the twirl would put that at ≈0.11 rad.
* Limits: uniform δ on all 15 gates, Pauli noise only, c1 summed over single faults at fixed δ; second-order-in-p coherent terms were not computed. Novelty relative to arXiv:2603.18457 (S-proxy, coherent two-qubit
  errors) and the fault-distance papers is unconfirmed; I have not searched exhaustively.

## Coherent two-qubit gate error on the real-T circuit (exact, θ = 0.02π)

Every CX (= H·CZ·H) gets the CZ-native over-rotation exp(−iθ/2·Z_c X_t); twirl model = Z_c X_t fault with q = sin²(θ/2).
Quantities are exact (`scripts/published_zz_full.py`, `published_zz_full.json`) and use **all 2444** single depolarising
faults: P_L(p) ≈ c2·p² + A·p + B, with c2 = 32/75 (ideal circuit).

| θ = 0.02π (q = 9.9e-4) | exact coherent | Pauli twirl |
|---|---|---|
| floor B at p = 0 | 2.6e-10 | 0 through 3 Z_cX_t faults (4+ not computed) |
| first-order coefficient A (of p) | 8.4e-5 | 3.8e-5 (= q²·c_pqq, c_pqq = 38.6; the p·q and q² terms are exactly 0) |

Total logical error P ≈ c2·p² + A·p (+ floor). Against the ideal circuit without coherent error the extra term is A/(c2·p): 40% at p = 5e-4,
20% at 1e-3, 10% at 2e-3, 3× at 1e-4, 20× at 1e-5. Against the twirl model (c2·p² + A_tw·p) the exact value is (c2·p + A)/(c2·p + A_tw) =
**1.2× at p = 5e-4, 1.1× at 1e-3, rising to 2.2× as p → 0** (A/A_tw → 2.2–2.4). The coherent term crosses the ideal c2·p² near p ≈ 2e-4. The direction
matches QuasiStim (arXiv:2610.15975); the size is smaller than their reported ≈6× at the largest angle, and our exact-vs-twirl gap is smaller still (1.2× at p = 5e-4), reason not
established (different error placement, noise model, or circuit stages are all possible).

**Correction.** An earlier version of this section summed only the 489 faults accepted on their own (6e-9) and called the
effect negligible; that restriction removed the dominant term (a fault detected alone can pass when the coherent error cancels
its syndrome). The all-fault sum is 8.4e-5.

### θ scan (`scripts/published_zz_scan.py`, `published_zz_scan.json`)

| θ | 0.01π | 0.015π | 0.02π |
|---|---|---|---|
| A (coefficient of p) | 5.6e-6 | 2.8e-5 | 8.4e-5 |
| floor B (p = 0) | 1.0e-12 | 2.7e-11 | 2.6e-10 |

The twirl's own first-order term is A_tw = q²·c_pqq = 2.4e-6 / 1.2e-5 / 3.8e-5 at the three angles, so exact/twirl = 2.4 / 2.3 / 2.2 (→ ≈2.3 as θ→0). A ∝ θ^3.9 (≈ 5.5·θ⁴; local exponents 3.94 and 3.88) and B ∝ θ^8.0. The 0.015π value was predicted from the other two before it was run (predicted 2.7e-5, measured 2.8e-5).
Consequences for this circuit: the coherent term equals the ideal 0.4267·p² at p ≈ 13·θ⁴ (1.3e-5, 6e-5, 2e-4 for the three angles), and it stays below 10% of
the ideal logical error at p = 1e-3 only for θ ≲ 0.053 rad (≈ 0.017π). These are fits to three points of one circuit, not a derivation.

Limits: three angles, one circuit (d=3 inject+cultivate), terms beyond O(p) and O(q²) not
computed, no sampling cross-check of the exact sums, S proxy not repeated with the all-fault sum.

### Why the exponents are what they are (heuristic, checked against the exact runs)

Expand each rotation exp(−iθ/2·P) = cos(θ/2) − i·sin(θ/2)·P. The circuit then becomes a coherent sum of Pauli-insertion circuits, each with amplitude ∝ (θ/2)^(number of insertions).
A configuration contributes to the logical error only if it is accepted (detector-silent) and flips the logical, i.e. it is a failing Pauli fault set. The exact twirl enumeration
shows which sizes exist for this circuit: with ZX insertions on CX gates, one depolarising fault plus one insertion never fails (c_pq = 0) nor do two insertions alone (c_qq = 0, and no failing set of up to three
insertions), but one fault plus two insertions does (c_pqq = 38.6), as do four insertions alone. An amplitude ∝ θ^k gives a probability ∝ θ^(2k): hence **A ∝ θ⁴** and **floor ∝ θ⁸**, both seen.
For Z insertions after T gates the numbers are 2 (with one fault: δ⁴) and 3 (alone: δ⁶). The prefactor differs between the exact and the twirl model because the exact model adds
the amplitudes of failing configurations that share a detector signature and logical outcome before squaring (interference), whereas the twirl adds their probabilities; the measured ratios (≈2.3 for two-qubit, 7–9 for T) are
the net effect. I did not derive those ratios; this is a consistency argument, not a proof.

### Towards d=5 (what is and is not established)

`scripts/insertion_distance.py` uses Stim's exact search to find the smallest set of Z_c X_t insertions (one possible after each CX) that is an undetected logical error in the S-proxy circuit, w0.
d=3: **w0 = 4**, matching the exact θ⁸ floor (probability exponent 2·w0). d=5 (circuit generated with Gidney's `make_circuits`, `testdata/`, Apache-2.0): w0 ≤ 9 (the search is run with
size limits, so this is an upper bound on the true minimum), i.e. a floor of order θ¹⁸ or smaller **for CX insertions only**. This is not a d=5 result: the d=5 circuit implements most of its
checks as multi-qubit Pauli measurements (MPP), whose gates are not modelled by CX insertions, so the coherent-error model here omits most of the physical two-qubit gates; and the S proxy
hides the T-specific fault-distance drop at d=5 (Chan et al., arXiv:2609.17706). A real d=5 coherent study needs (a) the checks decomposed into gates, (b) a non-Clifford exact or very-high-shot
backend (Clifft / SOFT report ~12 machine-hours on a 16-core CPU for the T circuit under Pauli noise alone), neither of which this repository provides.

**CZ-gate circuits (Gidney's `cz` gateset, noise `si1000`, checks as explicit CZ gates; coherent error exp(−iθ/2·Z_aZ_b) per CZ).** Insertion distances are the same as for the CX circuits:
d=3: w0 = 4, w1 = 2 (floor ∝ θ⁸, first-order term ∝ θ⁴, as measured exactly for the CX circuit); d=5: w0 ≤ 9 (search limits), w1 > 3 (exhaustive up to three insertions with one fault, `scripts/one_fault_distance.py`),
so the S-proxy d=5 first-order term is of order θ⁸ or smaller (θ¹⁶ in probability would be needed for w1 = 8). These are statements about the Clifford S proxy only. The T circuit has a lower Pauli fault
distance at d=5 (Chan et al., arXiv:2609.17706), and the CZ-gateset circuits do not use plain S gates (the check layer is built from C_XYZ / C_ZYX), so a real-T version still needs a verified decomposition.

### CZ-gateset circuit, real T (exact): decomposition and status

In Gidney's `cz` gateset circuit the check layer is C_XYZ (= S_DAG then H), C_ZYX (= H then S) and SQRT_X_DAG (= H S_DAG H); replacing the S-type gate in each by T / T_DAG
reproduces the real-T circuit: the noiseless run accepts with certainty (acceptance 1, infidelity 0), the structure matches the CX circuit (15 T positions, Z-signature span of rank 4), and the S-proxy
simulation agrees with Stim on all 3581 single faults and 800 random pairs. The first-order coefficient c1 of the ideal T circuit is 0 (fault distance 2). Noise model for these runs: every noise location of the
circuit fails with probability p (si1000's non-uniform rates are not used), so absolute numbers differ from the CX circuit. The long exact runs (`scripts/cz_t_study.py`, resumable via `scripts/resume_all.sh`) write to `results/cz_t/`.

### Why the exact and twirl first-order terms differ: amplitude-level decomposition (`scripts/interference_T.py`, `interference_ZX.py`)

To leading order a coherent rotation error exp(−iθ/2·P) = cos(θ/2) − i·sin(θ/2)·P adds one Pauli insertion with amplitude −iθ/2. For a fixed depolarising fault f, the accepted but logically wrong part
of the final state is the sum, over pairs of insertions, of (−iθ/2)² × (the state produced by the circuit with f and those two insertions), added **within each measurement record**. The exact (coherent) logical error adds
these amplitudes before squaring; the Pauli twirl adds their probabilities. Evaluating both from the same exact leaves of the state-vector simulation:

* **T-gate rotation error (Z after each of the 15 T/T† gates).** Exact coefficient of δ⁴: 70.8458 (the full exact run at δ = 0.02 gives 71.7, the ~1% difference being higher order); twirl coefficient 10.1208 (= c_pqq/16, which equals the independently computed
  twirl term). **The ratio is exactly 7.000 for each of the 107 contributing faults.** Each contributing fault has either 21 or 105 failing insertion pairs (probability weights 21/16 or 105/16 in units of δ⁴); they fall
  into measurement records in groups of 7 pairs that add with equal phase, giving |Σ|² = 7 × Σ|·|². I did not derive why the group size is 7 (the 7 data qubits of the code are the obvious suspect).
* **Two-qubit error (Z_c X_t after every CX).** Exact coefficient of θ⁴: 5.829 (the exact runs give 5.75 at 0.01π and 5.41 at 0.02π; the trend toward 5.83 as θ → 0 is consistent); twirl 2.4135. The ratio is 2.415
  on average but **not uniform**: per fault it is 0 (complete destructive interference, 36 of 170 faults), between 0 and 1, exactly 1, about 2 (86 faults), 4, or 7.7. So for two-qubit errors the twirl can overestimate individual
  contributions as well as underestimate them; the net factor is a weighted mix.

This turns the earlier measured ratios (≈2.3 and 7–9) into an explained quantity at leading order; the θ and δ dependence beyond leading order (the 7.1 → 8.9 drift with δ) is not covered.
