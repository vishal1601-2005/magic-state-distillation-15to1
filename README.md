# magic15: exact coherent-error results for magic-state cultivation at distance three

[Paper (PDF)](paper/main.pdf) · [Technical note](NOTE.md) · [Lab notes](docs/LAB_NOTES.md) · MIT licence

Magic-state protocols are normally simulated with Pauli-twirled noise, while real gates are miscalibrated coherently. This repository computes the difference **exactly**, without sampling, for the distance-three magic-state cultivation circuit of Gidney, Shutty and Jones with real T gates, under coherent over-rotation and depolarising noise of rate p.

The simulator branches the state vector over every measurement outcome and restricts the sum to the fault sets that can reach an accepted outcome (mass cutoff 10⁻¹³; with a coherent error nothing is pruned, see the paper). Without coherent error it reproduces the published second-order coefficient c₂ = 32/75 (Wan and Zapirain, arXiv:2609.18922). The logical error is computed as the norm of the component of the accepted state orthogonal to the ideal state, which has no round-off at small floors.

## Results

The logical error is written `p_L ≃ B + A p + c₂ p²`: a floor B that remains at p = 0, a term A linear in p, and the Pauli term.

| | Result |
|---|---|
| Ideal circuit | `c₂ p²` with c₂ = 32/75; no accepted single-fault logical error (fault distance 2 with real T gates) |
| T-gate rotation error δ | floor `B = (1225/64) δ⁶`, against `(35/64) δ⁶` for the twirl: **35 times larger**. It equals the output error of 15-to-1 distillation with coherently rotated inputs |
| T-gate error, term linear in p | exact coefficient is exactly **7 times** the twirl's for each of 107 faults (δ⁴) |
| Origin of 35 and 7 | the 15 T-gate Z signatures are the nonzero vectors of GF(2)⁴ (the [15,11] Hamming code): 35 zero-sum triples, 7 pairs summing to a given vector |
| Two-qubit over-rotation θ after each CX | floor `B ≃ 1.05 θ⁸` (θ in radians, θ → 0) against `0.127 θ⁸` for the twirl; term linear in p ∝ θ⁴ |
| Dependence on the rotation operator | enhancement of the linear term over the twirl is **13** for `Z_c Z_t`, **2.4** for `Z_c X_t` (the generator of the CX); the angle tolerance for `Z_c Z_t` is 1.9 times tighter |
| Native over-rotations, total error | exact/twirl is 1.05 to 1.19 at p = 5·10⁻⁴, θ = 0.02π |
| Both errors together | not additive: at δ = 0.02, θ = 0.02π the floor is about 53 times the sum of the separate floors, and additive budgeting overestimates the joint angle tolerance by 11 to 15 % |
| Comparison with Hou and Ravi | S-proxy CX circuit, `Z_c Z_t`, p = 5·10⁻⁴, θ = 0.02π: exact/twirl 4.1 against their sampled 6.2 ± 2.0 (1.05 σ apart; their numbers are a private communication). Real-T `Z_c Z_t`: estimated 2.4 to 2.9 |
| Generality | the floor extends to the [[2ᵐ−1,1,3]] Reed–Muller family (exact/twirl = 7, 35, 155) and to gate-dependent angles; random gate-to-gate spread behaves like the twirl, systematic error does not |

<p align="center">
<img src="docs/img/fig_T_gate.png" width="88%" alt="T-gate rotation error: floor and linear-in-p coefficient, exact versus Pauli twirl">
</p>

The exponents follow from the smallest Pauli-insertion sets that cause an undetected logical error. The constants follow from an amplitude-level decomposition: a coherent error adds the amplitudes of all failing configurations within a measurement record, while the twirl adds their probabilities.

<p align="center">
<img src="docs/img/fig_two_qubit.png" width="88%" alt="Two-qubit over-rotation: floor and linear-in-p coefficient">
</p>

## Scope and limits

- One code distance, d = 3. Distance five is not computed. The state-vector method does not extend to it, and `NOTE.md` contains exploratory d = 5 work that is **not verified** and is not part of the paper.
- The real-T `Z_c Z_t` total ratio (2.4 to 2.9) is an estimate built from the exact S-proxy result and the real circuit's Pauli background. Computing it exactly needs either third order in p over about 10⁸ fault triples or a 15-qubit density matrix (2³⁰ entries, about 17 GB in double precision). Neither was run.
- The combined T-gate and two-qubit floor uses a fitted quadratic form. Its corners are exact (G₀₀ = 1225/64, G₂₂ = 1.050), the four other entries are fitted to a 16-point exact grid (residual 0.55 %), and it was validated on held-out points. The full leading-order matrix computed from tagged amplitudes is in `results/amp_floor_G.json`.
- The same angle is used at every gate of a given type, apart from the gate-variation test in the paper; other noise is Pauli.

## Quick start

```bash
git clone https://github.com/vishal1601-2005/magic-state-distillation-15to1
cd magic-state-distillation-15to1
pip install -r requirements.txt        # numpy, scipy, matplotlib, stim, pytest
python -m pytest -q                    # 60 tests, about 2.5 minutes
PYTHONPATH=. python scripts/floor_triples_T.py      # the 35 failing triples: coherent 1225/64, twirl 35/64
PYTHONPATH=. python scripts/t_geometry.py           # GF(2)^4 structure behind the factors 35 and 7
```

The paper is built with `cd paper && latexmk -pdf main.tex`. Figures are regenerated with `python paper/make_figures.py` from the repository root.

## Reproducing the results

Run from the repository root with `PYTHONPATH=.`. Times are for 2 CPU cores. Long runs checkpoint and resume: rerun the same command (or `bash scripts/resume_all.sh`) after an interruption.

| Result | Command | Time |
|---|---|---|
| c₂ = 32/75 | `scripts/reproduce_published_d3.py` | about 26 min |
| T-gate error: floor and first order | `scripts/published_coherent.py` | about 10 min |
| Twirl terms, T-gate error | `scripts/published_twirl.py`, `published_twirl_pqq_T.py` | about 15 min |
| Two-qubit error at θ = 0.02π, all faults | `scripts/published_zz_full.py` | about 1.5 h |
| Two-qubit twirl term | `scripts/published_twirl_pqq.py` | about 10 min |
| Angle scan | `scripts/published_zz_scan.py` | about 3 h per angle |
| Amplitude-level interference | `scripts/interference_T.py`, `interference_ZX.py` | about 15 min each |
| Hamming-code structure of the floor | `scripts/floor_macwilliams.py` | minutes |
| Insertion distances (Stim) | `scripts/insertion_distance.py <circuit>`, `one_fault_distance.py <circuit>` | seconds to minutes |
| CZ-compiled circuit, uniform noise | `bash scripts/resume_all.sh` | many hours |
| CZ circuit, si1000 weights | `NOISE=si1000 scripts/cz_t_study.py` | about 4 h |
| Combined errors: floor classes | `scripts/mixed_floor.py` | about 10 min |
| Combined errors: first-order classes | `scripts/first_order_classes.py` | about 35 min |
| Combined errors: exact first-order runs | `scripts/cz_combined_study.py` | about 4 h per point |
| Combined floor: exact 16-point grid, fit, held-out validation | `scripts/mixed_floor_grid.py`, `fit_floor_form.py`, `mixed_floor_validate.py` | a few minutes each |
| Combined floor from tagged amplitudes | `scripts/amp_floor_accum.py T3`, `T1Z2`, `Z4 0/2`, `Z4 1/2`, then `amp_floor_combine.py` | about 3 h in all |
| Calibration tolerances | `scripts/design_rule.py` | seconds |
| Mass-cutoff convergence | `scripts/eps_convergence.py`, `eps_convergence_faults.py` | minutes |
| Gate-to-gate angle variation | `scripts/gate_variation.py` | see script |
| Hou–Ravi comparison and real-T totals | `scripts/hou_ravi_ratio.py`, `realT_zz_total.py` | see scripts |

Each script's docstring states its inputs and the file in `results/` that it writes.

## Layout

| Path | Contents |
|---|---|
| `magic15/published.py` | Exact simulator for published Stim circuits with S gates replaced by T; GF(2) pair filter; si1000 weighting; optional tagging of reset branches for amplitude sums |
| `magic15/checkpoint.py` | Crash-safe resumable chunked sums |
| `magic15/injection.py`, `cultivation.py` | Circuit-level injection and a cultivation check built in this repository (Stim, state vector) |
| `magic15/distill.py`, `noisy.py`, `css.py` | Earlier 15-to-1 distillation studies: exact enumeration, Monte Carlo, CSS-code generalisations |
| `scripts/` | Reproduction scripts; `jobs.txt` and `resume_all.sh` restart long runs |
| `results/` | Outputs of the exact runs (JSON) |
| `paper/` | LaTeX source, figures and PDF |
| `testdata/` | Circuits generated with the authors' code (see below) |
| `tests/` | Test suite: c₂, the 35 triples, GF(2)⁴ geometry, agreement with Stim, checkpointing, floor and first-order laws |

## Validation

The simulator agrees with Stim on the S-proxy circuits for all 2444 single faults and 2500 random pairs (CX circuit) and all 3581 single faults and 800 random pairs (CZ circuit), with no mismatches. The noiseless real-T circuit is accepted with certainty and outputs the ideal state to machine precision. The mass cutoff does not change the results (`results/eps_convergence*.json`).

## Data availability

The code, the circuits and all result files are in this repository. An archived copy with a DOI is planned for the published version. The comparison values of Hou and Ravi were provided privately.

## Provenance and third-party material

The circuits in `testdata/` were generated with the code of Gidney, Shutty and Jones (<https://github.com/Strilanc/magic-state-cultivation>, Apache-2.0) and are redistributed unchanged under that licence; they are theirs, not part of this repository's original work. Exact reference values for comparison come from Wan and Zapirain (arXiv:2609.18922).

## Related work

C. Gidney, N. Shutty, C. Jones, arXiv:2409.17595 · K. H. Wan, A. Zapirain, arXiv:2609.18922 · T. Chan et al., arXiv:2609.17706 · J. Hines et al., arXiv:2603.18457 · Y. Hou, G. S. Ravi, arXiv:2610.15975 · B. Chase, F. Labib, arXiv:2604.27058 · R. Li et al. (SOFT), arXiv:2512.23037 · Balada Gaggioli and Mareček, arXiv:2611.24852. Full references are in the paper.

## Licence

MIT (see `LICENSE`). The circuit files in `testdata/` are Apache-2.0 (see `NOTICE`).

## Citation

```bibtex
@misc{thakur2026coherent,
  author = {Vishal H. Thakur},
  title  = {Coherent errors in magic-state cultivation: exact results at distance three and the limits of the Pauli twirl},
  year   = {2026},
  note   = {Code and paper: https://github.com/vishal1601-2005/magic-state-distillation-15to1}
}
```

Vishal H. Thakur, Department of Physics, Fergusson College, Pune, India.
