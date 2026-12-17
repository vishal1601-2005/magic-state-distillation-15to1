# magic15: exact coherent-error studies of magic-state cultivation

[Paper (PDF)](paper/main.pdf) · [Technical note](NOTE.md) · [Detailed lab notes](docs/LAB_NOTES.md) · MIT licence

Pauli-twirled noise models are how magic-state protocols are normally simulated. Real gates are miscalibrated coherently, and the two give different logical error rates. This repository computes the difference **exactly**, with no sampling, for the distance-3 magic-state cultivation circuit of Gidney, Shutty and Jones with a **real T gate**.

The simulator branches the state vector over every measurement outcome and restricts the sum to the fault sets that can reach an accepted outcome. Without coherent error it reproduces the published second-order coefficient 32/75 (Wan and Zapirain, arXiv:2609.18922).


**Newer results.** The d=3 T-gate floor has an exact closed form to all orders in the angle, from the Hamming-code structure of the undetected insertion sets (`scripts/floor_macwilliams.py`), and the combined T-gate plus two-qubit error is not additive; `scripts/design_rule.py` gives joint calibration tolerances (e.g. delta <= 0.029 rad or theta <= 0.019 pi alone, and a smaller joint region, for coherent error <= 10% of c2 p^2 at p = 1e-3). The d=3 floor is exactly the output error of 15-to-1 distillation with coherently rotated inputs, extends to the [[2^m-1,1,3]] Reed-Muller family (exact/twirl = number of lines of PG(m-1,2): 7, 35, 155) and to gate-dependent angles (`scripts/rm_family.py`): the coherent enhancement is 1+18x^2+16x^3 for a systematic fraction x of the squared error, so random gate-to-gate spread behaves like the twirl. See `NOTE.md` and the paper.

## What it finds

| | Result |
|---|---|
| Ideal circuit | logical error `32/75 · p²`; no accepted single-fault logical errors |
| T-gate rotation error δ | floor at p = 0 is `(1225/64) δ⁶`; the Pauli twirl gives `(35/64) δ⁶`, **35× too low** |
| T-gate error, term linear in p | scales as δ⁴; the exact coefficient is **exactly 7×** the twirl's for each of the 107 contributing faults |
| Where 35 and 7 come from | the 15 T-gate Z signatures are the 15 nonzero vectors of GF(2)⁴: 35 zero-sum triples, 7 pairs summing to a given vector |
| Two-qubit over-rotation θ | floor ∝ θ⁸, linear-in-p term ∝ θ⁴; exact is about 1.9 to 2.4× the twirl on average, per fault from 0 to 7.7 |
| Both errors together | the floor is **not additive**: at δ = 0.02, θ = 0.02π it is about 50× the sum of the two separate floors, because mixed insertion sets (1 T + 2 two-qubit) fail; the linear-in-p term is 40 % above additive |
| Hardware-style weights (si1000) | the exact/twirl ratio is unchanged to 2 % (1.85 against 1.88 with uniform weights) |
| T-gate error at d = 5 | from Clifford signatures: floor ∝ δ¹⁰ (1241 minimal sets, so exact/twirl ≤ 1241), linear-in-p term ∝ δ⁸; exponents and upper bounds, not rates |

<p align="center">
<img src="docs/img/fig_T_gate.png" width="88%" alt="T-gate rotation error: floor and linear-in-p coefficient, exact versus Pauli twirl">
</p>

The exponents follow from the smallest Pauli-insertion sets that cause an undetected logical error. The constants follow from an amplitude-level decomposition: a coherent error adds the amplitudes of all failing configurations within a measurement record, while the twirl adds their probabilities. For the combined error the floor is `Σ_records |c₃₀δ³ + c₁₂δθ² + c₀₄θ⁴|²` and the linear-in-p term is a quadratic form in `(δ², δθ, θ²)`; both reproduce the exact runs, and one prediction was fixed before the run it was tested against (1.1 % agreement). Details, limits and related work are in the [paper](paper/main.pdf).

<p align="center">
<img src="docs/img/fig_two_qubit.png" width="88%" alt="Two-qubit over-rotation: floor and linear-in-p coefficient">
</p>

**Scope.** One code distance (d = 3), the same angle at every gate of a given type, and Pauli noise otherwise. Real-T results at d = 5 need a non-Clifford simulation at a scale not available here; only Clifford-proxy insertion distances are provided for d = 5, and they are not claims about the real-T circuit. The two-qubit results on the CZ-compiled circuit were run at one or two angles.

## Quick start

```bash
git clone https://github.com/vishal1601-2005/magic-state-distillation-15to1
cd magic-state-distillation-15to1
pip install -r requirements.txt        # numpy, scipy, matplotlib, stim, pytest
python -m pytest -q                    # about 2 minutes
PYTHONPATH=. python scripts/floor_triples_T.py      # the 35 failing triples: coherent 1225/64, twirl 35/64
PYTHONPATH=. python scripts/t_geometry.py           # GF(2)^4 structure behind the factors 35 and 7
```

## Reproducing the results

Run from the repository root with `PYTHONPATH=.`. Times are for 2 CPU cores. Long runs checkpoint after each chunk, and rerunning the same command (or `bash scripts/resume_all.sh`) resumes after an interruption.

| Result | Command | Time |
|---|---|---|
| 32/75 | `python scripts/reproduce_published_d3.py` | about 26 min |
| T-gate error: floor and first order | `python scripts/published_coherent.py` | about 10 min |
| Twirl terms, T-gate error | `python scripts/published_twirl.py`, `published_twirl_pqq_T.py` | about 15 min |
| Two-qubit error at θ = 0.02π, all faults | `python scripts/published_zz_full.py` | about 1.5 h |
| Two-qubit twirl term | `python scripts/published_twirl_pqq.py` | about 10 min |
| Angle scan | `python scripts/published_zz_scan.py` | about 3 h per angle |
| Amplitude-level interference | `python scripts/interference_T.py`, `interference_ZX.py` | about 15 min each |
| Insertion distances (Stim) | `python scripts/insertion_distance.py <circuit>`, `one_fault_distance.py <circuit>` | seconds to minutes |
| CZ-compiled circuit, uniform noise | `bash scripts/resume_all.sh` | many hours |
| CZ circuit, si1000 weights | `NOISE=si1000 PYTHONPATH=. python scripts/cz_t_study.py` | about 4 h |
| T-gate error at d = 3 and 5, signature level (no state vector) | `python scripts/signature_counts_T.py testdata/cz/gidney_cz_d5_si1000_p0.001_Yproxy.stim` | about 2 min |
| Both errors together: floor classes | `PYTHONPATH=. python scripts/mixed_floor.py` | about 10 min |
| Both errors together: first-order classes | `PYTHONPATH=. python scripts/first_order_classes.py` | about 35 min |
| Both errors together: exact first-order runs | `PYTHONPATH=. python scripts/cz_combined_study.py` | about 4 h per point |

## Layout

| Path | Contents |
|---|---|
| `magic15/published.py` | Exact simulator for published Stim circuits with S gates replaced by T; GF(2) pair filter; si1000 weighting |
| `magic15/checkpoint.py` | Crash-safe resumable chunked sums |
| `magic15/injection.py`, `cultivation.py` | Circuit-level injection and a cultivation check built in this repository (Stim, state vector) |
| `magic15/distill.py`, `noisy.py`, `css.py` | Earlier 15-to-1 distillation studies: exact enumeration, Monte Carlo, CSS-code generalisations |
| `scripts/` | Reproduction scripts and their stored outputs; `jobs.txt` and `resume_all.sh` restart long runs |
| `results/` | Outputs of the exact runs |
| `paper/` | LaTeX source, figures and PDF |
| `testdata/` | Circuits generated with the authors' code (see below) |
| `tests/` | Test suite: 32/75, the 35 triples, GF(2)⁴ geometry, Stim agreement, checkpointing, floor and first-order laws |

## Validation

The simulator agrees with Stim on the S-proxy circuits for all 2444 single faults and 2500 random pairs (CX circuit) and all 3581 single faults and 800 random pairs (CZ circuit), with no mismatches. The noiseless real-T circuit is accepted with certainty and outputs the ideal state to machine precision. Randomly drawn fault sets excluded by the GF(2) filter contribute zero.

## Provenance and third-party material

The circuits in `testdata/` were generated with the code of Gidney, Shutty and Jones (<https://github.com/Strilanc/magic-state-cultivation>, Apache-2.0) and are redistributed unchanged under that licence; they are theirs, not part of this repository's original work. Exact reference values used for comparison come from Wan and Zapirain (arXiv:2609.18922).

## Related work

C. Gidney, N. Shutty, C. Jones, arXiv:2409.17595 · K. H. Wan, A. Zapirain, arXiv:2609.18922 · T. Chan et al., arXiv:2609.17706 · J. Hines et al., arXiv:2603.18457 · Y. Hou, G. S. Ravi, arXiv:2610.15975 · B. Chase, F. Labib, arXiv:2604.27058 · R. Li et al. (SOFT), arXiv:2512.23037. Full references are in the paper.

## License

MIT (see `LICENSE`). The circuit files in `testdata/` are Apache-2.0 (see `NOTICE`).

## Citation

```bibtex
@misc{thakur2026coherent,
  author = {Vishal H. Thakur},
  title  = {Coherent rotation errors in magic-state cultivation: exact scaling and the limits of Pauli twirling at distance three},
  year   = {2026},
  note   = {Code and paper: https://github.com/vishal1601-2005/magic-state-distillation-15to1}
}
```

Vishal H. Thakur, Department of Physics, Fergusson College, Pune, India.
