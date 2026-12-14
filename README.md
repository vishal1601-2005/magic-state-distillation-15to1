# magic15 — exact studies of magic-state distillation and cultivation

[Technical note (draft)](NOTE.md) · [Detailed notes](docs/LAB_NOTES.md)

Exact, tested simulations of magic-state preparation at the protocol and circuit level, built around two questions:

1. Can a published cultivation result be reproduced independently with an exact (non-sampled) calculation?
2. How do **coherent** gate errors, which Pauli-twirled models usually replace with stochastic noise, change the logical error of distance-3 magic-state cultivation?

## Main results

All results are for the distance-3 "inject + cultivate" circuit of Gidney, Shutty and Jones with **real T gates**, uniform depolarising noise *p* and logical error per accepted shot, computed exactly (state vector with every measurement outcome branched; no Monte Carlo).

| Result | Value |
|---|---|
| Leading coefficient of the logical error, summed over all fault pairs | **32/75 · p²** (matches Wan & Zapirain, arXiv:2609.18922) |
| First-order coefficient of the ideal circuit | 0 (fault distance 2) |
| T-gate rotation error δ: floor at *p* = 0 / first-order term | ∝ δ⁶ / ∝ δ⁴ |
| Two-qubit over-rotation θ: floor / first-order term | ∝ θ⁸ / ∝ θ⁴ |
| Exact ÷ Pauli-twirl first-order coefficient, T-gate error | **exactly 7** for every contributing fault |
| Exact ÷ Pauli-twirl first-order coefficient, two-qubit error | 2.4 on average; per fault from 0 to 7.7 |
| Pauli-twirl floor vs exact floor, T-gate error | twirl 35× too low (leading order) |
| Two-qubit angle tolerance at *p* = 10⁻³ (coherent term < 10 % of ideal error) | θ ≲ 0.053 rad |

The exponents follow from the smallest Pauli-insertion sets that cause an undetected logical error, which Stim can search for (`scripts/insertion_distance.py`, `scripts/one_fault_distance.py`). The constant factors are explained by an amplitude-level decomposition: coherent errors add the amplitudes of failing configurations within a measurement record, the twirl adds their probabilities. See [NOTE.md](NOTE.md) for the method, related work and limits.

**Scope.** One code distance (d = 3), uniform error angles, Pauli noise otherwise. Results for d = 5 with real T gates need a non-Clifford backend at a scale not available here; only Clifford-proxy insertion distances are provided for d = 5 and they are not claims about the real-T circuit.

## Installation

```bash
git clone <this repository>
cd <this repository>
pip install -r requirements.txt     # numpy, scipy, matplotlib, stim, pytest
python -m pytest -q                 # about 70 s
```

## Repository layout

| Path | Contents |
|---|---|
| `magic15/distill.py`, `noisy.py`, `css.py` | 15-to-1 distillation: exact enumeration, Monte Carlo, multi-round costs, noisy-Clifford toy model, CSS-code generalisations |
| `magic15/injection.py` | Circuit-level injection of \|T⟩ into the distance-3 colour code (Stim) |
| `magic15/cultivation.py` | Cultivation check built from this repository's own circuit (state vector) |
| `magic15/published.py` | Exact simulator for published Stim circuits with S gates replaced by T; GF(2) pair filter |
| `magic15/checkpoint.py` | Crash-safe resumable chunked sums |
| `scripts/` | Reproduction scripts and their stored outputs (`*.json`); `jobs.txt` and `resume_all.sh` restart long runs |
| `testdata/` | Published circuits generated with the authors' code (see Provenance) |
| `results/` | Larger outputs of the exact runs |
| `tests/` | Test suite |
| `NOTE.md`, `docs/LAB_NOTES.md` | Technical note (draft); chronological notes with derivations and corrections |

## Reproducing the main results

Run from the repository root with `PYTHONPATH=.`. Times are for 2 CPU cores.

| Step | Command | Time |
|---|---|---|
| Reproduce 32/75 | `python scripts/reproduce_published_d3.py` | about 26 min |
| T-gate error: floor and first order | `python scripts/published_coherent.py` | about 10 min |
| Twirl terms for the T-gate error | `python scripts/published_twirl.py`, `published_twirl_pqq_T.py` | about 15 min |
| Two-qubit error, θ = 0.02π, all faults | `python scripts/published_zz_full.py` | about 1.5 h |
| Two-qubit twirl term | `python scripts/published_twirl_pqq.py` | about 10 min |
| Angle scan | `python scripts/published_zz_scan.py` | about 3 h per angle |
| Interference decomposition | `python scripts/interference_T.py`, `interference_ZX.py` | about 15 min each |
| Insertion distances | `python scripts/insertion_distance.py <circuit>`, `one_fault_distance.py <circuit>` | seconds to minutes |
| CZ-gate circuit (real T) | `bash scripts/resume_all.sh` | many hours, resumable |
| First-order law for both errors (amplitude classes) | `PYTHONPATH=. python scripts/first_order_classes.py` | about 35 min, resumable |
| T-gate and two-qubit errors together (CZ, si1000) | `PYTHONPATH=. python scripts/cz_combined_study.py` and `python scripts/mixed_floor.py` | about 4 h, resumable |
| CZ circuit, si1000 weights (`NOISE=si1000`) | `NOISE=si1000 PYTHONPATH=. python scripts/cz_t_study.py` | about 4 h, resumable |

Long runs checkpoint after each chunk; rerunning the same command (or `scripts/resume_all.sh`) resumes after an interruption.

## Provenance and third-party material

The circuits in `testdata/` were generated with the code of Gidney, Shutty and Jones (<https://github.com/Strilanc/magic-state-cultivation>, Apache-2.0) and are redistributed unchanged under that licence; they are theirs, not part of this repository's original work. Exact reference values used for comparison come from Wan and Zapirain (arXiv:2609.18922).

## References

- C. Gidney, N. Shutty, C. Jones, *Magic state cultivation: growing T states as cheap as CNOT gates*, arXiv:2409.17595.
- S. Bravyi, A. Kitaev, *Universal quantum computation with ideal Clifford gates and noisy ancillas*, Phys. Rev. A 71, 022316 (2005).
- Wan, Zapirain, *Exact logical error rates for magic state cultivation*, arXiv:2609.18922.
- Hines et al., coherent errors in S-proxy cultivation, arXiv:2603.18457.
- *QuasiStim*, arXiv:2610.15975.
- Chan et al., *Diagnosing and restoring the degraded fault distance of magic state cultivation*, arXiv:2609.17706.
- *Clifft: fast exact simulation of near-Clifford quantum circuits*, arXiv:2604.27058.

## License

MIT (see `LICENSE`). The circuit files in `testdata/` are Apache-2.0 (see `NOTICE`).

## Citation

If you use this code, please cite the repository (title, author, year, URL) and the technical note once it is public.
