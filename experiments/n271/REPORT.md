# Experiment report: n = 271 unit squares

- Date: 2026-12-21
- Repository revision: `9dbca7ae84d39fa5d1cec4e602df172800f66e32`
- Budget: 15 minutes
- Classification: **No improvement over the checked published baseline**
- Changes to the package solver: none. New files are only under `experiments/n271/`.

## 1. Target and baseline

Current published best-known packing:

- `n = 271`
- Status: open, not proved optimal.
- Verified lower bound: `16.66826577` (counting bound, de Winter 2026-12-18).
- Published best-known exact side:
  `8472751390222641041146468491384492289594312809865760659442870675887355338129/500000000000000000000000000000000000000000000000000000000000000000000000000`
  = `16.945502780445282082292936982768984579188625619731521318885741351774710676258...`
- Source: `jlevy/squares`, `packing/frontier/n-271.md` and
  `packing/witnesses/known-best/n-271.yaml`.
  URL: `https://github.com/jlevy/squares/blob/main/packing/frontier/n-271.md`
  and `https://github.com/jlevy/squares/blob/main/packing/witnesses/known-best/n-271.yaml`
- Found by Joost de Winter, published 2026-12-16. Frontier reviewed
  2026-12-19. Files retrieved 2026-12-21.
- Exact witness copied to `published/n-271.yaml`; frontier text copied to
  `published/frontier-n-271.md`.

Bundled data comparison:

- `square_packing/data/` files are present. The improvements overlay contains
  `n = 271`, with float side `16.94550278044528`, matching the current
  published witness. It is not stronger than the external baseline.
- The older bundled atlas snapshot had side `16.948940028371126`, which is
  `0.003437247925843918` larger (`2.0284e-4` relative).

Independent check of the published witness:

- `independent_verify.py` checked all 271 rational centre-basis squares with
  exact `Fraction` arithmetic.
- All bases are exactly orthonormal. Maximum overlap = `0/1`. Maximum boundary
  violation = `0/1`. The witness is valid with zero tolerance.
- The lower bound leaves a gap of `0.277237010445282`.

## 2. Reproducible baseline

Commands used (from the repository root):

```shell
python3 -m square_packing 271 --json --radians > experiments/n271/baseline_default.json
python3 -m square_packing 271 --compact --time 15 --json --radians > experiments/n271/baseline_compact.json
```

| Run | Side (Python float) | Method | Time | Repo verifier | Independent Decimal verifier |
| --- | ---: | --- | ---: | --- | --- |
| Default | `16.94550278044528` | known-best exact witness | 0.016 s | OK; max overlap `1.998e-15`, boundary `0`, tol `1e-9`, 910 close pairs | OK; max overlap `2.007e-15`, boundary `0`, 36,585 pairs |
| `--compact --time 15` | `16.94550278044528` | known-best exact witness | 2.741 s | OK; same side and violations | OK; max overlap `2.007e-15`, boundary `0`, 36,585 pairs |

The binary64 side `16.94550278044528` is `-9.50e-16` from the exact rational
side. This is rounding, not an improvement. Both baseline runs kept the same
valid placement; compaction did not shrink it.

The 15 existing unit tests passed before the experiment. Package code was not
changed.

## 3. Search

Two experiment-only drivers used the repository's native optimiser without
changing `square_packing/`.

### 3.1 Multi-start, perturbation, and group search

Script: `search_n271.py`. Command:

```shell
python3 experiments/n271/search_n271.py --budget 780 --per-run 45
```

- 151 runs, 777.04 s wall time, all 151 returned valid placements.
- Methods:
  - 2 unperturbed baseline compactions with 2000 and 4000 iterations;
  - 2 alternative seeds: older quantized atlas pose and 17x17 grid;
  - 4 global rescale-plus-noise starts;
  - 3 independent position/angle perturbation starts;
  - 3 rigid rotations of selected interior groups;
  - 2 rigid translations of selected interior groups;
  - 2 combined rescale-plus-group starts;
  - 133 additional deterministic random group rearrangements.
- Every run saved its RNG seed, parameters, timing, verification, and placement.
- No run beat the baseline. The closest runs were the unperturbed compactions
  at `16.945502780447008` (`+1.726e-12`, i.e. slightly worse than the float
  baseline). The best non-baseline perturbed run was `16.945581499749746`
  (`+7.872e-5`).
- Runs usually converged back to the same local basin and stopped before their
  45 s allowance; total search wall time reached the 780 s queue budget.

### 3.2 Targeted fixed-side feasibility search

Script: `targeted_fixed_search.py`. Command:

```shell
python3 experiments/n271/targeted_fixed_search.py --budget 420 --max-iter 4000
```

- 2,073 trials, 419.60 s wall time, run concurrently on the second vCPU.
- Direct calls to the exported `sqp_optimize` at sides
  `baseline - delta`, with `delta` from `1e-3` down to `1e-7`.
- Starts: rescale plus noise, rigid spatial-group rotations, and random small
  group displacements. Every trial seed and parameter set is in
  `targeted_log.jsonl`.
- 0 trials produced a feasible packing at the target side. 0 trials produced a
  meaningful improvement after uniform repair.
- Lowest energy found: `9.786e-15` at `delta = 1e-7` (no feasible target).
- Closest repaired side: `16.94550314305604`, which is `+3.626e-7` worse than
  the baseline.

### 3.3 Compute resources

- 2 vCPUs, Intel Xeon E-2386G @ 3.50 GHz, 3.8 GiB RAM.
- Linux x86_64, Python 3.12.3, g++ 13.3.0.
- Main search and targeted search overlapped: union wall time about 777 s
  (about 13.0 minutes), plus short baseline runs. Total CPU time was
  approximately 20 CPU-minutes across two cores.

## 4. Verification and numerical limits

Independent verifier: `independent_verify.py` (does not import
`square_packing.geometry`).

- Exact rational witness path: `fractions.Fraction` SAT and vertex
  containment, zero tolerance.
- Float placement path: 60-digit `Decimal` arithmetic with Taylor-series
  sine/cosine; binary64 inputs are converted exactly. It checks all 36,585
  square pairs, not only nearby pairs.
- Repository tolerance is `1e-9` (SAT overlap and boundary).
- The published exact witness passes with zero violation. The float baseline
  passes with maximum overlap `2.007e-15`. Neither search found a candidate
  below the baseline by more than measurement noise.
- No candidate was found with a side below the exact published baseline by
  `1e-9` or more, so no candidate record verification step was triggered.

## 5. Final classification and advice

**Classification: no improvement.**

The best valid result found is the published baseline itself:
`16.94550278044528` (binary64) / `16.945502780445282...` (exact).
Absolute difference from the external baseline: `0`. Relative difference: `0`.

This is not a world-record claim. For `n = 271`, the optimum is not proved, so
a better packing may still exist. The exact witness is tight under small
perturbations, and local L-BFGS repeatedly returned to the same basin. The
next useful experiments are:

1. Use a larger structural change, such as a different pinwheel topology or a
   new constructive family, instead of small local perturbations.
2. Give a basin-hopping or simulated-annealing search hours rather than minutes.
3. Require an exact rational or interval certificate before submitting any
   candidate that improves the published side, because improvements near
   `1e-9` are within floating-point uncertainty.
4. Submission would go to the `jlevy/squares` / Squares Project maintainers
   with the placement, exact side, and independent verification replay.

## 6. Saved files

All paths are relative to the repository root.  The GitHub copy includes the
three scripts, this report, both stdout logs, the compact summaries, the
verification results, the baseline/best placements, and the frontier text.
The large intermediate files (`runs/`, `search_log.jsonl`, `targeted_log.jsonl`,
`search_summary.json`, and the 220 KB witness copy `published/n-271.yaml`) stay
in the local workspace; the scripts and the cited witness URL regenerate them.

- Published target and provenance:
  - `experiments/n271/published/n-271.yaml`
  - `experiments/n271/published/frontier-n-271.md`
- Baselines and best valid placement:
  - `experiments/n271/baseline_default.json`
  - `experiments/n271/baseline_compact.json`
  - `experiments/n271/best_valid.json`
- Verification results:
  - `experiments/n271/verification_baseline.json`
  - `experiments/n271/verification_baseline_compact.json`
- Search code, logs, and summaries:
  - `experiments/n271/search_n271.py`
  - `experiments/n271/targeted_fixed_search.py`
  - `experiments/n271/independent_verify.py`
  - `experiments/n271/search_log.jsonl`
  - `experiments/n271/search_summary.json`
  - `experiments/n271/search_stdout.log`
  - `experiments/n271/targeted_log.jsonl`
  - `experiments/n271/targeted_summary.json`
  - `experiments/n271/targeted_stdout.log`
  - `experiments/n271/runs/` (151 full run records)
