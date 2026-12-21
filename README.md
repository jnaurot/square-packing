# square_packing

Pack `n` congruent unit squares into the smallest possible square, with
rotation allowed.  For a given `n`, the program prints the side length of the
enclosing square and the position and angle of every unit square.

```
$ python -m square_packing 11
n = 11
side = 3.877083675...
lower bound (area) = 3.316624790355   grid upper bound = 4.0
status = valid packing at the published best-known side (optimality not certified here)
published best-known side = 3.877083590023   difference = +8.466e-08
method = published pose + L-BFGS polish
...
```

## What "smallest" means here

The exact optimum `s(n)` is **unknown for most n**.  This program always returns
a **valid packing**: every square is inside `[0, side]^2` and no two squares
overlap.  It reports three things so the result can be read correctly:

* an **upper bound**: the side of the packing it found;
* the **area lower bound** `sqrt(n)`;
* the **published best-known side**, when `n <= 1024`.

The packing is proved optimal only when the area bound is reached
(`side = sqrt(n)`, i.e. `n` is a perfect square).  For other `n` the side is a
valid upper bound, normally the best-known published value plus a small
numerical polishing error (typically below `1e-5`, and below `2e-4` for the
largest cases).  The program does not prove lower bounds.  A bundled
`improvements.json.gz` overlay adds newer exact witnesses and one constructed
record (`n = 962`) that beat the bundled Squares Project snapshot; see
[Records better than the bundled atlas](#records-better-than-the-bundled-atlas).

Touching is allowed.  Squares are represented by their centre `(x, y)` and
rotation angle `theta` in radians, counter-clockwise, reduced to
`(-pi/4, pi/4]`.

## Quick start

No Python packages are needed: only the standard library.  A C++17 compiler
(`g++`, `c++` or `clang++`) is optional and makes polishing about 25 times
faster; if it is missing, a pure-Python repair fallback is used.

```shell
python -m square_packing 5                 # side + placement in degrees
python -m square_packing 11 --json         # full JSON result (angles in degrees)
python -m square_packing 11 --json --radians
python -m square_packing 5 --side-only     # only the side length
python -m square_packing 17 --svg 17.svg   # also draw an SVG
python -m square_packing 325 --time 1      # one second of numerical polishing
python -m square_packing 17 --compact      # try to shrink below the seed side
python -m square_packing 27 --no-data --no-native   # closed-form families only
```

Python API:

```python
from square_packing import pack

sol = pack(11)                  # time_limit=2.0, use_data=True, compact=False
print(sol.side, sol.verified)   # 3.8770836... True
for x, y, theta in sol.squares:
    print(x, y, theta)          # radians
```

`pack()` returns a `Solution` with `side`, `squares` (`[x, y, angle]`, radians),
`method`, `credit`, `published_side`, `lower_bound`, `grid_side`, `optimal`,
`verified`, `check` and timing information.  `pack(n, time_limit=..., use_data=False,
compact=True)` works for any `n >= 1`; data seeds cover `n = 1..1024`.

## How it works

1. **Published seeds, `n <= 1024`.**  The bundled dataset has the best-known
   packing published by the Squares Project for each `n`.  Grid cases
   (`n = k^2`, `k^2-1`, `k^2-2`, and others) are generated exactly.  Other cases
   are stored as 16-bit quantized poses, which can overlap by up to about
   `side / 65535`.  The C++ optimiser removes this quantization error by
   minimizing a squared penetration penalty with L-BFGS, then applies a minimal
   uniform scaling repair.  The resulting side is valid and very close to the
   published side.  If `data/improvements.json.gz` has an entry for `n`, its
   verified exact placement is used directly instead of the quantized snapshot
   pose, and the bundled atlas side is kept as `published_side` for comparison.
2. **Closed-form families.**  Independently of the data, the program builds:
   * the grid, side `ceil(sqrt(n))`;
   * **Göbel strips**: side `a + 1 + sqrt(2)/2`, capacity
     `a(a+1) + 2 + b`, `b = 1 + floor((a-1) sqrt(2))`;
   * **Göbel squares**: side `a + 1 + b sqrt(2)/2`, capacity `2a(a+1) + b^2`,
     valid when `(a-1) sqrt(2) < b < (a+1) sqrt(2)`;
   * **L extensions**: a packing of side `s` gives a packing of side `s+1` with
     `floor(s+1) + floor(s)` extra squares (a row on top and a column on the
     right).

   Every family member with capacity at least `n` is built, surplus squares are
   dropped, and the smallest verified candidate wins.  This is the only stage
   used for `n > 1024` or with `--no-data`.
3. **Optional compaction (`--compact`).**  With the native optimiser, the
   current best packing is rescaled into a slightly smaller container and
   re-optimised repeatedly within the time budget.  Improvements are kept only
   if the repaired packing verifies.  This is a local method and cannot
   guarantee finding a better basin.
4. **Verification.**  Every candidate is checked with the separating-axis
   test specialised to unit squares.  For relative angle `phi`, the sum of
   half-extents on each edge normal is
   `u(phi) = 1/2 + (|cos(phi)| + |sin(phi)|)/2`; the penetration depth is
   `p = u(phi) - max_a |a . (c_i - c_j)|` over the four edge normals `a`.
   The packing is valid when all `p <= 1e-9` and every square is inside the
   container to `1e-9`.  A uniform scaling repair with a `1e-13` margin removes
   residual floating-point violations.

## Files

```
square_packing/
  cli.py            command line interface
  solver.py         pack(): seeds, families, polish, compaction, verification
  constructions.py  grid, Göbel strip, Göbel square, L extension
  geometry.py       separating-axis verifier, repair, helpers
  native.py         ctypes loader / on-demand compiler for the C++ optimiser
  native/opt.cpp    L-BFGS penalty optimiser
  data.py           reader for the bundled dataset and improvements overlay
  render.py         SVG output
  data/             poses.bin (1.8 MB), poses_index.json.gz, records.json.gz,
                    improvements.json.gz (newer exact witnesses + n=962 record)
tools/build_data.py rebuilds all data/ files (atlas plus improvements overlay)
tools/build_improvements.py rebuilds improvements.json.gz from cited witnesses
tests/              unittest suite
```

**Generated data files.**  The four files in `square_packing/data/` are not
stored in this git repository: `poses.bin`, `poses_index.json.gz`,
`records.json.gz` (together about 1.9 MB) and `improvements.json.gz`.
After cloning, run `python tools/build_data.py` once (it needs network access)
to create all four files.  The script creates the three atlas files and then
calls `tools/build_improvements.py` to rebuild `improvements.json.gz` from the
exact witness sources cited under [Data and attribution](#data-and-attribution).
The overlay holds the ten improved placements listed below.  You can also run
`python tools/build_improvements.py` alone after the atlas files exist.  Until
the data files exist, `pack()` uses only the closed-form constructions (same as
`--no-data`).

## Records better than the bundled atlas

`data/improvements.json.gz` stores 10 verified placements whose sides are
strictly below the bundled `squaremath.org` atlas snapshot:

| n | side | bundled side | improvement | source |
| ---: | ---: | ---: | ---: | --- |
| 962 | 31.503667604092 | 31.503667616020 | 1.19e-8 | L-border extension built here from the exact n=901 witness |
| 127 | 11.798204264379 | 11.800793726615 | 2.59e-3 | exact known-best witness, jlevy/squares (2026-12-16) |
| 271 | 16.945502780445 | 16.948940028371 | 3.44e-3 | exact known-best witness, jlevy/squares (2026-12-16) |
| 308 | 17.993248956824 | 17.995554047369 | 2.31e-3 | exact known-best witness, jlevy/squares (2026-12-16) |
| 292 | 17.589053943331 | 17.590016439230 | 9.62e-4 | exact known-best witness, jlevy/squares |
| 155 | 12.951440609832 | 12.952260944651 | 8.20e-4 | exact known-best witness, jlevy/squares |
| 232 | 15.758852775263 | 15.759531623540 | 6.79e-4 | exact known-best witness, jlevy/squares (2026-12-16) |
| 306 | 17.962897893542 | 17.963433717491 | 5.36e-4 | exact known-best witness, jlevy/squares (2026-12-16) |
| 211 | 14.993269684394 | 14.993549626299 | 2.80e-4 | exact known-best witness, jlevy/squares (2026-12-18) |
| 206 | 14.860133426996 | 14.860158663392 | 2.52e-5 | exact known-best witness, jlevy/squares |

The `n = 962` record is a new construction: the exact rational witness for
`n = 901` (side `305036676040921117/10^16 = 30.50366760409211`) is wrapped in
one L-border layer of `floor(31.5036) = 31` squares on top and
`floor(30.5036) = 30` squares on the right, giving 962 squares at side
`31.50366760409211`.  The bundled `n = 962` side is `1.19e-8` larger.  The
other nine entries are newer exact Witness/v2 certificates from
`jlevy/squares` (`packing/witnesses/known-best/`) that postdate the bundled
`squaremath.org` snapshot; their exact rational sides and credits are recorded
in each improvement entry.  All ten placements are re-checked by this
package's separating-axis verifier (`max overlap <= 2e-15`).

Use `pack(n)` for one of these `n` to get the improved side; `sol.published_side`
is the bundled atlas side, while `sol.best_known_side` is the improved table
side.  Example:

```shell
python -m square_packing 962 --side-only   # 31.503667604092
python -m square_packing 271 --side-only   # 16.945502780445
```

### n = 271 experiment (2026-12-21)

A 15-minute search on `n = 271` found no improvement over the published
best-known side `16.945502780445282...` (Joost de Winter, 2026-12-16).  The
experiment ran 151 multi-start and perturbation runs plus 2,073 fixed-side
trials.  All valid results had the published side or a larger side.  An exact
rational check of the published witness passed with zero overlap and zero
boundary violation.  See `experiments/n271/REPORT.md` for the commands,
results, logs, and saved placements.

## Limitations

* Exact optimality is not proved for general `n`.  Perfect squares are settled
  by the area bound; for example `s(5) = 2 + sqrt(2)/2` and
  `s(10) = 3 + sqrt(2)/2` are proved in the literature, but this program does
  not certify them.
* For `n <= 1024`, the program depends on the bundled published best-known
  packings and the `improvements.json.gz` overlay.  The published side itself
  is only the best known, not always the proven optimum.  The overlay is a
  snapshot of newer exact witnesses plus the constructed `n = 962` record; it
  is not an exhaustive live-catalogue check.
* Quantized seeds are polished locally; the returned side can exceed the
  published side by up to about `2e-4` for large `n` when the default time is
  short.  The returned placement is still valid within `1e-9`.
* For `n > 1024`, or with `--no-data`, only the closed-form families and the
  optional local compaction are available.  The gap to the best known can be
  noticeable for irregular cases.
* Compaction is local and does not use random restarts or simulated annealing.

## Data and attribution

The bundled `n = 1..1024` packings, side lengths and credits come from the pose
bundle published by **The Squares Project**:

* Joshua Levy, the squares project, <https://github.com/jlevy/squares>
* <https://squaremath.org/atlas-data/> (`meta.json`, `poses-1-324.bin`,
  `poses-325-1024.bin`)
* Data licence: Creative Commons Attribution 4.0 International (CC BY 4.0).

Each record keeps its original `credit` string; use `--json` or the
`Solution.credit` field to see the packer(s) for a given `n`.  The quantized
pose bundle stores the published drawings as facts; the original drawings
remain the work of their authors.  Closed-form constructions in
`constructions.py` follow the published Göbel strip, Göbel square and
L-extension families.  Our source code is MIT licensed (see `LICENSE`).

Additional exact sources used by `data/improvements.json.gz`:

* Squares Project exact rational witnesses in the public `squaremath-org`
  bucket (`squaremath/corpus/n-325-1024/witnesses/v1/`), including the
  `n = 901` witness (`n-0901.yaml`) used to build the new `n = 962` record;
* `jlevy/squares` known-best exact Witness/v2 certificates
  (`packing/witnesses/known-best/`), MIT licensed, for the nine newer
  `n <= 324` entries.

Rebuild all data files (needs network access):

```shell
python tools/build_data.py
```

This downloads the atlas and the cited witnesses, checks every rebuilt
improvement placement with the separating-axis verifier, and writes all four
files in `square_packing/data/`.  To rebuild only the improvements overlay
after the atlas exists, run:

```shell
python tools/build_improvements.py
```
