"""Command line interface: python -m square_packing N [options]."""
from __future__ import annotations

import argparse
import json
import sys

from .render import save_svg
from .solver import pack


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="square_packing",
        description="Pack n unit squares (rotation allowed) into a small square. "
                    "Prints the side length and the placement of every square.",
    )
    ap.add_argument("n", type=int, help="number of unit squares")
    ap.add_argument("--time", type=float, default=2.0, metavar="SEC",
                    help="time budget in seconds for polishing/shrinking (default: 2)")
    ap.add_argument("--compact", action="store_true",
                    help="use the time budget to try to shrink below the seed side")
    ap.add_argument("--no-data", action="store_true",
                    help="ignore the bundled best-known packings; use constructions and search only")
    ap.add_argument("--no-native", action="store_true",
                    help="do not load or compile the C++ optimiser")
    ap.add_argument("--json", action="store_true", help="print a JSON object")
    ap.add_argument("--svg", metavar="FILE", help="write an SVG drawing")
    ap.add_argument("--radians", action="store_true", help="print angles in radians (default: degrees)")
    ap.add_argument("--side-only", action="store_true", help="print only the side length")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args(argv)

    if args.n < 1:
        ap.error("n must be >= 1")

    sol = pack(
        args.n, time_limit=args.time, use_data=not args.no_data,
        use_native=not args.no_native, compact=args.compact, verbose=args.verbose,
    )

    if args.svg:
        save_svg(args.svg, sol.side, sol.squares, title=f"n={sol.n}  side={sol.side:.6f}")

    if args.side_only:
        print(f"{sol.side:.12f}")
        return 0

    if args.json:
        json.dump(sol.to_dict(degrees=not args.radians), sys.stdout, indent=1)
        sys.stdout.write("\n")
        return 0

    unit = "rad" if args.radians else "deg"
    print(f"n = {sol.n}")
    print(f"side = {sol.side:.12f}")
    print(f"lower bound (area) = {sol.lower_bound:.12f}   grid upper bound = {sol.grid_side:.1f}")
    if sol.optimal:
        state = "PROVED OPTIMAL by the area bound (side^2 == n)"
    elif sol.published_side is not None and sol.side < sol.published_side - 1e-9:
        state = "valid packing BEATS the bundled published best-known side (optimality not certified here)"
    elif sol.published_side is not None and abs(sol.side - sol.published_side) <= 1e-3:
        state = "valid packing at the published best-known side (optimality not certified here)"
    else:
        state = "valid packing found (optimality not certified here)"
    print(f"status = {state}")
    if sol.published_side is not None:
        print(f"published best-known side = {sol.published_side:.12f}   "
              f"difference = {sol.side - sol.published_side:+.3e}")
    if sol.best_known_side is not None and sol.published_side is not None \
            and abs(sol.best_known_side - sol.published_side) > 1e-12:
        print(f"current best-known side = {sol.best_known_side:.12f}")
    print(f"method = {sol.method}")
    if sol.exact:
        print(f"exact side = {sol.exact}")
    if sol.source:
        print(f"source = {sol.source}")
    if sol.credit:
        print(f"credit = {sol.credit}")
    chk = sol.check
    if chk:
        print(f"verification = {'OK' if sol.verified else 'FAILED'}  "
              f"(max overlap {chk.max_penetration:.2e}, max outside {chk.max_boundary:.2e}, "
              f"tolerance {chk.tolerance:.0e}, {chk.pairs_checked} close pairs)")
    print(f"elapsed = {sol.elapsed:.3f} s")
    for n in sol.notes:
        print(f"note: {n}")
    print(f"# id  x_center  y_center  angle({unit})")
    for i, (x, y, t) in enumerate(sol.as_list(degrees=not args.radians)):
        print(f"{i + 1:5d}  {x:.12f}  {y:.12f}  {t:.12f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
