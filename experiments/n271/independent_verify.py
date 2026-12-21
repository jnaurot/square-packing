#!/usr/bin/env python3
"""Independent verifier for the n=271 experiment.

Two paths:
  --witness FILE   exact rational SAT/containment check of Witness/v2 YAML.
  --json FILE      high-precision (Decimal) SAT/containment check of a
                   solver JSON placement (squares in radians).

This script does not import square_packing.geometry.
"""
from __future__ import annotations

import argparse
import json
import re
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

PI_STR = (
    "3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679"
)


def _parser():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", help="Witness/v2 YAML file")
    ap.add_argument("--json", dest="json_path", help="solver JSON placement")
    ap.add_argument("--out", help="write report JSON here")
    ap.add_argument("--precision", type=int, default=60, help="Decimal digits (default 60)")
    return ap


def parse_witness(path: str):
    text = Path(path).read_text(encoding="utf-8")
    m = re.search(r"^  side: ([0-9]+/[0-9]+)\s*$", text, re.M)
    if not m:
        raise ValueError("witness side not found")
    side = Fraction(m.group(1))
    start = text.index("  squares:")
    end = text.find("\n  claim:", start)
    if end < 0:
        end = len(text)
    body = text[start:end]
    blocks = re.split(r"(?m)^  - id: ", body)[1:]
    squares = [_parse_square_block(block) for block in blocks]
    return side, squares


def _parse_square_block(block: str):
    # Remove comment/label lines; list numeric fractions in order.
    nums = [Fraction(x) for x in re.findall(r"-\s+'?(-?[0-9]+(?:/[0-9]+)?)'?\s*$", block, re.M)]
    if len(nums) != 4:
        raise ValueError(f"expected 4 fractions (center + one basis vector) in square block, got {len(nums)}")
    # Witness/v2 center-basis: a unit square is fixed by its center and one
    # unit edge vector b1.  The perpendicular edge vector is R90(b1).
    cx, cy, b1x, b1y = nums
    return (cx, cy, b1x, b1y, -b1y, b1x)


def verify_witness_exact(path: str) -> dict:
    side, raw = parse_witness(path)
    squares = []
    for vals in raw:
        cx, cy, b1x, b1y, b2x, b2y = vals
        # Verify that the basis is an exact orthonormal unit basis.
        n1 = b1x * b1x + b1y * b1y
        n2 = b2x * b2x + b2y * b2y
        dot = b1x * b2x + b1y * b2y
        if n1 != 1 or n2 != 1 or dot != 0:
            raise ValueError(f"non-orthonormal basis: n1={n1}, n2={n2}, dot={dot}")
        squares.append((cx, cy, b1x, b1y, b2x, b2y))
    if len(squares) not in (271,):
        raise ValueError(f"expected 271 squares, got {len(squares)}")

    max_bnd = Fraction(0)
    max_bnd_idx = None
    for idx, (cx, cy, b1x, b1y, b2x, b2y) in enumerate(squares):
        xs = [cx + (sx * b1x + sy * b2x) / 2 for sx in (-1, 1) for sy in (-1, 1)]
        ys = [cy + (sx * b1y + sy * b2y) / 2 for sx in (-1, 1) for sy in (-1, 1)]
        v = max(-min(xs), max(xs) - side, -min(ys), max(ys) - side, Fraction(0))
        if v > max_bnd:
            max_bnd, max_bnd_idx = v, idx + 1

    max_pen = Fraction(0)
    max_pen_pair = None
    for i in range(len(squares)):
        ci_x, ci_y, i1x, i1y, i2x, i2y = squares[i]
        for j in range(i + 1, len(squares)):
            cj_x, cj_y, j1x, j1y, j2x, j2y = squares[j]
            dx = ci_x - cj_x
            dy = ci_y - cj_y
            axes = ((i1x, i1y), (i2x, i2y), (j1x, j1y), (j2x, j2y))
            pair_p = None
            for ax, ay in axes:
                m = abs(dx * ax + dy * ay)
                hi = (abs(i1x * ax + i1y * ay) + abs(i2x * ax + i2y * ay)) / 2
                hj = (abs(j1x * ax + j1y * ay) + abs(j2x * ax + j2y * ay)) / 2
                p = hi + hj - m  # overlap on this axis
                if pair_p is None or p < pair_p:
                    pair_p = p  # SAT depth: smallest overlap over all axes
            if pair_p > max_pen:
                max_pen, max_pen_pair = pair_p, [i + 1, j + 1]

    return {
        "method": "exact rational SAT and vertex containment (fractions.Fraction)",
        "source": str(path),
        "n": len(squares),
        "side_exact": f"{side.numerator}/{side.denominator}",
        "side_decimal": str(Decimal(side.numerator) / Decimal(side.denominator)),
        "basis_exact_orthonormal_all": True,
        "max_penetration_exact": f"{max_pen.numerator}/{max_pen.denominator}",
        "max_penetration_float": float(max_pen),
        "max_penetration_pair_1based": max_pen_pair,
        "max_boundary_exact": f"{max_bnd.numerator}/{max_bnd.denominator}",
        "max_boundary_float": float(max_bnd),
        "max_boundary_square_1based": max_bnd_idx,
        "valid_with_tolerance_0": max_pen <= 0 and max_bnd <= 0,
    }


def _sin_cos_decimal(x: Decimal, pi: Decimal) -> tuple[Decimal, Decimal]:
    # Reduce x to r in [-pi/4, pi/4] plus a quadrant q.
    half_pi = pi / 2
    q = int(((x + pi / 4) / half_pi).to_integral_value(rounding="ROUND_FLOOR"))
    r = x - q * half_pi
    # Taylor series for r; |r| <= pi/4 gives fast convergence.
    r2 = r * r
    s_term = r
    s_sum = r
    c_term = Decimal(1)
    c_sum = Decimal(1)
    k = 1
    eps = Decimal(1).scaleb(-(getcontext().prec + 5))
    while True:
        c_term = -c_term * r2 / Decimal((2 * k - 1) * (2 * k))
        c_sum += c_term
        s_term = -s_term * r2 / Decimal((2 * k) * (2 * k + 1))
        s_sum += s_term
        if abs(c_term) < eps and abs(s_term) < eps:
            break
        k += 1
    q %= 4
    if q == 0:
        return s_sum, c_sum
    if q == 1:
        return c_sum, -s_sum
    if q == 2:
        return -s_sum, -c_sum
    return -c_sum, s_sum


def verify_float_json(path: str, precision: int = 60) -> dict:
    getcontext().prec = precision + 10
    pi = Decimal(PI_STR)
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    side_d = Decimal.from_float(float(data["side"]))
    sq_raw = data["squares"]
    sq = []
    for x, y, t in sq_raw:
        xd = Decimal.from_float(float(x))
        yd = Decimal.from_float(float(y))
        td = Decimal.from_float(float(t))
        sd, cd = _sin_cos_decimal(td, pi)
        sq.append((xd, yd, sd, cd))
    max_bnd = Decimal(0)
    max_bnd_idx = None
    for i, (x, y, s, c) in enumerate(sq):
        h = (abs(c) + abs(s)) / 2
        v = max(h - x, x + h - side_d, h - y, y + h - side_d, Decimal(0))
        if v > max_bnd:
            max_bnd, max_bnd_idx = v, i + 1
    max_pen = Decimal(0)
    max_pen_pair = None
    for i in range(len(sq)):
        xi, yi, si, ci = sq[i]
        for j in range(i + 1, len(sq)):
            xj, yj, sj, cj = sq[j]
            dx = xi - xj
            dy = yi - yj
            # u(phi) = 1/2 + (|cos(phi)| + |sin(phi)|)/2, phi=ti-tj.
            cphi = ci * cj + si * sj
            sphi = si * cj - ci * sj
            u = (Decimal(1) + abs(cphi) + abs(sphi)) / 2
            m = max(
                abs(ci * dx + si * dy),
                abs(-si * dx + ci * dy),
                abs(cj * dx + sj * dy),
                abs(-sj * dx + cj * dy),
            )
            p = u - m
            if p > max_pen:
                max_pen, max_pen_pair = p, [i + 1, j + 1]
    tol = Decimal("1e-9")
    return {
        "method": f"Decimal SAT, {precision} digits, inputs converted exactly from binary64",
        "source": str(path),
        "n": len(sq),
        "side_float_repr": repr(data["side"]),
        "side_decimal": str(side_d),
        "max_penetration_decimal": str(max_pen),
        "max_penetration_float": float(max_pen),
        "max_penetration_pair_1based": max_pen_pair,
        "max_boundary_decimal": str(max_bnd),
        "max_boundary_float": float(max_bnd),
        "max_boundary_square_1based": max_bnd_idx,
        "tolerance": 1e-9,
        "valid_with_tolerance_1e-9": max_pen <= tol and max_bnd <= tol,
        "pairs_checked": len(sq) * (len(sq) - 1) // 2,
    }


def main():
    args = _parser().parse_args()
    reports = {}
    if args.witness:
        getcontext().prec = 100
        reports["witness_exact"] = verify_witness_exact(args.witness)
    if args.json_path:
        reports["candidate_decimal"] = verify_float_json(args.json_path, args.precision)
    text = json.dumps(reports, indent=2)
    if args.out:
        Path(args.out).write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
