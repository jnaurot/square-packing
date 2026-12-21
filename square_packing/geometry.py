"""Geometry for unit squares in an axis-aligned container.

A square is represented by ``(x, y, theta)``: centre coordinates and rotation
angle in radians.  All small squares have side length 1.  The container is
``[0, s] x [0, s]``.

Two unit squares with relative angle ``phi`` can overlap only if their centres
are closer than ``sqrt(2)`` on both axes.  On each of the four edge normals of
the two squares, the sum of their half-extents is

    u(phi) = 1/2 + (|cos(phi)| + |sin(phi)|) / 2.

The separating-axis test is therefore

    M = max over the four edge normals a of |a . (c_i - c_j)|
    p = u(phi) - M          (p > 0 means overlap; p = 0 means touching).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Iterable, List, Sequence, Tuple

SQRT2 = math.sqrt(2.0)
HALF_PI = math.pi / 2.0
QUARTER_PI = math.pi / 4.0
CELL = 1.5  # > sqrt(2): overlapping centres always lie in the 3x3 cell block


@dataclass
class CheckResult:
    ok: bool
    max_penetration: float
    max_boundary: float
    min_gap: float
    pairs_checked: int
    tolerance: float

    def as_dict(self) -> dict:
        return {
            "ok": self.ok,
            "max_penetration": self.max_penetration,
            "max_boundary": self.max_boundary,
            "min_gap": None if math.isinf(self.min_gap) else self.min_gap,
            "pairs_checked": self.pairs_checked,
            "tolerance": self.tolerance,
        }


def half_width(theta: float) -> float:
    """Half-width of the axis-aligned bounding box of a unit square at angle theta."""
    return 0.5 * (abs(math.cos(theta)) + abs(math.sin(theta)))


def canonical_angle(theta: float) -> float:
    """Reduce an angle to (-pi/4, pi/4] using the 4-fold symmetry of a square."""
    out = theta - HALF_PI * math.floor((theta + QUARTER_PI) / HALF_PI)
    if out <= -QUARTER_PI:
        out += HALF_PI
    return out


def pair_penetration(a: Sequence[float], b: Sequence[float]) -> Tuple[float, float]:
    """Return ``(p, gap)`` for two squares; ``p > 0`` is the overlap depth."""
    xi, yi, ti = a
    xj, yj, tj = b
    dx = xi - xj
    dy = yi - yj
    phi = ti - tj
    u = 0.5 + 0.5 * (abs(math.cos(phi)) + abs(math.sin(phi)))
    ci, si = math.cos(ti), math.sin(ti)
    cj, sj = math.cos(tj), math.sin(tj)
    m = max(
        abs(ci * dx + si * dy),
        abs(-si * dx + ci * dy),
        abs(cj * dx + sj * dy),
        abs(-sj * dx + cj * dy),
    )
    p = u - m
    return p, -p


def _cells(squares: Sequence[Sequence[float]]):
    buckets = {}
    for i, (x, _y, _t) in enumerate(squares):
        key = (math.floor(x / CELL), math.floor(squares[i][1] / CELL))
        buckets.setdefault(key, []).append(i)
    return buckets


def _candidate_pairs(squares: Sequence[Sequence[float]]):
    """Yield index pairs whose centres are within the overlap cutoff."""
    buckets = _cells(squares)
    for (cx, cy), ids in buckets.items():
        for i in ids:
            xi, yi, _ = squares[i]
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    other = buckets.get((cx + dx, cy + dy))
                    if not other:
                        continue
                    for j in other:
                        if j <= i:
                            continue
                        xj, yj, _ = squares[j]
                        if abs(xi - xj) <= CELL and abs(yi - yj) <= CELL:
                            yield i, j


def verify(s: float, squares: Sequence[Sequence[float]], tol: float = 1e-9) -> CheckResult:
    """Exact separating-axis check for containment and non-overlap.

    Valid means ``max_penetration <= tol`` and ``max_boundary <= tol``.
    Touching (zero gap) is allowed.
    """
    if not (s > 0 and math.isfinite(s)):
        raise ValueError("container side must be positive and finite")
    sq = [(float(x), float(y), float(t)) for x, y, t in squares]
    for x, y, t in sq:
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(t)):
            raise ValueError("non-finite square coordinates")

    max_boundary = 0.0
    for x, y, t in sq:
        h = half_width(t)
        max_boundary = max(max_boundary, h - x, x - (s - h), h - y, y - (s - h))

    max_pen = 0.0
    min_gap = math.inf
    checked = 0
    for i, j in _candidate_pairs(sq):
        p, gap = pair_penetration(sq[i], sq[j])
        checked += 1
        if p > max_pen:
            max_pen = p
        if gap < min_gap:
            min_gap = gap

    ok = max_pen <= tol and max_boundary <= tol
    return CheckResult(ok, max_pen, max_boundary, min_gap, checked, tol)


def repair(s: float, squares: Sequence[Sequence[float]]) -> Tuple[float, List[List[float]], float]:
    """Remove every violation by scaling all centres about the origin.

    With ``x' = lam * x``, ``y' = lam * y`` and ``s' = lam * s``, all centre
    distances and all distances to the walls grow by ``lam`` while the squares
    keep their size.  We return the smallest ``lam >= 1`` that removes every
    overlap and every boundary violation.  The result is a valid packing with
    side ``lam * s``.
    """
    sq = [[float(x), float(y), float(t)] for x, y, t in squares]
    lam = 1.0
    for x, y, t in sq:
        h = half_width(t)
        if x <= 0.0 or s - x <= 0.0 or y <= 0.0 or s - y <= 0.0:
            return math.inf, sq, math.inf
        lam = max(lam, h / x, h / (s - x), h / y, h / (s - y))
    for i, j in _candidate_pairs(sq):
        xi, yi, ti = sq[i]
        xj, yj, tj = sq[j]
        dx = xi - xj
        dy = yi - yj
        phi = ti - tj
        u = 0.5 + 0.5 * (abs(math.cos(phi)) + abs(math.sin(phi)))
        ci, si = math.cos(ti), math.sin(ti)
        cj, sj = math.cos(tj), math.sin(tj)
        m = max(
            abs(ci * dx + si * dy),
            abs(-si * dx + ci * dy),
            abs(cj * dx + sj * dy),
            abs(-sj * dx + cj * dy),
        )
        if m <= 1e-15:
            return math.inf, sq, math.inf
        lam = max(lam, u / m)
    lam = max(1.0, lam)
    # A tiny margin guards against floating-point rounding in the verifier.
    lam *= 1.0 + 1e-14
    out = [[x * lam, y * lam, t] for x, y, t in sq]
    return s * lam, out, lam


def inflate_inside(s: float, squares: Sequence[Sequence[float]]) -> Tuple[float, List[List[float]], float]:
    """Scale centres about the container centre instead of the origin.

    This is useful after a small compaction: it pushes squares away from each
    other and from the walls while keeping them centred.  It returns the
    smallest scaling factor >= 1 that makes the packing valid.
    """
    sq = [[float(x), float(y), float(t)] for x, y, t in squares]
    c = s / 2.0
    lam = 1.0
    for x, y, t in sq:
        h = half_width(t)
        rx = abs(x - c)
        ry = abs(y - c)
        if rx + h <= 1e-15 or ry + h <= 1e-15:
            return math.inf, sq, math.inf
        lam = max(lam, (rx + h) / (s / 2.0), (ry + h) / (s / 2.0))
    for i, j in _candidate_pairs(sq):
        xi, yi, ti = sq[i]
        xj, yj, tj = sq[j]
        dx = xi - xj
        dy = yi - yj
        phi = ti - tj
        u = 0.5 + 0.5 * (abs(math.cos(phi)) + abs(math.sin(phi)))
        ci, si = math.cos(ti), math.sin(ti)
        cj, sj = math.cos(tj), math.sin(tj)
        m = max(
            abs(ci * dx + si * dy),
            abs(-si * dx + ci * dy),
            abs(cj * dx + sj * dy),
            abs(-sj * dx + cj * dy),
        )
        if m <= 1e-15:
            return math.inf, sq, math.inf
        lam = max(lam, u / m)
    lam = max(1.0, lam) * (1.0 + 1e-14)
    out = [[c + (x - c) * lam, c + (y - c) * lam, t] for x, y, t in sq]
    return s * lam, out, lam
