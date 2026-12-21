"""Closed-form packing families (standard library only).

Families
--------
grid
    ``ceil(sqrt(n))`` by ``ceil(sqrt(n))`` grid, side ``ceil(sqrt(n))``.
Göbel strip (Göbel 1979; Friedman/Ellsworth)
    ``n = a(a+1) + 2 + b`` with ``b = 1 + floor((a-1) sqrt(2))`` and side
    ``a + 1 + sqrt(2)/2``.  A 45-degree strip of ``b`` squares lies on the main
    diagonal between two unrotated staircases and two corner squares.
Göbel square (Göbel 1979)
    ``n = 2a(a+1) + b^2`` and side ``a + 1 + b sqrt(2)/2``, valid when
    ``(a-1) sqrt(2) < b < (a+1) sqrt(2)``.  A ``b x b`` block rotated by 45
    degrees sits in the centre of four staircases.
L extension
    A packing of side ``s`` becomes a packing of side ``s+1`` by adding a row
    of ``floor(s+1)`` squares on top and a column of ``floor(s)`` squares on
    the right.  This extends any family member to larger n.

For a requested n, each family member with capacity at least n is built and
the surplus squares are removed from the end.  Removing squares from a valid
packing keeps it valid.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Callable, List, Optional

SQRT2 = math.sqrt(2.0)
QUARTER_PI = math.pi / 4.0
EPS = 1e-9


@dataclass
class Packing:
    n: int
    s: float
    squares: List[List[float]]  # rows [x_center, y_center, angle_radians]
    method: str
    exact: str = ""
    meta: dict = None  # type: ignore[assignment]

    def __post_init__(self):
        if self.meta is None:
            self.meta = {}

    def take(self, n: int) -> "Packing":
        if n > self.n:
            raise ValueError("cannot take more squares than the packing has")
        return replace(self, n=n, squares=[list(row) for row in self.squares[:n]], meta=dict(self.meta))


def grid(n: int) -> Packing:
    k = math.isqrt(n)
    if k * k < n:
        k += 1
    sq = [[(i % k) + 0.5, (i // k) + 0.5, 0.0] for i in range(n)]
    return Packing(n, float(k), sq, "grid", exact=str(k), meta={"k": k})


# --------------------------------------------------------------------------- #
# Göbel strip
# --------------------------------------------------------------------------- #
def gobel_strip_b(a: int) -> int:
    return 1 + math.floor((a - 1) * SQRT2 + EPS)


def gobel_strip_capacity(a: int) -> int:
    return a * (a + 1) + 2 + gobel_strip_b(a)


def gobel_strip_member(a: int) -> Packing:
    if a < 1:
        raise ValueError("a must be >= 1")
    k = a + 1
    b = gobel_strip_b(a)
    s = k + SQRT2 / 2.0
    sq: List[List[float]] = []
    for i in range(a):
        for j in range(a - i):
            sq.append([i + 0.5, s - j - 0.5, 0.0])
            sq.append([s - i - 0.5, j + 0.5, 0.0])
    sq.append([0.5, 0.5, 0.0])
    sq.append([s - 0.5, s - 0.5, 0.0])
    # Centres of the 45-degree strip lie on the diagonal x = y.  In the
    # coordinate u = (x + y)/sqrt(2) the free interval is
    # [sqrt(2), s*sqrt(2) - sqrt(2)], and each square occupies length 1.
    free = s * SQRT2 - 2.0 * SQRT2
    u0 = SQRT2 + (free - b) / 2.0 + 0.5
    for m in range(b):
        u = u0 + m
        sq.append([u / SQRT2, u / SQRT2, QUARTER_PI])
    return Packing(len(sq), s, sq, "gobel_strip", exact=f"{k} + sqrt(2)/2", meta={"a": a, "b": b})


# --------------------------------------------------------------------------- #
# Göbel square
# --------------------------------------------------------------------------- #
def gobel_square_valid(a: int, b: int) -> bool:
    return a >= 1 and b >= 1 and (a - 1) + EPS < b / SQRT2 < (a + 1) - EPS


def gobel_square_capacity(a: int, b: int) -> int:
    return 2 * a * (a + 1) + b * b


def gobel_square_member(a: int, b: int) -> Packing:
    if not gobel_square_valid(a, b):
        raise ValueError(f"(a, b) = ({a}, {b}) is not a valid Göbel square")
    s = a + 1 + b * SQRT2 / 2.0
    c = s / 2.0
    sq: List[List[float]] = []
    for i in range(a):
        for j in range(a - i):
            sq.append([i + 0.5, j + 0.5, 0.0])
            sq.append([s - i - 0.5, j + 0.5, 0.0])
            sq.append([i + 0.5, s - j - 0.5, 0.0])
            sq.append([s - i - 0.5, s - j - 0.5, 0.0])
    h = 1.0 / SQRT2
    tiles = []
    for i in range(b):
        for j in range(b):
            u = i - (b - 1) / 2.0
            v = j - (b - 1) / 2.0
            tiles.append((abs(u) + abs(v), u, v))
    tiles.sort()  # centre tiles first, corner tiles last (dropped first)
    for _, u, v in tiles:
        sq.append([c + (u + v) * h, c + (u - v) * h, QUARTER_PI])
    return Packing(len(sq), s, sq, "gobel_square", exact=f"{a + 1} + {b}*sqrt(2)/2", meta={"a": a, "b": b})


# --------------------------------------------------------------------------- #
# L extension
# --------------------------------------------------------------------------- #
def l_gain(s: float) -> int:
    return math.floor(s + 1.0 + EPS) + math.floor(s + EPS)


def l_chain(s0: float, n0: int, n: int, s_max: float):
    """Return (number of L layers, final side) to reach capacity n, or None."""
    s, m, j = s0, n0, 0
    while m < n:
        if s + 1.0 >= s_max - EPS:
            return None
        m += l_gain(s)
        s += 1.0
        j += 1
    return j, s


def add_L(p: Packing) -> Packing:
    s = p.s
    top = math.floor(s + 1.0 + EPS)
    right = math.floor(s + EPS)
    extra = [[t + 0.5, s + 0.5, 0.0] for t in range(top)]
    extra += [[s + 0.5, r + 0.5, 0.0] for r in range(right)]
    return Packing(len(p.squares) + len(extra), s + 1.0, [list(q) for q in p.squares] + extra,
                   p.method + "+L", (p.exact + " + 1") if p.exact else "", dict(p.meta, base_n=p.n))


def add_Ls(p: Packing, j: int) -> Packing:
    if j <= 0:
        return p
    out = p
    for _ in range(j):
        out = add_L(out)
    return out


def _family_members(n: int, s_grid: float, top: int):
    """Yield (final_side, layers, builder) for the strip and square families."""
    out = []

    # A family member below n squares can still win after L extensions, so
    # consider every member whose own side is below the grid side.

    # Göbel strips.
    a = 1
    while a + 1.0 + SQRT2 / 2.0 < s_grid - EPS:
        p = gobel_strip_member(a)
        r = l_chain(p.s, p.n, n, s_grid)
        if r is not None:
            out.append((r[1], r[0], p, "strip"))
        a += 1

    # Göbel squares: every valid (a, b) with side below the grid side.
    a = 1
    while True:
        b_lo = max(1, math.floor((a - 1) * SQRT2) + 1)
        if a + 1.0 + b_lo * SQRT2 / 2.0 >= s_grid - EPS:
            break
        b = b_lo
        while b / SQRT2 < (a + 1) - EPS:
            s0 = a + 1.0 + b * SQRT2 / 2.0
            if s0 >= s_grid - EPS:
                break
            if gobel_square_valid(a, b):
                p = gobel_square_member(a, b)
                r = l_chain(p.s, p.n, n, s_grid)
                if r is not None:
                    out.append((r[1], r[0], p, "square"))
            b += 1
        a += 1
    out.sort(key=lambda t: (t[0], t[1]))
    return out[:top]


def analytic_candidates(n: int, top: int = 5) -> List[Packing]:
    """Grid plus the best closed-form family candidates, sorted by side."""
    if n < 1:
        raise ValueError("n must be >= 1")
    g = grid(n)
    cands = [g]
    for _, layers, base, _kind in _family_members(n, g.s, top):
        p = add_Ls(base, layers).take(n)
        if p.s < g.s - EPS:
            cands.append(p)
    cands.sort(key=lambda p: (p.s, p.method != "grid"))
    return cands


def best_analytic(n: int) -> Packing:
    return analytic_candidates(n)[0]
