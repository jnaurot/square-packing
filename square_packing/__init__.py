"""square_packing - pack n unit squares into a small square (rotations allowed).

>>> from square_packing import pack
>>> sol = pack(5)
>>> round(sol.side, 6)
2.707107
>>> len(sol.squares)
5
"""
from .constructions import Packing, analytic_candidates, best_analytic, grid
from .geometry import CheckResult, canonical_angle, half_width, pair_penetration, repair, verify
from .solver import Solution, pack, pack_simple

__all__ = [
    "pack", "pack_simple", "Solution", "Packing", "verify", "repair",
    "canonical_angle", "half_width", "pair_penetration", "CheckResult",
    "grid", "analytic_candidates", "best_analytic",
]
__version__ = "1.0.0"
