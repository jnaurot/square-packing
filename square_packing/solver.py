"""Top-level solver: ``pack(n)`` returns the side length and a verified placement."""
from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

from . import data as data_mod
from .constructions import Packing, analytic_candidates, grid
from .geometry import canonical_angle, repair, verify, CheckResult
from .native import get_optimizer

SQRT2 = math.sqrt(2.0)


def _clean(squares: Sequence[Sequence[float]]) -> List[List[float]]:
    return [[float(x), float(y), canonical_angle(float(t))] for x, y, t in squares]


@dataclass
class Solution:
    n: int
    side: float
    squares: List[List[float]]
    method: str
    source: str = ""
    exact: str = ""
    credit: str = ""
    lower_bound: float = 0.0
    grid_side: float = 0.0
    published_side: Optional[float] = None
    best_known_side: Optional[float] = None
    verified: bool = False
    check: Optional[CheckResult] = None
    optimal: bool = False
    elapsed: float = 0.0
    notes: List[str] = field(default_factory=list)

    def as_list(self, degrees: bool = False) -> List[List[float]]:
        if not degrees:
            return [list(row) for row in self.squares]
        return [[x, y, math.degrees(t)] for x, y, t in self.squares]

    def to_dict(self, degrees: bool = False) -> dict:
        out = {
            "n": self.n,
            "side": self.side,
            "angle_unit": "degrees" if degrees else "radians",
            "squares": self.as_list(degrees),
            "lower_bound_area": self.lower_bound,
            "grid_side": self.grid_side,
            "proved_optimal_by_area": self.optimal,
            "published_best_known_side": self.published_side,
            "best_known_side": self.best_known_side,
            "beats_bundled_published_side": bool(
                self.published_side is not None and self.side < self.published_side - 1e-9
            ),
            "method": self.method,
            "exact": self.exact,
            "source": self.source,
            "credit": self.credit,
            "verified": self.verified,
            "verification": self.check.as_dict() if self.check else None,
            "elapsed_seconds": self.elapsed,
            "notes": self.notes,
        }
        return out


def _polish_seed(n: int, s0: float, sq0: List[List[float]], time_ms: float, max_iter: int,
                 allow_native: bool = True):
    """Turn a quantized seed into a valid packing.  Returns (side, squares, method, note) or None."""
    opt = get_optimizer() if allow_native else None
    if opt is not None and time_ms > 0:
        ok, so, sq, _stats = opt.solve(sq0, s0, 1e12, time_ms, max_iter)
        if ok:
            sq = _clean(sq)
            return so, sq, "published pose + L-BFGS polish", None
    # Pure-Python fallback: scale around the origin just enough to remove
    # quantization overlaps and boundary violations.
    so, sq, _lam = repair(s0, sq0)
    if math.isfinite(so):
        return so, _clean(sq), "published pose + repair (no native optimiser)", None
    return None


def pack(n: int, time_limit: float = 2.0, use_data: bool = True, use_native: bool = True,
         compact: bool = False, seed: Optional[int] = None, verbose: bool = False) -> Solution:
    """Find a small square holding ``n`` non-overlapping unit squares.

    Returns a :class:`Solution` with ``side`` and ``squares`` (centre x, centre
    y, angle in radians).  The result is always checked with the exact
    separating-axis verifier.

    Parameters
    ----------
    time_limit:
        Seconds allowed for numerical polishing and, with ``compact=True``,
        shrinking below the seed side.
    use_data:
        Use the bundled best-known packings for n <= 1024.
    use_native:
        Allow the optional C++ optimiser (compiled on demand if needed).
    compact:
        Spend the time budget trying to shrink the best seed further.
    """
    if not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer")
    t_start = time.time()
    notes: List[str] = []
    lower = math.sqrt(n)
    grid_side = float(grid(n).s)

    # cached solver toggle (native.get_optimizer is cheap after first call)
    if not use_native:
        optimizer_available = False
    else:
        optimizer_available = get_optimizer() is not None
        if not optimizer_available:
            notes.append("C++ optimiser unavailable (no compiler); using pure-Python fallback")

    candidates: List[Tuple[float, List[List[float]], str, str, str]] = []
    # (side, squares, method, source, exact)

    # ---- 1. published best-known seed ------------------------------------
    rec = data_mod.record(n) if use_data else None
    published_side: Optional[float] = None
    best_known_side: Optional[float] = None
    credit = ""
    if rec is not None:
        best_known_side = float(rec["s"])
        published_side = float(rec.get("previous_side", rec["s"]))
        credit = rec.get("credit", "")
        imp = data_mod.load_improvement(n) if use_data else None
        if rec.get("grid"):
            k = int(rec["k"])
            s_g, sq_g = data_mod.load_grid(n, k)
            candidates.append((s_g, sq_g, "published grid", "Squares Project atlas", str(k)))
        elif imp is not None:
            s_i, sq_i = imp
            method_i = rec.get("improvement_method") or "bundled improvement"
            source_i = rec.get("improvement_source") or "bundled improvement record"
            candidates.append((s_i, sq_i, method_i, source_i, rec.get("exact_side", "")))
            if verbose:
                print(f"[improvement] n={n} side={s_i:.12f} bundled_published={published_side:.12f}")
        elif data_mod.has_pose(n):
            s0, sq0, step = data_mod.load_pose(n)
            polish_ms = max(0.0, time_limit * 1000.0)
            res = _polish_seed(n, s0, sq0, polish_ms, max_iter=2000, allow_native=use_native)
            if res is not None:
                so, sq, method, note = res
                if note:
                    notes.append(note)
                candidates.append((so, sq, method, "Squares Project atlas (seed, quantized)", ""))
                if verbose:
                    print(f"[seed] n={n} published={s0:.9f} polished={so:.9f}")

    # ---- 2. closed-form constructions ------------------------------------
    for p in analytic_candidates(n, top=4):
        candidates.append((p.s, [list(q) for q in p.squares], p.method, "closed-form construction", p.exact))

    # ---- 3. verify candidates, pick the best valid one -------------------
    best: Optional[Tuple[float, List[List[float]], str, str, str, CheckResult]] = None
    for s_c, sq_c, method, source, exact in sorted(candidates, key=lambda c: c[0]):
        sq_clean = _clean(sq_c)
        chk = verify(s_c, sq_clean, tol=1e-9)
        if not chk.ok:
            s_fix, sq_fix, _ = repair(s_c, sq_clean)
            if math.isfinite(s_fix) and s_fix <= s_c * (1.0 + 1e-5):
                s_fix2, sq_fix2 = s_fix, sq_fix
                # one more pass in case scaling changed the limiting pair
                chk2 = verify(s_fix2, sq_fix2, tol=1e-9)
                if not chk2.ok:
                    s_fix2, sq_fix2_2, _ = repair(s_fix2, sq_fix2)
                    sq_fix2 = sq_fix2_2
                    chk2 = verify(s_fix2, sq_fix2, tol=1e-9)
                if chk2.ok:
                    s_c, sq_clean, chk = s_fix2, _clean(sq_fix2), chk2
        if chk.ok and (best is None or s_c < best[0]):
            best = (s_c, sq_clean, method, source, exact, chk)

    if best is None:
        # Guaranteed fallback: the grid is always valid.
        s_b, sq_b, chk_b = grid_side, [list(q) for q in grid(n).squares], verify(grid_side, grid(n).squares)
        best = (s_b, _clean(sq_b), "grid", "closed-form construction", str(int(grid_side)), chk_b)

    side, squares, method, source, exact, chk = best

    # ---- 4. optional compaction with the native optimiser ----------------
    if compact and use_native:
        opt = get_optimizer()
        elapsed = time.time() - t_start
        remain_ms = max(0.0, (time_limit - elapsed) * 1000.0)
        if opt is not None and remain_ms > 20.0:
            ok, so, sq, _stats = opt.solve(squares, side, lower, remain_ms, max_iter=600)
            if ok:
                sq_clean = _clean(sq)
                chk2 = verify(so, sq_clean, tol=1e-9)
                if not chk2.ok:
                    so2, sq2, _ = repair(so, sq_clean)
                    chk2 = verify(so2, sq2, tol=1e-9)
                    so, sq_clean = so2, _clean(sq2)
                if chk2.ok and so < side - 1e-12:
                    side, squares, chk = so, sq_clean, chk2
                    method = method + " + shrink (L-BFGS)"
                    source = "numerical compaction"

    # ---- 5. if no data seed was available, compact the best analytic seed --
    if compact and rec is None and use_native and "shrink" not in method:
        opt = get_optimizer()
        elapsed = time.time() - t_start
        remain_ms = max(0.0, (time_limit - elapsed) * 1000.0)
        if opt is not None and remain_ms > 20.0:
            ok, so, sq, _stats = opt.solve(squares, side, lower, remain_ms, max_iter=600)
            if ok:
                sq_clean = _clean(sq)
                chk2 = verify(so, sq_clean, tol=1e-9)
                if not chk2.ok:
                    so2, sq2, _ = repair(so, sq_clean)
                    chk2 = verify(so2, sq2, tol=1e-9)
                    so, sq_clean = so2, _clean(sq2)
                if chk2.ok and so < side - 1e-12:
                    side, squares, chk = so, sq_clean, chk2
                    method = method + " + shrink (L-BFGS)"
                    source = "numerical compaction"

    optimal = abs(side - lower) <= 1e-9
    return Solution(
        n=n, side=float(side), squares=squares, method=method, source=source, exact=exact,
        credit=credit, lower_bound=lower, grid_side=grid_side, published_side=published_side,
        best_known_side=best_known_side,
        verified=chk.ok, check=chk, optimal=optimal, elapsed=time.time() - t_start, notes=notes,
    )


def pack_simple(n: int, time_limit: float = 2.0, degrees: bool = False, **kw):
    """``pack_simple(n) -> (side, [[x, y, angle], ...])``."""
    sol = pack(n, time_limit=time_limit, **kw)
    return sol.side, sol.as_list(degrees)
