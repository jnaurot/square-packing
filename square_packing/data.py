"""Access to the bundled best-known-packing dataset (n = 1..1024)."""
from __future__ import annotations

import gzip
import json
import math
import struct
from functools import lru_cache
from pathlib import Path
from typing import Dict, List, Optional, Tuple

DATA_DIR = Path(__file__).resolve().parent / "data"
MAX_DATA_N = 1024


@lru_cache(maxsize=1)
def _records() -> Dict[str, dict]:
    with gzip.open(DATA_DIR / "records.json.gz", "rt", encoding="utf-8") as fh:
        return json.load(fh)


@lru_cache(maxsize=1)
def _index() -> Dict[str, dict]:
    with gzip.open(DATA_DIR / "poses_index.json.gz", "rt", encoding="utf-8") as fh:
        return json.load(fh)


@lru_cache(maxsize=1)
def _improvements() -> Dict[str, dict]:
    path = DATA_DIR / "improvements.json.gz"
    if not path.exists():
        return {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return json.load(fh)


@lru_cache(maxsize=1)
def _poses() -> bytes:
    return (DATA_DIR / "poses.bin").read_bytes()


def available() -> bool:
    return all((DATA_DIR / name).exists() for name in ("records.json.gz", "poses_index.json.gz", "poses.bin"))


def record(n: int) -> Optional[dict]:
    """Return the best-known record for n, or None when n is out of range.

    If ``improvements.json.gz`` has an entry for n, its side and credit are
    overlaid on the bundled Squares Project snapshot.  The extra key
    ``previous_side`` keeps the bundled snapshot side for comparison.
    """
    if not available() or n < 1 or n > MAX_DATA_N:
        return None
    base = _records().get(str(n))
    if base is None:
        return None
    imp = _improvements().get(str(n))
    if imp is None:
        return base
    rec = dict(base)
    rec.update({
        "s": float(imp["side"]),
        "grid": False,
        "credit": imp.get("credit", base.get("credit", "")),
        "previous_side": float(imp.get("previous_side", base["s"])),
        "exact_side": imp.get("exact_side", ""),
        "improvement_method": imp.get("method", ""),
        "improvement_source": imp.get("source", ""),
        "improved": True,
    })
    return rec


def improvement(n: int) -> Optional[dict]:
    """Return the raw improvement entry for n, if one is bundled."""
    if not available() or n < 1 or n > MAX_DATA_N:
        return None
    return _improvements().get(str(n))


def load_improvement(n: int) -> Optional[Tuple[float, List[List[float]]]]:
    """Return ``(side, squares)`` for a bundled improved placement, or None."""
    imp = improvement(n)
    if imp is None or not imp.get("squares"):
        return None
    return float(imp["side"]), [[float(x), float(y), float(t)] for x, y, t in imp["squares"]]


def has_pose(n: int) -> bool:
    return available() and str(n) in _index()


def load_grid(n: int, k: int) -> Tuple[float, List[List[float]]]:
    sq = [[(i % k) + 0.5, (i // k) + 0.5, 0.0] for i in range(n)]
    return float(k), sq


def load_pose(n: int) -> Tuple[float, List[List[float]], float]:
    """Decode the quantized published pose for a non-grid case.

    Returns ``(published_side, squares_at_published_side, quantization_step)``.
    Coordinates are 16-bit quantized, so squares can overlap by up to about
    ``side / 65535``; the solver polishes them with the native optimiser.
    """
    idx = _index()[str(n)]
    side = float(idx["s"])
    off = int(idx["off"])
    raw = _poses()
    sq: List[List[float]] = []
    for i in range(n):
        xq, yq, tq = struct.unpack_from("<HHh", raw, (off + i) * 6)
        x = (xq / 65535.0) * side
        y = (yq / 65535.0) * side
        t = (tq / 65536.0) * (math.pi / 2.0)
        sq.append([x, y, t])
    return side, sq, side / 65535.0


def provenance(n: int) -> dict:
    rec = record(n)
    if rec is None:
        return {}
    return {
        "published_side": float(rec["s"]),
        "bundled_atlas_side": float(rec.get("previous_side", rec["s"])),
        "credit": rec.get("credit", ""),
        "grid": bool(rec.get("grid")),
        "improved": bool(rec.get("improved")),
        "improvement_method": rec.get("improvement_method", ""),
        "improvement_source": rec.get("improvement_source", ""),
    }
