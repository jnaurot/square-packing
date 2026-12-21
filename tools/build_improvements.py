#!/usr/bin/env python3
"""Rebuild square_packing/data/improvements.json.gz from the cited witnesses.

Sources:
  * nine exact Witness/v2 certificates from jlevy/squares known-best;
  * the exact n=901 witness in the public squaremath-org corpus, extended by
    one L-border layer to make the n=962 placement.

The output is verified with the package's separating-axis checker before it
is written.  Network access is required.
"""
from __future__ import annotations

import gzip
import json
import math
import re
import sys
import time
import urllib.request
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from square_packing.geometry import verify  # noqa: E402

KNOWN_BEST_N = (127, 155, 206, 211, 232, 271, 292, 306, 308)
KNOWN_BEST_URL = (
    "https://github.com/jlevy/squares/blob/main/packing/witnesses/known-best/n-{n}.yaml"
)
KNOWN_BEST_RAW_URL = (
    "https://raw.githubusercontent.com/jlevy/squares/main/packing/witnesses/known-best/n-{n}.yaml"
)
BASE_901_URL = (
    "https://storage.googleapis.com/squaremath-org/squaremath/"
    "corpus/n-325-1024/witnesses/v1/n-0901.yaml"
)
_NUMBER = r"-?[0-9]+(?:/[0-9]+)?"
_LIST_FRACTION = re.compile(r"^    - '?(" + _NUMBER + r")'?\s*$", re.M)


def fetch(url: str, tries: int = 4) -> str:
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "square-packing-builder/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode("utf-8")
        except Exception as exc:  # pragma: no cover - network
            last = exc
            time.sleep(1.0 + k)
    raise RuntimeError(f"cannot fetch {url}: {last}")


def parse_witness(text: str, expected_n: int):
    """Return (exact side Fraction, [[cx, cy, theta], ...]) from Witness/v2."""
    m = re.search(r"^  n:\s*([0-9]+)\s*$", text, re.M)
    if m and int(m.group(1)) != expected_n:
        raise ValueError(f"witness has n={m.group(1)}, expected {expected_n}")
    m = re.search(r"^  side:\s*'?(" + _NUMBER + r")'?\s*$", text, re.M)
    if not m:
        raise ValueError("witness side not found")
    side = Fraction(m.group(1))
    start = text.index("  squares:")
    end = text.find("\n  claim:", start)
    if end < 0:
        end = len(text)
    blocks = re.split(r"(?m)^  - id: ", text[start:end])[1:]
    if len(blocks) != expected_n:
        raise ValueError(f"witness has {len(blocks)} squares, expected {expected_n}")
    squares = []
    for block in blocks:
        vals = [Fraction(x.strip("'")) for x in _LIST_FRACTION.findall(block)]
        if len(vals) != 4:
            raise ValueError(f"expected center (2) and basis (2) in square block, got {len(vals)}")
        cx, cy, bx, by = vals
        if bx * bx + by * by != 1:
            raise ValueError("witness basis vector is not an exact unit vector")
        squares.append([float(cx), float(cy), math.atan2(float(by), float(bx))])
    return side, squares


def _record_previous(records: dict, n: int) -> float:
    rec = records.get(str(n))
    if rec is None:
        raise ValueError(f"bundled atlas record for n={n} not found; build the atlas first")
    return float(rec["s"])


def _check(entry: dict) -> None:
    chk = verify(float(entry["side"]), entry["squares"], tol=1e-9)
    if not chk.ok:
        raise ValueError(
            f"rebuilt n={entry.get('n')} placement failed verification: "
            f"penetration={chk.max_penetration}, boundary={chk.max_boundary}"
        )


def build_improvements(data_dir: Path, records: dict | None = None) -> dict:
    """Download the cited witnesses, verify them, and write improvements.json.gz."""
    data_dir = Path(data_dir)
    if records is None:
        rec_path = data_dir / "records.json.gz"
        if not rec_path.exists():
            raise FileNotFoundError(f"{rec_path} not found; build the atlas data first")
        with gzip.open(rec_path, "rt", encoding="utf-8") as fh:
            records = json.load(fh)

    out = {}
    for n in KNOWN_BEST_N:
        text = fetch(KNOWN_BEST_RAW_URL.format(n=n))
        side, squares = parse_witness(text, n)
        entry = {
            "n": n,
            "side": float(side),
            "exact_side": f"{side.numerator}/{side.denominator}",
            "previous_side": _record_previous(records, n),
            "method": "known-best exact witness (newer than bundled atlas snapshot)",
            "source": KNOWN_BEST_URL.format(n=n),
            "credit": "Joost de Winter / prior authors; exact Witness/v2 certificate (jlevy/squares known-best)",
            "squares": squares,
        }
        _check(entry)
        del entry["n"]
        out[str(n)] = entry
        print(f"improvements: n={n} side={entry['side']:.12f} verified", flush=True)

    base_text = fetch(BASE_901_URL)
    base_side, base_sq = parse_witness(base_text, 901)
    new_side = base_side + 1
    base_float = float(base_side)
    new_float = float(new_side)
    # One L-border layer: floor(new_side) squares on top and
    # floor(base_side) squares on the right.
    top = [[t + 0.5, new_float - 0.5, 0.0] for t in range(math.floor(new_float + 1e-12))]
    right = [[new_float - 0.5, r + 0.5, 0.0] for r in range(math.floor(base_float + 1e-12))]
    squares962 = [list(q) for q in base_sq] + top + right
    entry962 = {
        "n": 962,
        "side": new_float,
        "exact_side": f"{new_side.numerator}/{new_side.denominator}",
        "previous_side": _record_previous(records, 962),
        "method": "L-border extension (one layer) of exact n=901 witness",
        "source": "constructed from squarepacking exact witness n-0901.yaml (squaremath-org public corpus)",
        "credit": "New construction; base packing avazaku 2026-12-01 (Squares Project exact witness)",
        "base_n": 901,
        "base_side": base_float,
        "squares": squares962,
    }
    _check(entry962)
    del entry962["n"]
    out["962"] = entry962
    print(f"improvements: n=962 side={entry962['side']:.12f} verified", flush=True)

    path = data_dir / "improvements.json.gz"
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        json.dump(out, fh, separators=(",", ":"))
    print(f"{path.name}: {path.stat().st_size} bytes, {len(out)} entries", flush=True)
    return out


def main() -> int:
    build_improvements(ROOT / "square_packing" / "data")
    return 0


if __name__ == "__main__":
    sys.exit(main())
