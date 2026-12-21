#!/usr/bin/env python3
"""Build the bundled best-known-packing dataset.

Source: the pose bundle published by the Squares Project at
https://squaremath.org/atlas-data/ (data under CC BY 4.0, credit: "Joshua Levy,
the squares project (https://github.com/jlevy/squares)").  Each pose shard is
little-endian ``SQPB`` v1: a 16-byte header and 8-byte records
``(uint16 x, uint16 y, uint16 angle, uint8 colour, uint8 flags)``.  Coordinates
are ``q / 65535 * side`` and the angle is ``q / 65536 * (pi / 2)``.

We keep only the regularized pose of every non-grid case (n records at the
case offset) in a compact 6-byte-per-square file, plus side lengths and credits.
The improvements overlay is then rebuilt from the cited exact witnesses by
``tools/build_improvements.py``.

Usage: python tools/build_data.py
"""
from __future__ import annotations

import gzip
import json
import struct
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "square_packing" / "data"
META_URL = "https://squaremath.org/atlas-data/meta.json"
SHARD_URL = "https://squaremath.org/atlas-data/{file}"


def fetch(url: str, tries: int = 4) -> bytes:
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "square-packing-builder/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except Exception as exc:  # pragma: no cover - network
            last = exc
            time.sleep(1.0 + k)
    raise RuntimeError(f"cannot fetch {url}: {last}")


def main() -> int:
    DATA.mkdir(parents=True, exist_ok=True)
    meta = json.loads(fetch(META_URL))
    cases = {c["n"]: c for c in meta["cases"]}
    print(f"meta: {len(cases)} cases, max_n={meta['max_n']}")

    shard_bytes = {}
    for sh in meta["shards"]:
        raw = fetch(SHARD_URL.format(file=sh["file"]))
        if raw[:4] != b"SQPB":
            raise ValueError(f"{sh['file']}: bad magic")
        version, rec_bytes, count, flags = struct.unpack_from("<HHII", raw, 4)
        if version != 1 or rec_bytes != 8 or len(raw) != 16 + count * 8:
            raise ValueError(f"{sh['file']}: bad header")
        shard_bytes[sh["first_n"], sh["last_n"]] = raw

    index = {}
    out = bytearray()
    nsq = 0
    grid_count = 0
    for n in range(1, meta["max_n"] + 1):
        c = cases[n]
        if c.get("grid"):
            grid_count += 1
            continue
        shard = next(raw for (lo, hi), raw in shard_bytes.items() if lo <= n <= hi)
        off = c["offset"]
        s = float(c["side"])
        index[str(n)] = {"s": s, "off": nsq}
        base = 16 + off * 8
        for i in range(n):
            xq, yq, tq, _col, _fl = struct.unpack_from("<HHHBB", shard, base + i * 8)
            # reduce the angle to (-pi/4, pi/4]; it is kept as the original
            # quarter-turn fraction, restoring the sign costs nothing.
            if tq >= 32768:
                tq -= 65536
            out += struct.pack("<HHh", xq, yq, tq)
            nsq += 1

    (DATA / "poses.bin").write_bytes(bytes(out))
    with gzip.open(DATA / "poses_index.json.gz", "wt", encoding="utf-8") as fh:
        json.dump(index, fh, separators=(",", ":"))
    print(f"poses.bin: {len(out)} bytes, {len(index)} non-grid cases, {nsq} squares")

    records = {}
    for n in range(1, meta["max_n"] + 1):
        c = cases[n]
        records[str(n)] = {
            "s": float(c["side"]),
            "grid": bool(c.get("grid")),
            "k": c.get("k"),
            "credit": c.get("credit", ""),
        }
    with gzip.open(DATA / "records.json.gz", "wt", encoding="utf-8") as fh:
        json.dump(records, fh, separators=(",", ":"))
    print(f"records.json.gz: {(DATA / 'records.json.gz').stat().st_size} bytes")
    print(f"grid cases: {grid_count}, non-grid: {len(index)}")

    try:
        from build_improvements import build_improvements
    except ImportError:
        from tools.build_improvements import build_improvements
    build_improvements(DATA, records)
    return 0


if __name__ == "__main__":
    sys.exit(main())
