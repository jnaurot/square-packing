#!/usr/bin/env python3
"""Reproducible n=271 search experiment (separate from the package solver).

Uses the repository's native L-BFGS optimiser on the published n=271 witness
and on controlled perturbations/rearrangements.  Every run records its seed,
parameters, timing, side, and separating-axis check.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import re
import shutil
import sys
import time
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from square_packing import data  # noqa: E402
from square_packing.geometry import canonical_angle, repair, verify  # noqa: E402
from square_packing.native import get_optimizer  # noqa: E402

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
PUBLISHED_FRONTIER = HERE / "published" / "frontier-n-271.md"
N = 271
LOWER = math.sqrt(N)

EXACT_RE = re.compile(r"exact_form:\s*([0-9]+/[0-9]+)")


def published_fraction() -> Fraction:
    m = EXACT_RE.search(PUBLISHED_FRONTIER.read_text(encoding="utf-8"))
    if not m:
        raise ValueError("exact side not found in published frontier file")
    return Fraction(m.group(1))


def clean(sq):
    return [[float(x), float(y), canonical_angle(float(t))] for x, y, t in sq]


def add_noise(sq, s, rng, rescale, pos_sd, ang_sd):
    c = s / 2.0
    out = []
    for x, y, t in sq:
        nx = c + (x - c) * rescale + rng.gauss(0.0, pos_sd)
        ny = c + (y - c) * rescale + rng.gauss(0.0, pos_sd)
        nt = t + rng.gauss(0.0, ang_sd)
        out.append([nx, ny, nt])
    return out


def transform_group(sq, s, rng, radius, angle, shift, pick="random"):
    n = len(sq)
    candidates = []
    for k, (x, y, _t) in enumerate(sq):
        # Prefer groups away from the outer boundary when possible.
        if 1.0 < x < s - 1.0 and 1.0 < y < s - 1.0:
            candidates.append(k)
    if not candidates:
        candidates = list(range(n))
    k = rng.choice(candidates) if pick == "random" else candidates[pick % len(candidates)]
    cx, cy = sq[k][0], sq[k][1]
    ids = [i for i, (x, y, _t) in enumerate(sq) if (x - cx) ** 2 + (y - cy) ** 2 <= radius ** 2]
    if len(ids) < 6:
        # Grow to at least 6 nearest squares.
        order = sorted(range(n), key=lambda i: (sq[i][0] - cx) ** 2 + (sq[i][1] - cy) ** 2)
        ids = order[:6]
    mx = sum(sq[i][0] for i in ids) / len(ids)
    my = sum(sq[i][1] for i in ids) / len(ids)
    ca, sa = math.cos(angle), math.sin(angle)
    dx, dy = shift
    out = [[x, y, t] for x, y, t in sq]
    for i in ids:
        x, y, t = sq[i]
        rx, ry = x - mx, y - my
        out[i] = [mx + ca * rx - sa * ry + dx, my + sa * rx + ca * ry + dy, t + angle]
    return out, {"group_size": len(ids), "group_center": [mx, my], "pivot_square_1based": k + 1}


def run_one(opt, idx, name, seed_sq, s_guess, budget_s, max_iter, rng_seed, config, pub_dec, base_side):
    t0 = time.time()
    budget_ms = max(1.0, budget_s * 1000.0)
    ok, s_out, sq_out, stats = opt.solve(seed_sq, s_guess, LOWER, budget_ms, max_iter)
    sq_out = clean(sq_out)
    chk = verify(s_out, sq_out, tol=1e-9)
    repaired = False
    if ok and not chk.ok:
        s_fix, sq_fix, lam = repair(s_out, sq_out)
        if math.isfinite(s_fix):
            s_fix_p, sq_fix_p, lam2 = repair(s_fix, sq_fix)  # second pass
            if math.isfinite(s_fix_p):
                s_fix, sq_fix = s_fix_p, sq_fix_p
            sq_fix = clean(sq_fix)
            chk = verify(s_fix, sq_fix, tol=1e-9)
            if chk.ok:
                s_out, sq_out = s_fix, sq_fix
                repaired = True
    elapsed = time.time() - t0
    valid = bool(ok and chk.ok and len(sq_out) == N)
    side_dec = Decimal.from_float(float(s_out))
    margin = side_dec - pub_dec
    record = {
        "run_index": idx,
        "name": name,
        "rng_seed": rng_seed,
        "config": config,
        "native_ok": bool(ok),
        "valid": valid,
        "repaired_after_solve": repaired,
        "s_guess": float(s_guess),
        "side": float(s_out),
        "side_repr": repr(float(s_out)),
        "margin_vs_published_exact_decimal": str(margin),
        "margin_vs_published_float": float(margin),
        "beats_published_by_more_than_1e-9": bool(margin < Decimal("-1e-9")),
        "max_iter": int(max_iter),
        "budget_seconds": float(budget_s),
        "elapsed_seconds": elapsed,
        "native_stats": stats,
        "verification": chk.as_dict(),
        "squares": sq_out if valid else None,
    }
    (RUNS / f"run_{idx:02d}_{name}.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    return record


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--budget", type=float, default=780.0, help="wall seconds for the search queue")
    ap.add_argument("--per-run", type=float, default=45.0, help="seconds per run")
    ap.add_argument("--base-runs", type=int, default=10, help="base queue entries before follow-ups")
    args = ap.parse_args()

    RUNS.mkdir(parents=True, exist_ok=True)
    # Clear only old generated run files from this experiment directory.
    for old in RUNS.glob("run_*.json"):
        old.unlink()
    log_path = HERE / "search_log.jsonl"
    if log_path.exists():
        log_path.unlink()

    base = json.loads((HERE / "baseline_default.json").read_text(encoding="utf-8"))
    base_side = float(base["side"])
    base_sq = clean(base["squares"])
    pub_frac = published_fraction()
    pub_dec = Decimal(pub_frac.numerator) / Decimal(pub_frac.denominator)
    opt = get_optimizer()
    if opt is None:
        raise RuntimeError("native optimiser unavailable")

    # Alternative repository seeds.
    old_side, old_sq, _old_step = data.load_pose(N)
    old_sq = clean(old_sq)

    def make_perturbed(rng_seed, rescale, pos_sd, ang_sd):
        rng = random.Random(rng_seed)
        r = rescale * (base_side / base_side)
        return add_noise(base_sq, base_side, rng, r, pos_sd, ang_sd)

    def make_scaled_noise(rng_seed, shrink, pos_sd, ang_sd):
        rng = random.Random(rng_seed)
        s_guess = base_side - shrink
        return add_noise(base_sq, base_side, rng, s_guess / base_side, pos_sd, ang_sd), s_guess

    def make_group(rng_seed, radius, angle, shift, pick="random"):
        rng = random.Random(rng_seed)
        return transform_group(base_sq, base_side, rng, radius, angle, shift, pick=pick)

    # Base queue: deterministic seeds and documented RNG seeds.
    queue = []
    # 1-2: different iteration limits on the unperturbed baseline.
    queue.append(dict(name="baseline_iter2000", seed_sq=base_sq, s_guess=base_side,
                      seed=1001, config={"kind": "baseline_compact", "max_iter": 2000}))
    queue.append(dict(name="baseline_iter4000", seed_sq=base_sq, s_guess=base_side,
                      seed=1002, config={"kind": "baseline_compact", "max_iter": 4000}))
    # 3: previous bundled atlas exact-ish pose (quantized), polished+compacted.
    queue.append(dict(name="old_atlas_pose", seed_sq=old_sq, s_guess=old_side,
                      seed=1003, config={"kind": "alternative_seed", "source": "bundled quantized atlas pose"}))
    # 4: grid 17x17 constructive seed.
    from square_packing.constructions import grid
    g = grid(N)
    queue.append(dict(name="grid_17x17", seed_sq=[list(q) for q in g.squares], s_guess=g.s,
                      seed=1004, config={"kind": "alternative_seed", "source": "closed-form grid"}))
    # 5-8: global rescale into a smaller container plus small noise.
    for j, (shrink, psd, asd, seed) in enumerate([
        (0.0005, 0.0005, 0.0005, 2001),
        (0.0010, 0.0010, 0.0010, 2002),
        (0.0020, 0.0020, 0.0020, 2003),
        (0.0040, 0.0030, 0.0030, 2004),
    ]):
        sq, sg = make_scaled_noise(seed, shrink, psd, asd)
        queue.append(dict(name=f"rescale_{shrink:.4f}_noise", seed_sq=sq, s_guess=sg,
                          seed=seed, config={"kind": "rescale_and_noise", "shrink": shrink,
                                             "pos_sd": psd, "ang_sd": asd}))
    # 9-11: small position/angle perturbations at the baseline side.
    for psd, asd, seed in [(0.002, 0.001, 3001), (0.010, 0.010, 3002), (0.030, 0.030, 3003)]:
        sq = make_perturbed(seed, 1.0, psd, asd)
        queue.append(dict(name=f"perturb_{psd:.3f}_{asd:.3f}", seed_sq=sq, s_guess=base_side,
                          seed=seed, config={"kind": "perturbation", "pos_sd": psd, "ang_sd": asd}))
    # 12-14: rigid rotation of a selected interior group.
    for rad, ang, seed in [(2.5, 0.01, 4001), (2.5, -0.02, 4002), (3.5, 0.03, 4003)]:
        sq, meta = make_group(seed, rad, ang, (0.0, 0.0))
        queue.append(dict(name=f"group_rotate_r{rad}_a{ang:+.3f}", seed_sq=sq, s_guess=base_side,
                          seed=seed, config={"kind": "group_rotate", "radius": rad, "angle": ang,
                                             "shift": [0.0, 0.0], **meta}))
    # 15-16: rigid translation of a selected interior group.
    for rad, shift, seed in [(3.0, (0.03, 0.0), 5001), (4.0, (0.0, -0.05), 5002)]:
        sq, meta = make_group(seed, rad, 0.0, shift)
        queue.append(dict(name=f"group_translate_r{rad}", seed_sq=sq, s_guess=base_side,
                          seed=seed, config={"kind": "group_translate", "radius": rad,
                                             "shift": list(shift), **meta}))
    # 17-18: combined rescale + group rearrangement.
    for shrink, rad, ang, shift, seed in [
        (0.002, 3.0, 0.02, (0.02, 0.0), 6001),
        (0.003, 2.5, -0.03, (0.0, 0.03), 6002),
    ]:
        rng = random.Random(seed)
        sg = base_side - shrink
        sq0 = add_noise(base_sq, base_side, rng, sg / base_side, 0.001, 0.001)
        sq, meta = transform_group(sq0, base_side, rng, rad, ang, shift)
        queue.append(dict(name=f"combined_s{shrink}_r{rad}", seed_sq=sq, s_guess=sg,
                          seed=seed, config={"kind": "combined_rescale_group", "shrink": shrink,
                                             "radius": rad, "angle": ang, "shift": list(shift), **meta}))

    start = time.time()
    deadline = start + args.budget
    best_side = base_side
    best_record = None
    best_path = None
    records = []
    idx = 0
    qpos = 0
    improved = []

    # Keep a small reserve so follow-up runs are possible if an improvement occurs
    # before the base queue ends; unused reserve becomes extra runs at the end.
    while qpos < len(queue):
        if time.time() - start >= args.budget - 1.0:
            break
        item = queue[qpos]
        qpos += 1
        idx += 1
        remaining = deadline - time.time()
        if remaining < 2.0:
            break
        cfg = dict(item["config"])
        max_iter = int(cfg.get("max_iter", 1600))
        budget_s = min(args.per_run, remaining)
        rec = run_one(opt, idx, item["name"], item["seed_sq"], item["s_guess"], budget_s,
                      max_iter, item["seed"], cfg, pub_dec, base_side)
        records.append(rec)
        with log_path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps({k: v for k, v in rec.items() if k != "squares"}) + "\n")
        print(f"RUN {idx:02d} {item['name']} valid={rec['valid']} side={rec['side']:.15f} "
              f"margin={rec['margin_vs_published_float']:+.3e} t={rec['elapsed_seconds']:.2f}s "
              f"pen={rec['verification']['max_penetration']:.2e} bnd={rec['verification']['max_boundary']:.2e}",
              flush=True)
        if rec["valid"] and rec["side"] < best_side:
            # Only accept a new best if it is meaningfully below the exact
            # published side (not a binary64 rounding difference).
            if rec["beats_published_by_more_than_1e-9"] or best_record is not None:
                best_side = rec["side"]
                best_record = rec
                best_path = RUNS / f"run_{idx:02d}_{item['name']}.json"
                shutil.copyfile(best_path, HERE / "best_candidate.json")
                print(f"  NEW BEST margin={rec['margin_vs_published_exact_decimal']}", flush=True)
        if rec["valid"] and rec["margin_vs_published_float"] < -1e-9:
            improved.append(idx)
            # If this is a real improvement, queue focused follow-ups around it.
            for k in range(3):
                seed = 9000 + 10 * idx + k
                rng = random.Random(seed)
                psd = [0.0005, 0.001, 0.002][k]
                asd = [0.0005, 0.001, 0.002][k]
                sqf = add_noise(rec["squares"], rec["side"], rng, 1.0, psd, asd)
                queue.append(dict(name=f"followup_{idx}_{k}", seed_sq=sqf, s_guess=rec["side"],
                                  seed=seed, config={"kind": "followup_perturbation",
                                                     "parent_run": idx, "pos_sd": psd, "ang_sd": asd}))
        # If the base runs finished and time remains, add extra controlled
        # rearrangements, cycling through documented seeds until the budget ends.
        if qpos == len(queue) and time.time() - start < args.budget - 5.0 and len(records) >= args.base_runs:
            extra_i = len(records)
            seed = 7000 + extra_i
            rng = random.Random(seed)
            rad = rng.choice([2.0, 2.5, 3.0, 3.5, 4.0])
            ang = rng.choice([0.005, -0.01, 0.015, -0.02, 0.04, -0.04])
            shift = rng.choice([(0.0, 0.0), (0.02, 0.0), (0.0, -0.03), (-0.02, 0.02)])
            sq, meta = transform_group(base_sq, base_side, rng, rad, ang, shift)
            queue.append(dict(name=f"extra_group_{extra_i}", seed_sq=sq, s_guess=base_side,
                              seed=seed, config={"kind": "extra_group_rotate", "radius": rad,
                                                 "angle": ang, "shift": list(shift), **meta}))

    # Summary.
    best_valid = best_record if best_record is not None else records[0] if records else None
    summary = {
        "n": N,
        "published_exact_side_fraction": f"{pub_frac.numerator}/{pub_frac.denominator}",
        "published_exact_side_decimal": str(pub_dec),
        "published_float_side": base_side,
        "search_wall_seconds": time.time() - start,
        "budget_seconds": args.budget,
        "per_run_seconds": args.per_run,
        "runs_completed": len(records),
        "meaningful_improvement_runs": improved,
        "best_side_float": best_side,
        "best_margin_vs_published_exact_decimal": str(Decimal.from_float(best_side) - pub_dec),
        "best_margin_vs_published_float": best_side - base_side,
        "best_run": best_record["run_index"] if best_record else None,
        "best_name": best_record["name"] if best_record else None,
        "best_candidate_path": str((HERE / "best_candidate.json").relative_to(ROOT)) if best_record else None,
        "run_summaries": [{k: v for k, v in r.items() if k != "squares"} for r in records],
    }
    (HERE / "search_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("SUMMARY", json.dumps({k: v for k, v in summary.items() if k != "run_summaries"}, indent=2), flush=True)


if __name__ == "__main__":
    main()
