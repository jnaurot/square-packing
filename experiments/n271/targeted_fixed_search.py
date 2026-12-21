#!/usr/bin/env python3
"""Targeted fixed-side feasibility search for n=271 (experiment only).

Calls the repository's exported C function sqp_optimize directly at a
container side below the published side.  Each seed is deterministically
generated from an integer RNG seed and saved in the log.  A trial succeeds if
the optimised placement verifies at the target or after a small uniform repair.
"""
from __future__ import annotations

import argparse
import ctypes
import json
import math
import random
import re
import sys
import time
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from square_packing.geometry import canonical_angle, repair, verify  # noqa: E402
from square_packing.native import get_optimizer  # noqa: E402

HERE = Path(__file__).resolve().parent
N = 271
LOWER = math.sqrt(N)


def pub_fraction() -> Fraction:
    text = (HERE / "published" / "frontier-n-271.md").read_text(encoding="utf-8")
    m = re.search(r"exact_form:\s*([0-9]+/[0-9]+)", text)
    return Fraction(m.group(1))


def clean(sq):
    return [[float(x), float(y), canonical_angle(float(t))] for x, y, t in sq]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--budget", type=float, default=420.0)
    ap.add_argument("--max-iter", type=int, default=4000)
    args = ap.parse_args()

    base_doc = json.loads((HERE / "baseline_default.json").read_text(encoding="utf-8"))
    base_side = float(base_doc["side"])
    base_sq = clean(base_doc["squares"])
    pub_frac = pub_fraction()
    pub_dec = Decimal(pub_frac.numerator) / Decimal(pub_frac.denominator)
    base_dec = Decimal.from_float(base_side)
    opt = get_optimizer()
    lib = opt.lib
    dbl_p = ctypes.POINTER(ctypes.c_double)
    lib.sqp_optimize.argtypes = [ctypes.c_int, ctypes.c_double, dbl_p, dbl_p, dbl_p,
                                 ctypes.c_int, ctypes.c_double, dbl_p]
    lib.sqp_optimize.restype = ctypes.c_double

    log_path = HERE / "targeted_log.jsonl"
    if log_path.exists():
        log_path.unlink()
    best_path = HERE / "targeted_best.json"
    best_side = base_side
    best_record = None
    best_trial = None
    top = []
    start = time.time()
    deadline = start + args.budget
    trial = 0
    feasible_count = 0
    improved_meaningful = 0
    min_energy = math.inf

    deltas = [1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7]
    noises = [0.0, 1e-5, 5e-5, 2e-4, 5e-4, 1e-3, 2e-3, 5e-3]

    # Systematic queue: every (delta, noise) pair gets 4 deterministic seeds;
    # then group rearrangements at several radii/angles; then random mixed pops.
    queue = []
    for delta in deltas:
        for noise in noises:
            for rep in range(4):
                queue.append(("rescale_noise", dict(delta=delta, pos_sd=noise, ang_sd=noise, rep=rep)))
        # Rigidly rotate a spatial group after rescaling to the target side.
        for radius in (2.0, 3.0, 4.0):
            for ang in (0.0005, -0.001, 0.002, -0.005, 0.01):
                queue.append(("group_rotate", dict(delta=delta, radius=radius, angle=ang)))
        # Random small group displacement.
        for rep in range(8):
            queue.append(("random_pop", dict(delta=delta, rep=rep)))

    qpos = 0
    while time.time() < deadline - 0.5:
        if qpos < len(queue):
            kind, params = queue[qpos]
            qpos += 1
        else:
            # Additional random mixed perturbations with deterministic seeds.
            kind = "rescale_noise"
            params = dict(delta=random.Random(800000 + qpos).choice(deltas),
                          pos_sd=random.Random(800001 + qpos).choice(noises),
                          ang_sd=random.Random(800002 + qpos).choice(noises), rep=qpos)
            qpos += 1
        trial += 1
        rng_seed = 100000 + trial * 17 + 3
        rng = random.Random(rng_seed)
        target = base_side - params["delta"]
        c = target / 2.0
        scale = target / base_side

        if kind == "rescale_noise":
            sq_seed = []
            for x, y, t in base_sq:
                sq_seed.append([
                    c + (x - base_side / 2.0) * scale + rng.gauss(0.0, params["pos_sd"]),
                    c + (y - base_side / 2.0) * scale + rng.gauss(0.0, params["pos_sd"]),
                    t + rng.gauss(0.0, params["ang_sd"]),
                ])
        elif kind == "group_rotate":
            radius, angle = params["radius"], params["angle"]
            sq_scaled = [[c + (x - base_side / 2.0) * scale,
                          c + (y - base_side / 2.0) * scale, t] for x, y, t in base_sq]
            interior = [k for k, (x, y, _t) in enumerate(sq_scaled)
                        if 1.0 < x < target - 1.0 and 1.0 < y < target - 1.0]
            pivot = rng.choice(interior) if interior else rng.randrange(N)
            px, py = sq_scaled[pivot][0], sq_scaled[pivot][1]
            ids = [i for i, (x, y, _t) in enumerate(sq_scaled)
                   if (x - px) ** 2 + (y - py) ** 2 <= radius ** 2]
            if len(ids) < 6:
                ids = sorted(range(N), key=lambda i: (sq_scaled[i][0] - px) ** 2 + (sq_scaled[i][1] - py) ** 2)[:6]
            mx = sum(sq_scaled[i][0] for i in ids) / len(ids)
            my = sum(sq_scaled[i][1] for i in ids) / len(ids)
            ca, sa = math.cos(angle), math.sin(angle)
            sq_seed = [list(row) for row in sq_scaled]
            for i in ids:
                x, y, t = sq_scaled[i]
                rx, ry = x - mx, y - my
                sq_seed[i] = [mx + ca * rx - sa * ry, my + sa * rx + ca * ry, t + angle]
            params = dict(params, group_size=len(ids), pivot_square_1based=pivot + 1)
        else:  # random_pop: perturb a random subset of 1..12 squares
            m = rng.randint(1, 12)
            ids = rng.sample(range(N), m)
            pos_sd = rng.choice([1e-5, 5e-5, 2e-4, 5e-4])
            ang_sd = rng.choice([1e-5, 5e-5, 2e-4, 5e-4])
            sq_seed = [[c + (x - base_side / 2.0) * scale,
                        c + (y - base_side / 2.0) * scale, t] for x, y, t in base_sq]
            for i in ids:
                sq_seed[i][0] += rng.gauss(0.0, pos_sd)
                sq_seed[i][1] += rng.gauss(0.0, pos_sd)
                sq_seed[i][2] += rng.gauss(0.0, ang_sd)
            params = dict(params, selected_count=m, pos_sd=pos_sd, ang_sd=ang_sd,
                          selected_1based=[i + 1 for i in ids])

        xs = (ctypes.c_double * N)(*[p[0] for p in sq_seed])
        ys = (ctypes.c_double * N)(*[p[1] for p in sq_seed])
        ts = (ctypes.c_double * N)(*[p[2] for p in sq_seed])
        stats = (ctypes.c_double * 3)(0.0, 0.0, 0.0)
        t0 = time.time()
        energy = lib.sqp_optimize(N, target, xs, ys, ts, args.max_iter, 1e-13, stats)
        # One restart from the resulting point often removes the last residual.
        if energy > 1e-24 and time.time() < deadline - 0.5:
            energy2 = lib.sqp_optimize(N, target, xs, ys, ts, args.max_iter, 1e-13, stats)
            if energy2 < energy:
                energy = energy2
        elapsed = time.time() - t0
        sq_out = clean([[xs[i], ys[i], ts[i]] for i in range(N)])
        chk_target = verify(target, sq_out, tol=1e-9)
        if chk_target.ok:
            s_eff, sq_eff, lam, chk_eff, method = target, sq_out, 1.0, chk_target, "fixed target"
        else:
            s_rep, sq_rep, lam = repair(target, sq_out)
            chk_rep = verify(s_rep, sq_rep, tol=1e-9) if math.isfinite(s_rep) else None
            if chk_rep is not None and not chk_rep.ok:
                s_rep2, sq_rep2, lam2 = repair(s_rep, sq_rep)
                if math.isfinite(s_rep2):
                    s_rep, sq_rep, lam = s_rep2, sq_rep2, lam * lam2
                    chk_rep = verify(s_rep, sq_rep, tol=1e-9)
            s_eff, sq_eff, chk_eff, method = s_rep, clean(sq_rep), chk_rep, "fixed target + uniform repair"
        valid = bool(chk_eff is not None and chk_eff.ok and len(sq_eff) == N)
        margin = Decimal.from_float(float(s_eff)) - pub_dec
        rec = {
            "trial": trial, "kind": kind, "rng_seed": rng_seed, "params": params,
            "target_side": target, "target_delta": params["delta"], "max_iter": args.max_iter,
            "energy": energy, "native_max_pen": stats[0], "native_max_bnd": stats[1],
            "elapsed_seconds": elapsed, "lam_repair": lam, "valid": valid,
            "side_effective": float(s_eff), "side_effective_repr": repr(float(s_eff)),
            "margin_vs_published_exact_decimal": str(margin),
            "margin_vs_published_float": float(s_eff) - base_side,
            "beats_published_by_more_than_1e-9": bool(margin < Decimal("-1e-9")),
            "method": method,
            "verification": chk_eff.as_dict() if chk_eff is not None else None,
        }
        with log_path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
        if energy < min_energy:
            min_energy = energy
        if chk_target.ok:
            feasible_count += 1
        if valid and float(s_eff) < base_side - 1e-11:
            if margin < Decimal("-1e-9"):
                improved_meaningful += 1
            print(f"CAND trial={trial} {kind} s_eff={s_eff:.15f} margin={float(margin):+.3e} "
                  f"target_delta={params['delta']:.1e} lam={lam:.6g} energy={energy:.2e}", flush=True)
        if valid and float(s_eff) < best_side:
            best_side = float(s_eff)
            best_record = {**rec, "squares": sq_eff}
            best_trial = trial
            best_path.write_text(json.dumps({
                "n": N, "side": float(s_eff), "angle_unit": "radians",
                "squares": sq_eff, "method": "targeted fixed-side experiment: " + method,
                "source": f"experiments/n271/targeted_fixed_search.py trial {trial}",
                "rng_seed": rng_seed, "params": params,
                "target_side": target, "energy": energy,
                "published_exact_side_decimal": str(pub_dec),
                "margin_vs_published_exact_decimal": str(margin),
                "verification": chk_eff.as_dict(),
            }, indent=1) + "\n", encoding="utf-8")
            print(f"NEW BEST trial={trial} s_eff={s_eff:.15f} margin={float(margin):+.3e}", flush=True)
        top.append((float(s_eff), trial, kind, params, float(margin), float(energy)))
        top.sort()
        top = top[:20]
        if trial % 100 == 0:
            print(f"PROGRESS trial={trial} t={time.time()-start:.1f}s best={best_side:.15f} "
                  f"min_energy={min_energy:.2e} feasible={feasible_count}", flush=True)

    summary = {
        "n": N, "published_exact_side_decimal": str(pub_dec),
        "published_float_side": base_side, "budget_seconds": args.budget,
        "wall_seconds": time.time() - start, "trials": trial,
        "feasible_at_target_count": feasible_count,
        "meaningful_improvement_trials": improved_meaningful,
        "best_side": best_side, "best_trial": best_trial,
        "best_margin_vs_published_exact_decimal": str(Decimal.from_float(best_side) - pub_dec),
        "best_margin_vs_published_float": best_side - base_side,
        "min_energy": min_energy,
        "top20": [{"side": a, "trial": b, "kind": c, "params": d, "margin": e, "energy": f}
                  for a, b, c, d, e, f in top],
    }
    (HERE / "targeted_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("TARGETED SUMMARY", json.dumps({k: v for k, v in summary.items() if k != "top20"}, indent=2), flush=True)


if __name__ == "__main__":
    main()
