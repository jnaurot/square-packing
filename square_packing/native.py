"""ctypes wrapper around the optional C++ local optimiser."""
from __future__ import annotations

import ctypes
import os
import shutil
import subprocess
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

PKG_DIR = Path(__file__).resolve().parent
LIB_PATH = PKG_DIR / "native" / "libopt.so"
SRC_PATH = PKG_DIR / "native" / "opt.cpp"


def _build(force: bool = False) -> Optional[Path]:
    if LIB_PATH.exists() and not force:
        try:
            if LIB_PATH.stat().st_mtime >= SRC_PATH.stat().st_mtime:
                return LIB_PATH
        except OSError:
            return LIB_PATH
    if not SRC_PATH.exists():
        return None
    compiler = None
    for name in (os.environ.get("CXX"), "g++", "c++", "clang++"):
        if name and shutil.which(name):
            compiler = name
            break
    if compiler is None:
        return None
    LIB_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = LIB_PATH.with_suffix(".so.tmp")
    try:
        subprocess.run(
            [compiler, "-O3", "-std=c++17", "-shared", "-fPIC", "-o", str(tmp), str(SRC_PATH)],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120,
        )
        tmp.replace(LIB_PATH)
        return LIB_PATH
    except Exception:
        try:
            tmp.unlink(missing_ok=True)
        except OSError:
            pass
        return None


class NativeOptimizer:
    def __init__(self, lib: ctypes.CDLL):
        self.lib = lib
        dbl_p = ctypes.POINTER(ctypes.c_double)
        self.lib.sqp_solve.argtypes = [
            ctypes.c_int, ctypes.c_double, ctypes.c_double,
            dbl_p, dbl_p, dbl_p,
            ctypes.c_double, ctypes.c_int, dbl_p, dbl_p,
        ]
        self.lib.sqp_solve.restype = ctypes.c_int

    def solve(self, squares: Sequence[Sequence[float]], s_guess: float, target_side: float,
              time_ms: float, max_iter: int = 800) -> Tuple[bool, float, List[List[float]], List[float]]:
        n = len(squares)
        arr = ctypes.c_double * n
        xs = arr(*[float(p[0]) for p in squares])
        ys = arr(*[float(p[1]) for p in squares])
        ts = arr(*[float(p[2]) for p in squares])
        out_side = ctypes.c_double(0.0)
        stats = (ctypes.c_double * 3)(0.0, 0.0, 0.0)
        ok = self.lib.sqp_solve(
            n, float(s_guess), float(target_side), xs, ys, ts,
            float(time_ms), int(max_iter), ctypes.byref(out_side), stats,
        )
        out = [[xs[i], ys[i], ts[i]] for i in range(n)]
        return bool(ok), float(out_side.value), out, [float(stats[0]), float(stats[1]), float(stats[2])]


_cached: Optional[NativeOptimizer] = None
_tried = False


def get_optimizer(rebuild: bool = False) -> Optional[NativeOptimizer]:
    """Load (and if needed compile) the native optimiser; None when unavailable."""
    global _cached, _tried
    if rebuild:
        _tried = False
        _cached = None
    if _tried:
        return _cached
    _tried = True
    path = _build(force=rebuild)
    if path is None:
        return None
    try:
        _cached = NativeOptimizer(ctypes.CDLL(str(path)))
    except OSError:
        # The prebuilt library may target another platform: rebuild it once.
        path = _build(force=True)
        if path is None:
            return None
        try:
            _cached = NativeOptimizer(ctypes.CDLL(str(path)))
        except OSError:
            _cached = None
    return _cached
