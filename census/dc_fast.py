"""ctypes wrapper for census/dcsolve.c, an exact backtracking decision procedure.

Same contract as dc_core.solve: returns (status, coloring) with status FEASIBLE,
INFEASIBLE (search tree exhausted) or UNKNOWN (node limit reached; never read as
infeasible).  The shared library is compiled on first use into
census/build/ (or $DCSOLVE_LIB if set).
"""
from __future__ import annotations

import ctypes
import os
import subprocess

from dc_core import FEASIBLE, INFEASIBLE, UNKNOWN

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "dcsolve.c")
_lib = None


def _load():
    global _lib
    if _lib is not None:
        return _lib
    so = os.environ.get("DCSOLVE_LIB") or os.path.join(HERE, "build", "libdcsolve.so")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(SRC):
        os.makedirs(os.path.dirname(so), exist_ok=True)
        tmp = f"{so}.{os.getpid()}"
        subprocess.run(["gcc", "-O2", "-shared", "-fPIC", "-DDC_LIBRARY", "-o", tmp, SRC], check=True)
        os.replace(tmp, so)
    lib = ctypes.CDLL(so)
    P = ctypes.POINTER
    lib.dc_solve.argtypes = [ctypes.c_int, P(ctypes.c_int), P(ctypes.c_int), ctypes.c_int,
                             P(ctypes.c_int), P(ctypes.c_int), ctypes.c_longlong,
                             P(ctypes.c_longlong)]
    lib.dc_solve.restype = ctypes.c_int
    _lib = lib
    return lib


def source_sha256() -> str:
    import hashlib
    with open(SRC, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def solve(adj: list[list[int]], defects: tuple[int, ...], node_limit: int = 0):
    lib = _load()
    n = len(adj)
    off, nb = [0], []
    for a in adj:
        nb.extend(a)
        off.append(len(nb))
    col = (ctypes.c_int * max(1, n))()
    r = lib.dc_solve(n, (ctypes.c_int * len(off))(*off), (ctypes.c_int * max(1, len(nb)))(*nb),
                     len(defects), (ctypes.c_int * len(defects))(*defects), col,
                     int(node_limit), None)
    if r == 1:
        return FEASIBLE, list(col[:n])
    if r == 0:
        return INFEASIBLE, None
    if r == -1:
        return UNKNOWN, None
    raise ValueError("dc_solve rejected its input")
