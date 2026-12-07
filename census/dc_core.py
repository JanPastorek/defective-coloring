"""Core routines: strict parsing of surftri ASCII output and the CP-SAT 0-1 model.

A (d_1,...,d_k)-coloring of G is a map phi: V(G) -> [k] such that
Delta(G[phi^{-1}(i)]) <= d_i for every i.
"""
from __future__ import annotations

from ortools.sat.python import cp_model

FEASIBLE = "FEASIBLE"
INFEASIBLE = "INFEASIBLE"
UNKNOWN = "UNKNOWN"


class ParseError(ValueError):
    pass


def parse_surftri_ascii(line: str, genus: int | None = 1) -> list[list[int]]:
    """Parse one line of ``surftri -a`` output into adjacency lists (0-indexed).

    Format: ``n  r_0,r_1,...,r_{n-1}`` where r_v lists the neighbours of v in
    rotation order, vertex i written as the i-th lowercase letter.

    The parser is strict: it rejects anything that is not a simple graph with
    a symmetric adjacency relation.  If ``genus`` is given it also checks
    Euler's formula for a triangulation of the orientable surface of that
    genus, |E| = 3(|V| - 2 + 2g), which for the torus is |E| = 3|V|.
    """
    parts = line.split()
    if len(parts) != 2:
        raise ParseError(f"expected 'n rotations', got {line!r}")
    n = int(parts[0])
    rots = parts[1].split(",")
    if len(rots) != n:
        raise ParseError(f"header says n={n} but {len(rots)} rotations given")
    if n > 26:
        raise ParseError("ASCII code supports at most 26 vertices")
    adj: list[list[int]] = []
    for v, rot in enumerate(rots):
        nb = []
        for ch in rot:
            if not ("a" <= ch <= "z"):
                raise ParseError(f"unexpected label {ch!r} (orientable -a output expected)")
            u = ord(ch) - ord("a")
            if u >= n:
                raise ParseError(f"label {ch!r} out of range for n={n}")
            if u == v:
                raise ParseError(f"loop at vertex {v}")
            nb.append(u)
        if len(set(nb)) != len(nb):
            raise ParseError(f"multiple edge at vertex {v}")
        adj.append(nb)
    for v in range(n):
        for u in adj[v]:
            if v not in adj[u]:
                raise ParseError(f"asymmetric adjacency {v}-{u}")
    m2 = sum(len(a) for a in adj)
    if genus is not None and m2 != 2 * 3 * (n - 2 + 2 * genus):
        raise ParseError(f"edge count {m2 // 2} violates Euler's formula for genus {genus}")
    return adj


def solve(adj: list[list[int]], defects: tuple[int, ...], time_limit: float,
          workers: int = 1) -> tuple[str, list[int] | None]:
    """Decide (d_1,...,d_k)-colorability with the 0-1 feasibility formulation

        sum_i x_{v,i} = 1                                  (v in V)
        sum_{u in N(v)} x_{u,i} <= d_i + deg(v)(1 - x_{v,i}) (v in V, i in [k])

    Returns (status, coloring).  UNKNOWN means the time limit was hit and is
    never interpreted as infeasibility.
    """
    n, k = len(adj), len(defects)
    model = cp_model.CpModel()
    x = [[model.NewBoolVar("") for _ in range(k)] for _ in range(n)]
    for v in range(n):
        model.AddExactlyOne(x[v])
    for v in range(n):
        deg = len(adj[v])
        for i, d in enumerate(defects):
            if d >= deg:
                continue  # constraint is vacuous
            model.Add(sum(x[u][i] for u in adj[v]) <= d + deg * (1 - x[v][i]))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_workers = workers
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        col = [next(i for i in range(k) if solver.BooleanValue(x[v][i])) for v in range(n)]
        return FEASIBLE, col
    if st == cp_model.INFEASIBLE:
        return INFEASIBLE, None
    return UNKNOWN, None
