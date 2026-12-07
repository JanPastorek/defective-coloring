"""The backtracking solver (census/dcsolve.c) must agree with CP-SAT, including
on infeasible instances, and every coloring it returns must pass the
independent checker."""
import os
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "census"))

from dc_core import FEASIBLE, INFEASIBLE, parse_surftri_ascii, solve as cpsat  # noqa: E402
import dc_fast  # noqa: E402
import verify_certificates as vc  # noqa: E402

K7 = "7 bcdefg,agdfec,abegfd,acfbge,adgcbf,aebdcg,afcedb"
# vectors with many infeasible n <= 9 torus triangulations, plus the paper's vectors
VECTORS = [(0, 0, 1, 1), (0, 0, 0, 2), (0, 0, 0, 1), (1, 1, 1), (0, 1, 1, 1), (0, 0, 1, 2), (0, 0, 0, 3)]


def test_k7():
    adj = parse_surftri_ascii(K7)
    assert dc_fast.solve(adj, (0, 0, 1, 1))[0] == INFEASIBLE
    assert dc_fast.solve(adj, (0, 0, 0, 2))[0] == INFEASIBLE
    n, vadj = vc.read_graph(K7, 1)
    for d in [(0, 1, 1, 1), (0, 0, 1, 2), (0, 0, 0, 3)]:
        st, col = dc_fast.solve(adj, d)
        assert st == FEASIBLE and vc.check_coloring(n, vadj, "".join(map(str, col)), d)


@pytest.fixture(scope="module")
def census9(tmp_path_factory):
    b = tmp_path_factory.mktemp("st")
    subprocess.run(f"cp -r {ROOT}/surftri/. {b}/ && make -C {b} surftri", shell=True, check=True,
                   capture_output=True)
    lines = []
    for n in (7, 8, 9):
        out = subprocess.run(["./surftri", "-a", str(n), "1"], cwd=b, capture_output=True,
                             text=True, check=True).stdout
        lines += [s for s in out.split("\n") if s.strip()]
    assert len(lines) == 1 + 7 + 112
    return lines


def test_agrees_with_cpsat(census9):
    infeasible = 0
    for line in census9:
        adj = parse_surftri_ascii(line)
        n, vadj = vc.read_graph(line, 1)
        for d in VECTORS:
            s1, c1 = dc_fast.solve(adj, d)
            s2, _ = cpsat(adj, d, 30)
            assert s1 == s2, (line, d)
            infeasible += s1 == INFEASIBLE
            if s1 == FEASIBLE:
                assert vc.check_coloring(n, vadj, "".join(map(str, c1)), d)
    assert infeasible > 50  # the comparison must include infeasible instances to have power


def test_node_limit_gives_unknown():
    adj = parse_surftri_ascii(K7)
    assert dc_fast.solve(adj, (0, 0, 0, 2), node_limit=1)[0] == "UNKNOWN"
