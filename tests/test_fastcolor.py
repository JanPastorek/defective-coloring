"""Tests for the fast coloring methods (fastcolor/dcfast, surftri_dc) and their
integration with run_census.py.  Everything they print must pass the
independent checker, and undecided or infeasible instances must go to CP-SAT."""
import json
import os
import shutil
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "census"))
sys.path.insert(0, os.path.join(ROOT, "fastcolor"))

import verify_certificates as vc  # noqa: E402

K7 = "7 bcdefg,agdfec,abegfd,acfbge,adgcbf,aebdcg,afcedb"
VECS = ["0,1,1,1", "0,0,1,2", "0,0,0,3"]

needs_cc = pytest.mark.skipif(shutil.which("gcc") is None or shutil.which("make") is None,
                              reason="needs gcc and make")


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    b = tmp_path_factory.mktemp("build")
    shutil.copytree(os.path.join(ROOT, "surftri"), b / "surftri")
    shutil.copytree(os.path.join(ROOT, "fastcolor"), b / "fastcolor",
                    ignore=shutil.ignore_patterns("results", "dcfast"))
    subprocess.run(["make", "dcfast"], cwd=b / "fastcolor", check=True, capture_output=True)
    subprocess.run(["make", "surftri", "surftri_dc"], cwd=b / "surftri", check=True, capture_output=True)
    return b


def _dcfast(build, method, lines, vecs):
    p = subprocess.run([str(build / "fastcolor" / "dcfast"), "-m", method, *vecs],
                       input="\n".join(lines) + "\n", capture_output=True, text=True, check=True)
    return [l.split("\t") for l in p.stdout.splitlines()], json.loads(p.stderr.strip().splitlines()[-1])


def _surftri(build, n, prog="surftri"):
    p = subprocess.run([f"./{prog}", "-a", str(n), "1"], cwd=build / "surftri", check=True,
                       capture_output=True, text=True,
                       env={**os.environ, "DCOLOR_DEFECTS": " ".join(VECS)})
    return p.stdout.splitlines()


@needs_cc
def test_dcfast_k7(build):
    toks, st = _dcfast(build, "ls", [K7], ["0,0,1,1"] + VECS)
    assert toks[0][0] == "I"          # K7 has no (0,0,1,1)-coloring
    n, adj = vc.read_graph(K7, 1)
    for t, d in zip(toks[0][1:], VECS):
        assert t[0] in "GLE" and vc.check_coloring(n, adj, t[1:], [int(c) for c in d.split(",")])


@needs_cc
@pytest.mark.parametrize("method", ["exact", "ls", "warm"])
def test_dcfast_methods_n10(build, method):
    lines = _surftri(build, 10)
    assert len(lines) == 2109
    toks, st = _dcfast(build, method, lines, VECS)
    assert len(toks) == len(lines)
    for line, tl in zip(lines, toks):
        n, adj = vc.read_graph(line, 1)
        for t, d in zip(tl, VECS):
            assert t[0] in "GWLE", t
            assert vc.check_coloring(n, adj, t[1:], [int(c) for c in d.split(",")])


@needs_cc
def test_surftri_dc_stream_is_surftri_stream(build):
    for n in (7, 8, 9, 10):
        plain = _surftri(build, n)
        merged = _surftri(build, n, "surftri_dc")
        assert merged[0] == "# dcolor defects " + " ".join(VECS)
        graphs = [l for l in merged if not l.startswith("#")]
        assert graphs == plain
        toks = [l[3:].split("\t") for l in merged if l.startswith("#@ ")]
        assert len(toks) == len(plain)
        for line, tl in zip(plain, toks):
            nv, adj = vc.read_graph(line, 1)
            for t, d in zip(tl, VECS):
                assert t[0] in "PRGLE"
                assert vc.check_coloring(nv, adj, t[1:], [int(c) for c in d.split(",")])


@needs_cc
@pytest.mark.parametrize("method", ["fast", "inherit"])
def test_run_census_fast_methods_verify(build, tmp_path, method, monkeypatch):
    import run_census
    monkeypatch.setenv("DCFAST", str(build / "fastcolor" / "dcfast"))
    monkeypatch.setenv("DCOLOR_DEFECTS", " ".join(VECS))
    prog = "surftri_dc" if method == "inherit" else "surftri"
    out = tmp_path / "res"
    rc = run_census.main(["--order", "9", "--method", method, "--generate", f"./{prog} -a 9 1",
                          "--generate-cwd", str(build / "surftri"), "--defects", *VECS,
                          "--out-dir", str(out), "--recheck"])
    assert rc == 0
    plain = _surftri(build, 9)
    for d in VECS:
        man = out / "n9" / ("d" + d.replace(",", "")) / "shard0000-0001.json"
        m = json.loads(man.read_text())
        assert m["method"] == method and m["n_graphs"] == 112
        assert m["counts"] == {"FEASIBLE": 112, "INFEASIBLE": 0, "UNKNOWN": 0}
        assert sum(m["stage_counts"].values()) == 112
        ok, rep = vc.verify(str(man), plain)
        assert ok, rep


@needs_cc
def test_fast_method_sends_infeasible_to_cpsat(build, tmp_path, monkeypatch):
    import run_census
    monkeypatch.setenv("DCFAST", str(build / "fastcolor" / "dcfast"))
    inp = tmp_path / "k7.txt"
    inp.write_text(K7 + "\n")
    out = tmp_path / "res"
    rc = run_census.main(["--input", str(inp), "--order", "7", "--method", "fast",
                          "--defects", "0,0,1,1", "0,0,0,3", "--out-dir", str(out),
                          "--time-limit", "5", "--retry-time-limit", "0"])
    assert rc == 2
    m = json.loads((out / "n7" / "d0011" / "shard0000-0001.json").read_text())
    assert m["counts"]["INFEASIBLE"] == 1 and m["stage_counts"] == {"cpsat": 1}
    assert m["exact_fallback"] == 1


@needs_cc
def test_inherit_rejects_mismatched_vectors(build, tmp_path, monkeypatch):
    import run_census
    monkeypatch.setenv("DCOLOR_DEFECTS", "0,0,0,3")
    with pytest.raises(RuntimeError):
        run_census.main(["--order", "8", "--method", "inherit", "--generate", "./surftri_dc -a 8 1",
                         "--generate-cwd", str(build / "surftri"), "--defects", "0,0,1,2",
                         "--out-dir", str(tmp_path / "res")])


def test_sat_baseline_k7():
    pytest.importorskip("pysat")
    from sat_color import color_sat
    n, adj = vc.read_graph(K7, 1)
    assert color_sat(adj, (0, 0, 1, 1)) is None
    for d in [(0, 1, 1, 1), (0, 0, 1, 2), (0, 0, 0, 3)]:
        col = color_sat(adj, d)
        assert vc.check_coloring(n, adj, "".join(map(str, col)), list(d))


# n = 32 instance on which the deterministic dfs exhausts its node limit
# although CP-SAT colors it at once (found by the counterexample search, PR 6).
HEAVY_TAIL = ("cgiqEDny,jcen,pFwzkCBebjsgay,lgsm,cBnb,hoEq,acsdli,vrofqtu,lqag,AvxscbnD,"
              "pwFnCcz,dmtqig,xtlds,CkFyaDjbeB,Efhr,kzFcyw,Eailthf,hvADEo,jxmdgc,mxuhql,"
              "txvh,jArhux,yzcFkp,msjvut,pcanFzw,pkcwyF,jDrv,cCne,nBck,AjnaEr,orDaqf,pzynkwc")


def test_dfs_unknown_falls_back_to_cpsat():
    import string
    import run_census as rc
    from dc_core import FEASIBLE, UNKNOWN
    from dc_fast import solve as dfs
    lab = string.ascii_lowercase + string.ascii_uppercase
    adj = [sorted({lab.index(c) for c in w}) for w in HEAVY_TAIL.split(",")]
    assert dfs(adj, (0, 1, 1, 1), 10**5)[0] == UNKNOWN
    cfg = dict(solver="dfs", node_limit=10**5, time_limit=10, retry_time_limit=0)
    st, col, _, stage = rc._solve_one(adj, (0, 1, 1, 1), cfg)
    assert (st, stage) == (FEASIBLE, "cpsat")
    c = [int(x) for x in col]
    assert all(sum(c[u] == c[v] for u in adj[v]) <= (0, 1, 1, 1)[c[v]] for v in range(32))
