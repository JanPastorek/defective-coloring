import gzip
import json
import os
import shutil
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "census"))

from dc_core import FEASIBLE, INFEASIBLE, ParseError, parse_surftri_ascii, solve  # noqa: E402
import verify_certificates as vc  # noqa: E402

# The unique 7-vertex torus triangulation (K_7), as printed by `surftri -a 7 1`.
K7 = "7 bcdefg,agdfec,abegfd,acfbge,adgcbf,aebdcg,afcedb"


def test_k7_line_is_k7():
    adj = parse_surftri_ascii(K7)
    assert all(len(a) == 6 for a in adj)


@pytest.mark.parametrize("bad", [
    "3 bc,ac",                 # wrong number of rotations
    "4 bbc,ac,ab,a",           # multiple edge
    "3 ab,ac,ab",              # loop
    "3 bc,a,ab",               # asymmetric
    "4 bcd,acd,abd,abc",       # K4: simple but not a torus triangulation
])
def test_parser_rejects(bad):
    with pytest.raises(ParseError):
        parse_surftri_ascii(bad)


def test_k7_statuses():
    adj = parse_surftri_ascii(K7)
    # K_7 needs 7 colours properly; with (0,0,1,1) the two defect-1 classes hold
    # at most 2 vertices each and the proper ones at most 1: 1+1+2+2 = 6 < 7.
    assert solve(adj, (0, 0, 1, 1), 10)[0] == INFEASIBLE
    for d in [(0, 1, 1, 1), (0, 0, 1, 2), (0, 0, 0, 3)]:
        st, col = solve(adj, d, 10)
        assert st == FEASIBLE
        n, vadj = vc.read_graph(K7, 1)
        assert vc.check_coloring(n, vadj, "".join(map(str, col)), d)


def test_independent_checker_can_fail():
    n, adj = vc.read_graph(K7, 1)
    assert not vc.check_coloring(n, adj, "0000000", (0, 0, 1, 2))
    assert not vc.check_coloring(n, adj, "012", (0, 0, 1, 2))        # wrong length
    assert not vc.check_coloring(n, adj, "0123456", (0, 0, 1, 2))    # colour out of range
    # colour 3 class {3,4,5,6} induces K_4: defect 3 is allowed, 2 is not
    assert vc.check_coloring(n, adj, "0123333", (0, 0, 0, 3))
    assert not vc.check_coloring(n, adj, "0123333", (0, 0, 1, 2))


def _run(tmp_path, lines, defects):
    inp = tmp_path / "in.txt"
    inp.write_text("\n".join(lines) + "\n")
    out = tmp_path / "res"
    import run_census
    rc = run_census.main(["--input", str(inp), "--order", "7", "--defects", *defects,
                          "--out-dir", str(out), "--jobs", "1", "--time-limit", "5",
                          "--retry-time-limit", "0"])
    return rc, inp, out


def test_end_to_end_and_tamper(tmp_path):
    rc, inp, out = _run(tmp_path, [K7], ["0,0,1,2", "0,0,1,1"])
    assert rc == 2  # (0,0,1,1) is not satisfied
    good = out / "n7" / "d0012" / "shard0000-0001.json"
    bad = out / "n7" / "d0011" / "shard0000-0001.json"
    m = json.loads(good.read_text())
    assert m["counts"] == {"FEASIBLE": 1, "INFEASIBLE": 0, "UNKNOWN": 0}
    lines = inp.read_text().split("\n")
    assert vc.verify(str(good), lines)[0]
    assert not vc.verify(str(bad), lines)[0]
    mb = json.loads(bad.read_text())
    assert mb["counts"]["INFEASIBLE"] == 1
    nf = (out / "n7" / "d0011" / "shard0000-0001.nonfeasible.jsonl").read_text()
    assert json.loads(nf)["status"] == "INFEASIBLE"

    # a different input stream must fail the hash/count checks
    assert not vc.verify(str(good), [K7, K7])[0]
    # a tampered certificate must fail
    cert = out / "n7" / "d0012" / "shard0000-0001.cert.gz"
    with gzip.open(cert, "wt") as f:
        f.write("0000000\n")
    assert not vc.verify(str(good), lines)[0]


SURFTRI_SRC = os.path.join(ROOT, "surftri")


@pytest.mark.skipif(shutil.which("gcc") is None or shutil.which("make") is None,
                    reason="needs gcc and make to build surftri")
def test_small_census_counts(tmp_path):
    """Build surftri and check the published torus counts for n = 7, 8, 9."""
    b = tmp_path / "surftri"
    shutil.copytree(SURFTRI_SRC, b)
    subprocess.run(["make", "surftri"], cwd=b, check=True, capture_output=True)
    expected = {7: 1, 8: 7, 9: 112}
    for n, cnt in expected.items():
        p = subprocess.run(["./surftri", "-a", str(n), "1"], cwd=b, check=True,
                           capture_output=True, text=True)
        lines = [s for s in p.stdout.split("\n") if s.strip()]
        assert len(lines) == cnt
        for s in lines:
            parse_surftri_ascii(s)


def test_make_tables_certification_logic(tmp_path):
    import make_tables
    rc, inp, out = _run(tmp_path, [K7], ["0,0,1,2"])
    assert rc == 0
    man = out / "n7" / "d0012" / "shard0000-0001.json"
    lines = inp.read_text().split("\n")
    gen = tmp_path / "gen"
    # no verification report yet: not certified
    make_tables.main([str(out), "--out", str(gen)])
    s = json.loads((gen / "summary.json").read_text())
    assert s["rows"][0]["certified"] is False and s["n0"]["(0,0,1,2)"] is None
    ok, rep = vc.verify(str(man), lines)
    (out / "n7" / "verify_0000.jsonl").write_text(json.dumps(rep) + "\n")
    make_tables.main([str(out), "--out", str(gen)])
    s = json.loads((gen / "summary.json").read_text())
    assert s["rows"][0]["certified"] is True and s["n0"]["(0,0,1,2)"] == 7
    assert "at most $7$ vertices" in (gen / "computational_proposition.tex").read_text()
    # a shard set with a gap is never certified
    m = json.loads(man.read_text())
    m["shard"] = "1/2"
    man.write_text(json.dumps(m))
    make_tables.main([str(out), "--out", str(gen)])
    s = json.loads((gen / "summary.json").read_text())
    assert s["rows"][0]["certified"] is False
