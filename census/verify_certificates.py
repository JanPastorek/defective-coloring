#!/usr/bin/env python3
"""Independent certificate checker.  Standard library only: it does not import
OR-Tools, NetworkX or any code from run_census.py / dc_core.py.

For a manifest M (written by run_census.py) and the same input stream the run
consumed, it checks that
  * the SHA-256 of the input graph lines equals M["input_sha256"],
  * the number of graphs equals M["n_graphs"],
  * the certificate's SHA-256 equals M["cert_sha256_uncompressed"],
  * every certificate line is a map phi: V -> {0,...,k-1} such that every
    vertex v with phi(v) = i has at most d_i neighbours of colour i, i.e.
    Delta(G[phi^{-1}(i)]) <= d_i,
  * every graph is a simple graph satisfying |E| = 3(|V| - 2 + 2g).
A '-' line (no coloring found) counts as unverified.

Exit status 0 iff every graph of every given manifest has a valid coloring
and all hashes and counts agree.

    surftri -a 12 1 0/1 | python census/verify_certificates.py results/n12/d0012/shard0000-0001.json
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import sys


def read_graph(s: str, genus: int):
    n_str, rot = s.split()
    n = int(n_str)
    rows = rot.split(",")
    if len(rows) != n:
        raise ValueError("bad vertex count")
    adj = [[ord(c) - 97 for c in r] for r in rows]
    edges = set()
    for v, nb in enumerate(adj):
        if len(set(nb)) != len(nb) or v in nb or any(not 0 <= u < n for u in nb):
            raise ValueError("not a simple graph")
        for u in nb:
            edges.add((min(u, v), max(u, v)))
    for v, nb in enumerate(adj):
        for u in nb:
            if v not in adj[u]:
                raise ValueError("asymmetric")
    if len(edges) != 3 * (n - 2 + 2 * genus):
        raise ValueError("Euler formula fails")
    return n, adj


def check_coloring(n, adj, cert: str, defects) -> bool:
    if len(cert) != n or not all(c.isdigit() and int(c) < len(defects) for c in cert):
        return False
    col = [int(c) for c in cert]
    for v in range(n):
        same = sum(1 for u in adj[v] if col[u] == col[v])
        if same > defects[col[v]]:
            return False
    return True


def verify(manifest_path: str, lines) -> tuple[bool, dict]:
    with open(manifest_path) as f:
        m = json.load(f)
    defects = m["defects"]
    cert_path = os.path.join(os.path.dirname(manifest_path), m["cert_file"])
    with gzip.open(cert_path, "rb") as f:
        raw = f.read()
    cert_ok_hash = hashlib.sha256(raw).hexdigest() == m["cert_sha256_uncompressed"]
    certs = raw.decode().split("\n")
    if certs and certs[-1] == "":
        certs.pop()
    h = hashlib.sha256()
    n_graphs = valid = invalid = 0
    for s in lines:
        s = s.strip()
        if not s or s.startswith("#"):
            continue
        h.update((s + "\n").encode())
        cert = certs[n_graphs] if n_graphs < len(certs) else "-"
        n_graphs += 1
        try:
            n, adj = read_graph(s, m["genus"])
        except ValueError:
            invalid += 1
            continue
        if check_coloring(n, adj, cert, defects):
            valid += 1
        else:
            invalid += 1
    rep = {
        "manifest": manifest_path,
        "defects": defects,
        "n_graphs": n_graphs,
        "valid_certificates": valid,
        "invalid_or_missing": invalid,
        "input_hash_ok": h.hexdigest() == m["input_sha256"],
        "count_ok": n_graphs == m["n_graphs"] == len(certs),
        "cert_hash_ok": cert_ok_hash,
    }
    ok = rep["input_hash_ok"] and rep["count_ok"] and rep["cert_hash_ok"] and invalid == 0 \
        and valid == n_graphs
    rep["ok"] = ok
    return ok, rep


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("manifests", nargs="+", help="manifests that share the same input stream")
    ap.add_argument("--input", default="-", help="surftri -a output, or - for stdin")
    a = ap.parse_args(argv)
    with (sys.stdin if a.input == "-" else open(a.input)) as f:
        lines = f.read().split("\n")
    all_ok = True
    for mp in a.manifests:
        ok, rep = verify(mp, lines)
        all_ok &= ok
        print(json.dumps(rep))
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
