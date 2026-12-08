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


def verify_many(manifest_paths, lines) -> list[tuple[bool, dict]]:
    """Check several manifests that share one input stream, in one streaming pass.

    Each graph is parsed once; certificates are read line by line from the
    gzip files, so memory does not grow with the number of graphs."""
    ms, certs, chash, st = [], [], [], []
    for mp in manifest_paths:
        with open(mp) as f:
            m = json.load(f)
        ms.append(m)
        certs.append(gzip.open(os.path.join(os.path.dirname(mp), m["cert_file"]), "rb"))
        chash.append(hashlib.sha256())
        st.append({"valid": 0, "invalid": 0, "n_certs": 0})
    genus = {m["genus"] for m in ms}
    if len(genus) != 1:
        raise ValueError("manifests disagree on the genus")
    genus = genus.pop()
    h = hashlib.sha256()
    n_graphs = 0
    try:
        for s in lines:
            s = s.strip()
            if not s or s.startswith("#"):
                continue
            h.update((s + "\n").encode())
            n_graphs += 1
            try:
                n, adj = read_graph(s, genus)
            except ValueError:
                n = None
            for m, cf, ch, t in zip(ms, certs, chash, st):
                raw = cf.readline()
                if raw:
                    ch.update(raw)
                    t["n_certs"] += 1
                cert = raw.decode().rstrip("\n") if raw else "-"
                if n is not None and check_coloring(n, adj, cert, m["defects"]):
                    t["valid"] += 1
                else:
                    t["invalid"] += 1
        for cf, ch, t in zip(certs, chash, st):
            for raw in cf:            # certificate lines beyond the input
                ch.update(raw)
                t["n_certs"] += 1
    finally:
        for cf in certs:
            cf.close()
    out = []
    for mp, m, ch, t in zip(manifest_paths, ms, chash, st):
        rep = {
            "manifest": mp,
            "defects": m["defects"],
            "n_graphs": n_graphs,
            "valid_certificates": t["valid"],
            "invalid_or_missing": t["invalid"],
            "input_hash_ok": h.hexdigest() == m["input_sha256"],
            "count_ok": n_graphs == m["n_graphs"] == t["n_certs"],
            "cert_hash_ok": ch.hexdigest() == m["cert_sha256_uncompressed"],
        }
        ok = rep["input_hash_ok"] and rep["count_ok"] and rep["cert_hash_ok"] \
            and t["invalid"] == 0 and t["valid"] == n_graphs
        rep["ok"] = ok
        out.append((ok, rep))
    return out


def verify(manifest_path: str, lines) -> tuple[bool, dict]:
    return verify_many([manifest_path], lines)[0]


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("manifests", nargs="+", help="manifests that share the same input stream")
    ap.add_argument("--input", default="-", help="surftri -a output, or - for stdin")
    a = ap.parse_args(argv)
    with (sys.stdin if a.input == "-" else open(a.input)) as f:
        res = verify_many(a.manifests, f)
    all_ok = True
    for ok, rep in res:
        all_ok &= ok
        print(json.dumps(rep))
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
