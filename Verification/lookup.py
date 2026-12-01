"""lookup.py -- find the entanglement class (LC orbit file) of a 10-qubit graph state.

Input (choose one):
  --edges "0-1 1-2 2-3"   edge list on vertices 0..9 (separators: space, comma, ';')
  --graph6 STRING         graph6 string of a 10-vertex graph
  --file PATH             text file: one edge per line ("u v" or "u-v"),
                          or a 10x10 0/1 adjacency matrix, or JSON [[u, v], ...]
  --random K              K random connected graphs (demonstration)

Options:
  --one-based             vertices are numbered 1..10 instead of 0..9
  --method auto|index|search
      index  : binary search of the key in cache/global_sorted_*.npy
               (built by `verify.py global`)
      search : explore the LC orbit of the input until a class representative
               from the table is reached (needs only the table and orbit files)
      auto   : index if the cache exists, otherwise search
  --path                  also print an LC sequence that turns the input into the
                          class representative (always uses search)

Paths to the table and the orbit files are taken from verify.py.
"""
from __future__ import annotations

import argparse
import json
import random
import re
import sys
from collections import deque
from pathlib import Path

import numpy as np

import verify as VF
import vlib as V

N = 10
P = V.Params(N)


# ----------------------------------------------------------------------------
# Input parsing
# ----------------------------------------------------------------------------
def graph6_decode(s):
    s = s.strip()
    if s.startswith(">>graph6<<"):
        s = s[10:]
    n = ord(s[0]) - 63
    if not 0 < n <= 62:
        raise ValueError("only graph6 strings with 1..62 vertices are supported")
    bits = []
    for ch in s[1:]:
        x = ord(ch) - 63
        if not 0 <= x < 64:
            raise ValueError(f"invalid graph6 character {ch!r}")
        bits.extend((x >> (5 - i)) & 1 for i in range(6))
    edges, k = [], 0
    for j in range(1, n):
        for i in range(j):
            if k < len(bits) and bits[k]:
                edges.append((i, j))
            k += 1
    if len(bits) < k:
        raise ValueError("graph6 string too short")
    return n, edges


def graph6_encode(adj):
    n = len(adj)
    bits = [(adj[i] >> j) & 1 for j in range(1, n) for i in range(j)]
    bits += [0] * (-len(bits) % 6)
    return chr(n + 63) + "".join(chr(63 + int("".join(map(str, bits[i:i + 6])), 2))
                                 for i in range(0, len(bits), 6))


def parse_edge_text(text):
    pairs = re.findall(r"(\d+)\s*[-\s,]\s*(\d+)", text)
    return [(int(u), int(v)) for u, v in pairs]


def parse_file(path):
    text = Path(path).read_text(encoding="utf-8").strip()
    if text.startswith("[") or text.startswith("{"):
        d = json.loads(text)
        if isinstance(d, dict):
            d = d.get("edges", [])
        return [(int(e[0]), int(e[1])) for e in d]
    rows = [r.replace(",", " ").split() for r in text.splitlines() if r.strip()]
    if len(rows) == N and all(len(r) == N and set(r) <= {"0", "1"} for r in rows):
        M = [[int(x) for x in r] for r in rows]
        for i in range(N):
            if M[i][i]:
                raise ValueError(f"adjacency matrix has a 1 on the diagonal (row {i})")
            for j in range(N):
                if M[i][j] != M[j][i]:
                    raise ValueError(f"adjacency matrix is not symmetric at ({i},{j})")
        return [(i, j) for i in range(N) for j in range(i + 1, N) if M[i][j]]
    return parse_edge_text(text)


def to_adj(edges, one_based=False):
    off = 1 if one_based else 0
    a = [0] * N
    for u, v in edges:
        u, v = u - off, v - off
        if not (0 <= u < N and 0 <= v < N):
            raise ValueError(f"vertex out of range in edge ({u + off},{v + off}); "
                             f"expected {off}..{N - 1 + off}")
        if u == v:
            raise ValueError(f"self-loop at vertex {u + off}")
        a[u] |= 1 << v
        a[v] |= 1 << u
    return tuple(a)


def components(adj):
    left, comps = set(range(N)), []
    while left:
        s = min(left)
        seen, dq = {s}, deque([s])
        while dq:
            x = dq.popleft()
            for y in range(N):
                if (adj[x] >> y) & 1 and y not in seen:
                    seen.add(y)
                    dq.append(y)
        comps.append(sorted(seen))
        left -= seen
    return comps


# ----------------------------------------------------------------------------
# Lookup
# ----------------------------------------------------------------------------
_TABLE = {}
_REP = {}
_IDX = {}


def table():
    if not _TABLE:
        _TABLE.update(V.parse_table(VF.TABLE))
    return _TABLE


def rep_keys():
    if not _REP:
        for c, r in table().items():
            _REP[V.key_of(V.adj_from_edges(r["rep_edges"], N), P)] = c
    return _REP


def index_available():
    return all((VF.CACHE / f"global_sorted_{x}.npy").exists() for x in ("keys", "cls", "nid"))


def by_index(key):
    if not _IDX:
        for x in ("keys", "cls", "nid"):
            _IDX[x] = np.load(VF.CACHE / f"global_sorted_{x}.npy", mmap_mode="r")
    k = _IDX["keys"]
    i = int(np.searchsorted(k, np.uint64(key)))
    if i < len(k) and int(k[i]) == key:
        return int(_IDX["cls"][i])
    return None


def by_search(adj):
    """BFS over the LC orbit of adj; returns (class id, LC vertex sequence, end graph)."""
    reps = rep_keys()
    k0 = V.key_of(adj, P)
    prev = {k0: None}
    dq = deque([(adj, k0)])
    while dq:
        a, k = dq.popleft()
        if k in reps:
            seq = []
            x = k
            while prev[x] is not None:
                x, v = prev[x]
                seq.append(v)
            seq.reverse()
            b = adj
            for v in seq:
                b = V.lc(b, v)
            return reps[k], seq, b
        for v in range(N):
            if a[v] & (a[v] - 1) == 0:
                continue
            b = V.lc(a, v)
            kb = V.key_of(b, P)
            if kb not in prev:
                prev[kb] = (k, v)
                dq.append((b, kb))
    return None, None, None


def iso_map(a, b):
    """Vertex map m with permute(a, m) == b (a and b must be isomorphic)."""
    def labels(x):
        perm = V._Graph(n=N, edges=V.edges_of(x)).canonical_permutation(sh=V.SH)
        lab = [0] * N
        for i, u in enumerate(perm):
            lab[u] = i
        return lab, perm

    la, _ = labels(a)
    _, pb = labels(b)
    m = [pb[la[u]] for u in range(N)]
    if V.permute(a, m) != b:
        raise RuntimeError("isomorphism check failed")
    return m


def orbit_file_nodes(cid):
    d = json.loads((VF.PAR / f"orbit_{cid}.json").read_bytes())
    return [(n["id"], V.adj_from_edges([e[:2] for e in n["edges"]], N)) for n in d["nodes"]]


def lookup(adj, method="auto", want_path=False):
    key = V.key_of(adj, P)
    out = dict(key=key, method=None, class_id=None)
    if method == "auto":
        method = "index" if index_available() and not want_path else "search"
    if want_path:
        method = "search"
    if method == "index":
        if not index_available():
            raise SystemExit("index not found: run `verify.py run` and `verify.py global` first, "
                             "or use --method search")
        cid, seq, end = by_index(key), None, None
    else:
        cid, seq, end = by_search(adj)
    out.update(method=method, class_id=cid)
    if cid is None:
        return out
    T = table()
    out["orbit_size"] = T[cid]["size"]
    out["file"] = str(VF.PAR / f"orbit_{cid}.json")
    nodes = orbit_file_nodes(cid)
    hit = [(nid, b) for nid, b in nodes if V.key_of(b, P) == key]
    if hit:
        nid, b = hit[0]
        out["node_id"] = nid
        out["node_edges"] = V.edges_of(b)
        out["qubit_map_to_node"] = iso_map(adj, b)
    if seq is not None:
        rep = dict(nodes)[0]
        out["lc_sequence"] = seq
        out["qubit_map_after_lc_to_node0"] = iso_map(end, rep)
    return out


# ----------------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------------
def fmt_edges(edges, off):
    return " ".join(f"{u + off}-{v + off}" for u, v in edges)


def report(adj, res, off):
    print(f"input graph      : {fmt_edges(V.edges_of(adj), off)}")
    print(f"graph6           : {graph6_encode(adj)}")
    print(f"canonical key    : {res['key']}")
    if res["class_id"] is None:
        print("class            : NOT FOUND")
        return
    print(f"class (LC orbit) : {res['class_id']}   (method: {res['method']})")
    print(f"orbit size       : {res['orbit_size']} graphs")
    print(f"orbit file       : {res['file']}")
    if "node_id" in res:
        print(f"stored as node   : {res['node_id']}   edges: {fmt_edges(res['node_edges'], off)}")
        m = res["qubit_map_to_node"]
        print("qubit relabelling: " + ", ".join(f"{u + off}->{m[u] + off}" for u in range(N)))
    if "lc_sequence" in res:
        seq = [v + off for v in res["lc_sequence"]]
        m = res["qubit_map_after_lc_to_node0"]
        steps = f"LC at qubits {seq} (in order), then" if seq else "no LC needed;"
        print(f"LC sequence      : {steps} relabel "
              + ", ".join(f"{u + off}->{m[u] + off}" for u in range(N))
              + " -> class representative (node 0)")


def main():
    ap = argparse.ArgumentParser(description="Find the LC-orbit class of a 10-qubit graph state.")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--edges")
    g.add_argument("--graph6")
    g.add_argument("--file")
    g.add_argument("--random", type=int, metavar="K")
    ap.add_argument("--one-based", action="store_true")
    ap.add_argument("--method", choices=("auto", "index", "search"), default="auto")
    ap.add_argument("--path", action="store_true")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    off = 1 if a.one_based else 0

    if a.random:
        rng = random.Random(a.seed)
        for i in range(a.random):
            adj = V.random_connected_graph(rng, N, rng.uniform(0.15, 0.9))
            res = lookup(adj, a.method, a.path)
            print(f"--- random graph {i + 1}")
            report(adj, res, off)
        return

    try:
        if a.edges is not None:
            edges = parse_edge_text(a.edges)
        elif a.graph6 is not None:
            n, edges = graph6_decode(a.graph6)
            if n != N:
                raise ValueError(f"graph6 string has {n} vertices; the dataset is for {N}")
            adj = to_adj(edges, False)
        else:
            edges = parse_file(a.file)
        if a.graph6 is None:
            adj = to_adj(edges, a.one_based)
    except (ValueError, OSError, json.JSONDecodeError) as e:
        sys.exit(f"input error: {e}")

    if not V.is_connected(adj, N):
        comps = [[v + off for v in c] for c in components(adj)]
        print(f"input graph : {fmt_edges(V.edges_of(adj), off)}")
        print(f"not connected; components: {comps}")
        print("The dataset holds connected 10-vertex graphs only. A disconnected graph state is "
              "a product of the states of its components; look each component up separately.")
        sys.exit(2)
    report(adj, lookup(adj, a.method, a.path), off)


if __name__ == "__main__":
    main()
