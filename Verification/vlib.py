"""vlib -- LC-orbit verification library (independent of gsc).

Graphs are tuples of N bitmasks: bit u of adj[v] is set iff edge (v, u) exists.
Canonical key: BLISS canonical labelling (igraph), upper triangle of the
canonical adjacency matrix packed into a C(N,2)-bit integer (45 bits for N=10).
|Aut| is computed with BLISS and checked to divide N!.
"""
from __future__ import annotations

import hashlib
import json
import random
import re
from collections import deque
from math import comb, factorial

import igraph as ig
import numpy as np

SH = "fl"  # BLISS splitting heuristic


# ----------------------------------------------------------------------------
# Parameters
# ----------------------------------------------------------------------------
def c_connected_labelled(n: int) -> int:
    """Number of connected labelled graphs on n vertices (exact integers)."""
    c = {}
    for m in range(1, n + 1):
        c[m] = 2 ** comb(m, 2) - sum(
            comb(m - 1, k - 1) * c[k] * 2 ** comb(m - k, 2) for k in range(1, m)
        )
    return c[n]


class Params:
    def __init__(self, N: int):
        self.N = N
        self.bits = comb(N, 2)
        self.fact = factorial(N)
        self.cN = c_connected_labelled(N)
        self.full = (1 << N) - 1
        self.BIT = [[0] * N for _ in range(N)]
        self.PAIRS = []
        idx = 0
        for i in range(N):
            for j in range(i + 1, N):
                self.BIT[i][j] = self.BIT[j][i] = 1 << idx
                self.PAIRS.append((i, j))
                idx += 1


# ----------------------------------------------------------------------------
# Bitmask graph primitives
# ----------------------------------------------------------------------------
def edges_of(adj):
    out = []
    ap = out.append
    for u, m in enumerate(adj):
        m >>= u + 1
        v = u + 1
        while m:
            if m & 1:
                ap((u, v))
            m >>= 1
            v += 1
    return out


def adj_from_edges(edges, N):
    a = [0] * N
    for u, v in edges:
        a[u] |= 1 << v
        a[v] |= 1 << u
    return tuple(a)


def lc(adj, v):
    """Local complementation at v: for u in N(v): adj[u] ^= N(v) & ~(1<<u)."""
    nb = adj[v]
    if nb & (nb - 1) == 0:  # degree <= 1: LC is the identity
        return adj
    a = list(adj)
    m = nb
    while m:
        low = m & -m
        a[low.bit_length() - 1] ^= nb & ~low
        m ^= low
    return tuple(a)


def lc_identity(adj, v):  # used only by fault injection #8
    return adj


def is_connected(adj, N):
    """Bitmask flood fill from vertex 0; True iff all N vertices reached."""
    full = (1 << N) - 1
    seen = 1
    frontier = 1
    while frontier:
        nb = 0
        m = frontier
        while m:
            low = m & -m
            nb |= adj[low.bit_length() - 1]
            m ^= low
        frontier = nb & ~seen
        seen |= nb
    return seen == full


def permute(adj, p):
    """Relabel: vertex u -> p[u]."""
    N = len(adj)
    new = [0] * N
    for u in range(N):
        m = adj[u]
        t = 0
        while m:
            low = m & -m
            t |= 1 << p[low.bit_length() - 1]
            m ^= low
        new[p[u]] = t
    return tuple(new)


def random_graph(rng: random.Random, N: int, p: float | None = None):
    if p is None:
        p = rng.random()
    return adj_from_edges(
        [(u, v) for u in range(N) for v in range(u + 1, N) if rng.random() < p], N
    )


def random_connected_graph(rng: random.Random, N: int, p: float):
    while True:
        a = random_graph(rng, N, p)
        if is_connected(a, N):
            return a


def random_perm(rng: random.Random, N: int):
    p = list(range(N))
    rng.shuffle(p)
    return p


# ----------------------------------------------------------------------------
# Canonical key and automorphisms (igraph / BLISS)
# ----------------------------------------------------------------------------
_Graph = ig.Graph


def key_of(adj, P: Params):
    e = edges_of(adj)
    perm = _Graph(n=P.N, edges=e).canonical_permutation(sh=SH)
    return _pack(e, perm, P)


def _pack(e, perm, P):
    # canonical label of vertex x is its position in perm
    q = [0] * P.N
    for i, x in enumerate(perm):
        q[x] = i
    B = P.BIT
    k = 0
    for u, v in e:
        k |= B[q[u]][q[v]]
    return k


def aut_count(g, P: Params):
    a = g.count_automorphisms(sh=SH)
    ai = int(round(a))
    if ai < 1 or P.fact % ai != 0:
        raise ArithmeticError(f"|Aut|={a} does not divide {P.N}!")
    return ai


def key_aut(adj, P: Params):
    e = edges_of(adj)
    g = _Graph(n=P.N, edges=e)
    perm = g.canonical_permutation(sh=SH)
    return _pack(e, perm, P), aut_count(g, P)


def decode_key(key, P: Params):
    return adj_from_edges(
        [P.PAIRS[i] for i in range(P.bits) if (key >> i) & 1], P.N
    )


def aut_orbits(adj, P: Params):
    """Vertex orbits of Aut(G) (union-find over BLISS generators)."""
    gens = _Graph(n=P.N, edges=edges_of(adj)).automorphism_group(sh=SH)
    par = list(range(P.N))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for g in gens:
        for i, j in enumerate(g):
            a, b = f(i), f(j)
            if a != b:
                par[a] = b
    groups = {}
    for v in range(P.N):
        groups.setdefault(f(v), []).append(v)
    return sorted(groups.values())


# ----------------------------------------------------------------------------
# Table parsing (columns 0, 1, 2, 12; 0-indexed)
# ----------------------------------------------------------------------------
_EDGE_RE = re.compile(r"(\d+)-(\d+)")


def parse_table(path):
    rows = {}
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            c = line.split("\t")
            cid = int(c[0])
            edges = [(int(u), int(v)) for u, v in _EDGE_RE.findall(c[12])]
            rows[cid] = dict(size=int(c[1]), nq=int(c[2]), rep_edges=edges)
    return rows


def rep_a1(edges, N):
    """A1 applied to a table representative."""
    seen = set()
    for u, v in edges:
        if u == v or not (0 <= u < N and 0 <= v < N):
            return False, "bad vertex/loop"
        p = (min(u, v), max(u, v))
        if p in seen:
            return False, "duplicate edge"
        seen.add(p)
    a = adj_from_edges(edges, N)
    if not is_connected(a, N):
        return False, "disconnected"
    return True, ""


# ----------------------------------------------------------------------------
# Per-file check: A1 (per node), C1, C2, C3, C4
# ----------------------------------------------------------------------------
def parse_nodes(nodes, N):
    """Return (adjs, a1_ok list, a1_reason list)."""
    adjs, oks, why = [], [], []
    for n in nodes:
        ok, reason = True, ""
        a = [0] * N
        seen = set()
        edges = n.get("edges") if isinstance(n, dict) else None
        if not isinstance(edges, list):
            ok, reason, edges = False, "no edge list", []
        for e in edges:
            if not (isinstance(e, list) and len(e) == 3 and all(type(x) is int for x in e)):
                ok, reason = False, f"malformed edge {e!r}"
                continue
            u, v, w = e
            if u == v:
                ok, reason = False, f"loop {e}"
                continue
            if not (0 <= u < N and 0 <= v < N):
                ok, reason = False, f"vertex out of range {e}"
                continue
            p = (min(u, v), max(u, v))
            if p in seen:
                ok, reason = False, f"duplicate edge {e}"
                continue
            if w != 1:
                ok, reason = False, f"weight != 1 {e}"
            seen.add(p)
            a[u] |= 1 << v
            a[v] |= 1 << u
        a = tuple(a)
        if ok and not is_connected(a, N):
            ok, reason = False, "disconnected (graph connectivity)"
        adjs.append(a)
        oks.append(ok)
        why.append(reason)
    return adjs, oks, why


def check_orbit(raw: bytes, cid, expected, rep_edges, P: Params, lc_fn=lc,
                aut_skip=False, max_wit=20):
    """Exhaustive per-file test.  Returns (row, keys uint64[], auts int32[], ext)."""
    N = P.N
    row = dict(class_id=cid, expected_size=expected, nodes=0, distinct_keys=0,
               rep_ok=False, closure_violations=0, unreached=0, links_total=0,
               link_fails=0, link_label_only=0, file_link_components=0,
               verdict="FAIL", first_witness="",
               sha256_of_input=hashlib.sha256(raw).hexdigest(), seconds=0.0)
    ext = dict(json_ok=False, ids_ok=False, count_ok=False, a1_fail=0,
               rep_literal_equal=None, rep_in_S=False, link_format_issues=0,
               link_fail_kinds={}, link_directions={}, unreached_ids=[], c1_dups=0, aut_skip=aut_skip,
               lc_calls=0, witnesses=[])
    W = ext["witnesses"]

    def wit(test, **kw):
        if len(W) < max_wit:
            W.append(dict(test=test, class_id=cid, **kw))

    empty = (np.zeros(0, np.uint64), np.zeros(0, np.int32))

    # ---- C1: JSON well-formed --------------------------------------------
    try:
        data = json.loads(raw)
    except Exception as e:
        wit("C1", error=f"JSON parse error: {str(e)[:200]}")
        row["first_witness"] = json.dumps(W[0])
        return row, empty[0], empty[1], ext
    if not (isinstance(data, dict) and isinstance(data.get("nodes"), list)
            and isinstance(data.get("links"), list)):
        wit("C1", error="missing 'nodes' or 'links'")
        row["first_witness"] = json.dumps(W[0])
        return row, empty[0], empty[1], ext
    ext["json_ok"] = True
    nodes, links = data["nodes"], data["links"]
    del data
    k = len(nodes)
    row["nodes"] = k
    ext["count_ok"] = k == expected
    if not ext["count_ok"]:
        wit("C1", error=f"node count {k} != table |C_i| {expected}")
    ids = [n.get("id") if isinstance(n, dict) else None for n in nodes]
    ext["ids_ok"] = all(type(x) is int for x in ids) and sorted(ids) == list(range(k))
    if ext["ids_ok"]:
        id2pos = {nid: i for i, nid in enumerate(ids)}
    else:
        wit("C1", error="node ids are not exactly 0..k-1")
        id2pos = {i: i for i in range(k)}

    # ---- A1 per node --------------------------------------------------------
    adjs, oks, why = parse_nodes(nodes, N)
    del nodes
    for i, ok in enumerate(oks):
        if not ok:
            ext["a1_fail"] += 1
            wit("A1", node_id=ids[i], reason=why[i])

    # ---- keys, |Aut|; C1 distinctness --------------------------------------
    keys = np.empty(k, np.uint64)
    auts = np.empty(k, np.int32)
    S = {}
    for i, a in enumerate(adjs):
        kk, au = key_aut(a, P)
        keys[i] = kk
        auts[i] = au
        if kk in S:
            ext["c1_dups"] += 1
            wit("C1", error="duplicate key within file",
                node_ids=[ids[S[kk]], ids[i]], key=kk)
        else:
            S[kk] = i
    row["distinct_keys"] = len(S)

    # ---- C2: representative ------------------------------------------------
    pos0 = id2pos.get(0)
    rep_adj = adj_from_edges(rep_edges, N)
    rep_key = key_of(rep_adj, P)
    ext["rep_in_S"] = rep_key in S
    row["rep_ok"] = bool(pos0 is not None and int(keys[pos0]) == rep_key and ext["rep_in_S"])
    if pos0 is not None:
        ext["rep_literal_equal"] = adjs[pos0] == rep_adj
    if not row["rep_ok"]:
        wit("C2", error="key(table representative) != key(node 0)", rep_key=rep_key)

    # ---- C3: closure + orbit reachability ---------------------------------
    lcres = [None] * k
    out_edges = [None] * k
    viol = 0
    calls = 0
    allv = [[u] for u in range(N)]
    for i, a in enumerate(adjs):
        own = int(keys[i])
        r = [own] * N
        oe = set()
        groups = aut_orbits(a, P) if aut_skip else allv
        for g in groups:
            u = g[0]
            if (a[u] & (a[u] - 1)) == 0:  # degree <= 1
                continue
            kk = key_of(lc_fn(a, u), P)
            calls += 1
            for x in g:
                r[x] = kk
            j = S.get(kk)
            if j is None:
                viol += len(g)
                wit("C3", error="LC result not in file (closure)", node_id=ids[i],
                    u=u, result_key=kk)
            else:
                oe.add(j)
        lcres[i] = r
        out_edges[i] = oe
    ext["lc_calls"] = calls
    row["closure_violations"] = viol
    reached = 0
    if pos0 is not None and k:
        seen = bytearray(k)
        seen[pos0] = 1
        dq = deque([pos0])
        while dq:
            x = dq.popleft()
            for y in out_edges[x]:
                if not seen[y]:
                    seen[y] = 1
                    dq.append(y)
        reached = sum(seen)
        unr = [ids[i] for i in range(k) if not seen[i]]
    else:
        unr = list(ids)
    row["unreached"] = len(unr)
    ext["unreached_ids"] = unr[:100]
    if unr:
        wit("C3", error="orbit reachability: nodes not reached from node 0 by BFS",
            unreached_count=len(unr), unreached_ids=unr[:20])
    del out_edges

    # ---- C4: links ----------------------------------------------------------
    par = list(range(k))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    row["links_total"] = len(links)
    kinds = ext["link_fail_kinds"]
    for li, L in enumerate(links):
        ok_struct = (isinstance(L, dict) and L.get("source") in id2pos
                     and L.get("target") in id2pos and isinstance(L.get("equivs"), list))
        if ok_struct:
            groups = L["equivs"]
            verts = []
            for g in groups:
                if isinstance(g, list):
                    verts.extend(g)
                else:
                    ok_struct = False
            if not verts or not all(type(v) is int and 0 <= v < N for v in verts):
                ok_struct = False
        if not ok_struct:
            row["link_fails"] += 1
            kinds["bad_structure"] = kinds.get("bad_structure", 0) + 1
            wit("C4", error="malformed link", link_index=li)
            continue
        if len(groups) != 1 or L.get("ops") != ["LC"]:
            ext["link_format_issues"] += 1
            wit("C4-format", error="link does not have exactly one group / ops != ['LC']",
                link_index=li, link=L)
        s, t = id2pos[L["source"]], id2pos[L["target"]]
        a, b = find(s), find(t)
        if a != b:
            par[a] = b
        # links are stored undirected; accept the group in either direction
        ks, kt = int(keys[s]), int(keys[t])
        fwd = all(lcres[s][v] == kt for v in verts)
        rev = all(lcres[t][v] == ks for v in verts)
        dirs = ext["link_directions"]
        if fwd or rev:
            dname = "both" if fwd and rev else ("forward" if fwd else "reverse")
            dirs[dname] = dirs.get(dname, 0) + 1
            X, Y = (s, t) if fwd else (t, s)
            if any(lc_fn(adjs[X], v) != adjs[Y] for v in verts):
                row["link_label_only"] += 1
        else:
            wf = [w for w in range(N) if lcres[s][w] == kt]
            wr = [w for w in range(N) if lcres[t][w] == ks]
            kind = "wrong_vertex" if (wf or wr) else "wrong_target"
            row["link_fails"] += 1
            kinds[kind] = kinds.get(kind, 0) + 1
            wit("C4", error=kind, link_index=li, source=L["source"],
                target=L["target"], group=verts,
                working_vertices_forward=wf, working_vertices_reverse=wr)
    row["file_link_components"] = sum(1 for x in range(k) if find(x) == x)
    if k and row["file_link_components"] != 1:
        wit("C4", error="link graph not connected",
            components=row["file_link_components"])

    ok = (ext["json_ok"] and ext["ids_ok"] and ext["count_ok"]
          and row["distinct_keys"] == k and row["rep_ok"] and ext["a1_fail"] == 0
          and viol == 0 and row["unreached"] == 0 and row["link_fails"] == 0
          and row["file_link_components"] == 1)
    row["verdict"] = "PASS" if ok else "FAIL"
    row["first_witness"] = json.dumps(W[0]) if W else ""
    return row, keys, auts, ext


# ----------------------------------------------------------------------------
# Global tests (A2, A3) on arrays -- usable for toy and real data
# ----------------------------------------------------------------------------
def a2_sum(aut_arrays, P: Params):
    tot = 0
    for a in aut_arrays:
        a64 = np.asarray(a, dtype=np.int64)
        if np.any(P.fact % a64 != 0):
            raise ArithmeticError("|Aut| not dividing N!")
        tot += int((P.fact // a64).sum())
    return tot


def a3_duplicates(class_ids, key_arrays, max_report=50):
    """Global distinctness. Returns (n_total, n_dup, pairs[(cid,nid),(cid,nid)])."""
    keys = np.concatenate([np.asarray(k, np.uint64) for k in key_arrays]) \
        if key_arrays else np.zeros(0, np.uint64)
    cls = np.concatenate([np.full(len(k), c, np.int32) for c, k in zip(class_ids, key_arrays)]) \
        if key_arrays else np.zeros(0, np.int32)
    nid = np.concatenate([np.arange(len(k), dtype=np.int32) for k in key_arrays]) \
        if key_arrays else np.zeros(0, np.int32)
    order = np.argsort(keys, kind="stable")
    sk = keys[order]
    d = np.nonzero(sk[1:] == sk[:-1])[0]
    pairs = [((int(cls[order[i]]), int(nid[order[i]])),
              (int(cls[order[i + 1]]), int(nid[order[i + 1]]))) for i in d[:max_report]]
    return len(keys), int(len(d)), pairs, (sk, cls[order], nid[order])


# ----------------------------------------------------------------------------
# Toy dataset builder (used in P3 and unit tests)
# ----------------------------------------------------------------------------
def build_orbit_json(rep_adj, P: Params):
    """BFS over LC classes from rep_adj; emits gsc-like JSON bytes."""
    nodes = [rep_adj]
    keys = {key_of(rep_adj, P): 0}
    i = 0
    while i < len(nodes):
        a = nodes[i]
        for u in range(P.N):
            b = lc(a, u)
            kb = key_of(b, P)
            if kb not in keys:
                keys[kb] = len(nodes)
                nodes.append(b)
        i += 1
    links, seenpair = [], set()
    for i, a in enumerate(nodes):
        for g in aut_orbits(a, P):
            if (a[g[0]] & (a[g[0]] - 1)) == 0:
                continue
            t = keys[key_of(lc(a, g[0]), P)]
            if t != i and (min(i, t), max(i, t)) not in seenpair:
                seenpair.add((min(i, t), max(i, t)))
                links.append(dict(equivs=[g], ops=["LC"], source=i, target=t))
    data = dict(nodes=[dict(edges=[[u, v, 1] for u, v in edges_of(a)], id=i)
                       for i, a in enumerate(nodes)], links=links)
    return data


def drop_node(data, nid):
    """Delete node nid and its links; renumber ids contiguously."""
    keep = [n for n in data["nodes"] if n["id"] != nid]
    remap = {n["id"]: i for i, n in enumerate(keep)}
    nodes = [dict(n, id=remap[n["id"]]) for n in keep]
    links = [dict(L, source=remap[L["source"]], target=remap[L["target"]])
             for L in data["links"] if L["source"] != nid and L["target"] != nid]
    return dict(nodes=nodes, links=links)
