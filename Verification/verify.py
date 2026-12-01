"""verify.py -- independent verification of the n = 10 LC-orbit dataset.

Subcommands:
  selftest            P1-P4 (exits non-zero if any fails)
  p5                  fault injection on copied files (faultlab/)
  bench               timing of a large and a small class, full-run estimate
  autskip             C3 with and without automorphism-orbit skipping (50 files)
  run [--workers 2]   C1-C4 (+ per-node A1) over all files, resumable
  global              A1-A3, writes per_class.csv
  p5array             fault injection on the key arrays (needs `global`)
  sampled             B1-B3
Inputs are only read; all output is written next to this file.
"""
from __future__ import annotations

import argparse
import csv
import json
import multiprocessing as mp
import os
import platform
import random
import shutil
import sys
import time
from collections import deque
from pathlib import Path

import numpy as np

import vlib as V

BASE = Path(__file__).resolve().parent
PROJ = BASE.parent

# ============================================================================
# INPUT PATHS -- edit these two lines to point at your copies of the data.
# Relative paths are taken relative to this folder.
# They can also be set with the environment variables VERIFY_TABLE and
# VERIFY_RESULTS, which take priority over the lines below.
# ============================================================================
TABLE_PATH = "../Orbital Search/entanglement10.txt"
RESULTS_PATH = "../Orbital Search/results/parallel"
# ============================================================================


def _resolve(p):
    p = Path(p).expanduser()
    return (p if p.is_absolute() else BASE / p).resolve()


TABLE = _resolve(os.environ.get("VERIFY_TABLE", TABLE_PATH))
PAR = _resolve(os.environ.get("VERIFY_RESULTS", RESULTS_PATH))
CACHE = BASE / "cache"
RESULTS = BASE / "results.jsonl"
SUMMARY = BASE / "global_summary.json"
PER_CLASS = BASE / "per_class.csv"
FAULTLAB = BASE / "faultlab"

N = 10
SEEDS = dict(P1=101, P2=102, P3=103, P4=104, P5=105, B1=201, B2=202, B3=203)
CSV_COLS = ["class_id", "expected_size", "nodes", "distinct_keys", "rep_ok",
            "closure_violations", "unreached", "links_total", "link_fails",
            "link_label_only", "file_link_components", "verdict", "first_witness",
            "sha256_of_input", "seconds"]


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def load_summary():
    if SUMMARY.exists():
        return json.loads(SUMMARY.read_text(encoding="utf-8"))
    return {}


def update_summary(section, value):
    s = load_summary()
    s[section] = value
    s["versions"] = versions()
    tmp = SUMMARY.with_suffix(".tmp")
    tmp.write_text(json.dumps(s, indent=2, default=str), encoding="utf-8")
    os.replace(tmp, SUMMARY)


def versions():
    import igraph
    import networkx
    return dict(python=sys.version, platform=platform.platform(),
                igraph=igraph.__version__, numpy=np.__version__,
                networkx=networkx.__version__,
                canonical_form="igraph/BLISS canonical_permutation(sh='fl'), "
                               "upper triangle packed row-major into 45 bits",
                table=str(TABLE), results=str(PAR))


def check_inputs():
    """Table and results-folder preconditions. Returns the parsed table."""
    if not TABLE.is_file():
        sys.exit(f"class table not found: {TABLE}\nEdit TABLE_PATH at the top of verify.py")
    if not PAR.is_dir():
        sys.exit(f"results folder not found: {PAR}\nEdit RESULTS_PATH at the top of verify.py")
    P = V.Params(N)
    assert V.c_connected_labelled(4) == 38
    assert P.cN == 34_496_488_594_816, P.cN
    T = V.parse_table(TABLE)
    ids = sorted(T)
    assert len(T) == 3132, len(T)
    assert ids == list(range(587, 3719)), "ids not contiguous 587..3718"
    assert all(r["nq"] == 10 for r in T.values()), "column 2 != 10"
    assert sum(r["size"] for r in T.values()) == 11_716_571
    big = max(T, key=lambda c: T[c]["size"])
    assert (big, T[big]["size"]) == (3602, 27356)
    assert T[587]["size"] == 2
    files = {p.name for p in PAR.glob("orbit_*.json") if p.is_file()}
    want = {f"orbit_{c}.json" for c in ids}
    assert files == want, f"orbit files differ: extra={sorted(files - want)[:5]} missing={sorted(want - files)[:5]}"
    return T


def ignored_inputs():
    """Entries of the results folder that are not top-level orbit files."""
    other = sorted(p.name for p in PAR.iterdir() if not (p.is_file() and p.name.startswith("orbit_")
                                                          and p.suffix == ".json"))
    return dict(table=str(TABLE), results=str(PAR), other_entries=other)


# ----------------------------------------------------------------------------
# P1-P4
# ----------------------------------------------------------------------------
def p1(n=100_000):
    P = V.Params(N)
    rng = random.Random(SEEDS["P1"])
    inv_fail = rt_fail = range_fail = 0
    wit = None
    for _ in range(n):
        a = V.random_graph(rng, N)
        k = V.key_of(a, P)
        if not (0 <= k < 1 << P.bits):
            range_fail += 1
        b = V.permute(a, V.random_perm(rng, N))
        if V.key_of(b, P) != k:
            inv_fail += 1
            wit = wit or dict(edges=V.edges_of(a))
        d = V.decode_key(k, P)
        if V.key_of(d, P) != k or len(V.edges_of(d)) != len(V.edges_of(a)):
            rt_fail += 1
            wit = wit or dict(roundtrip=V.edges_of(a))
    ok = inv_fail == rt_fail == range_fail == 0
    return dict(test="P1", samples=n, seed=SEEDS["P1"], invariance_failures=inv_fail,
                roundtrip_failures=rt_fail, range_failures=range_fail,
                witness=wit, result="PASS" if ok else "FAIL")


def nx_lc(G, v):
    import itertools
    H = G.copy()
    for x, y in itertools.combinations(sorted(G.neighbors(v)), 2):
        if H.has_edge(x, y):
            H.remove_edge(x, y)
        else:
            H.add_edge(x, y)
    return H


def p2(n=10_000):
    import networkx as nx
    rng = random.Random(SEEDS["P2"])
    out = dict(test="P2", seed=SEEDS["P2"], samples=n)
    path = V.adj_from_edges([(0, 1), (1, 2), (2, 3)], 4)
    paw = V.adj_from_edges([(0, 1), (1, 2), (2, 3), (0, 2)], 4)
    out["path_to_paw"] = V.lc(path, 1) == paw
    inv_fail = deg_fail = nx_fail = 0
    for _ in range(n):
        a = V.random_graph(rng, N)
        G = nx.Graph()
        G.add_nodes_from(range(N))
        G.add_edges_from(V.edges_of(a))
        for v in range(N):
            b = V.lc(a, v)
            if V.lc(b, v) != a:
                inv_fail += 1
            if a[v].bit_count() <= 1 and b != a:
                deg_fail += 1
            H = nx_lc(G, v)
            if {tuple(sorted(e)) for e in H.edges()} != set(V.edges_of(b)):
                nx_fail += 1
    out.update(involution_failures=inv_fail, degle1_failures=deg_fail,
               networkx_mismatches=nx_fail)
    ok = out["path_to_paw"] and inv_fail == deg_fail == nx_fail == 0
    out["result"] = "PASS" if ok else "FAIL"
    return out


def run_toy(datasets, table, P):
    """Run C1-C4 per file and A1-A3 globally on an in-memory toy dataset."""
    rows, keys, auts, a1 = {}, [], [], 0
    cids = sorted(datasets)
    for cid in cids:
        raw = json.dumps(datasets[cid]).encode()
        row, k, a, ext = V.check_orbit(raw, cid, table[cid][0], table[cid][1], P)
        rows[cid] = (row, ext)
        keys.append(k)
        auts.append(a)
        a1 += ext["a1_fail"]
    a2 = V.a2_sum(auts, P)
    _, ndup, pairs, _ = V.a3_duplicates(cids, keys)
    return dict(
        A1="PASS" if a1 == 0 else "FAIL",
        A2="PASS" if a2 == P.cN else "FAIL", A2_sum=a2,
        A3="PASS" if ndup == 0 else "FAIL", A3_dups=ndup,
        C={cid: dict(verdict=r["verdict"], nodes=r["nodes"], closure_violations=r["closure_violations"],
                     unreached=r["unreached"], link_fails=r["link_fails"],
                     c1_dups=e["c1_dups"], rep_ok=r["rep_ok"]) for cid, (r, e) in rows.items()},
    )


def toy_dataset():
    P = V.Params(4)
    star_e = [(0, 3), (1, 3), (2, 3)]
    path_e = [(0, 1), (1, 2), (2, 3)]
    d1 = V.build_orbit_json(V.adj_from_edges(star_e, 4), P)
    d2 = V.build_orbit_json(V.adj_from_edges(path_e, 4), P)
    table = {1: (2, star_e), 2: (4, path_e)}
    return P, d1, d2, table


def p3():
    P, d1, d2, table = toy_dataset()
    out = dict(test="P3", c4=P.cN, checks={})
    chk = out["checks"]
    chk["c4==38"] = P.cN == 38
    chk["orbit sizes 2,4"] = (len(d1["nodes"]), len(d2["nodes"])) == (2, 4)
    base = run_toy({1: d1, 2: d2}, table, P)
    out["baseline"] = base
    chk["baseline all PASS"] = (base["A1"] == base["A2"] == base["A3"] == "PASS"
                                and all(c["verdict"] == "PASS" for c in base["C"].values()))
    # drop the diamond from orbit 2 -> C3 FAIL
    dk = V.key_of(V.adj_from_edges([(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], 4), P)
    nid = next(n["id"] for n in d2["nodes"]
               if V.key_of(V.adj_from_edges([e[:2] for e in n["edges"]], 4), P) == dk)
    r = run_toy({1: d1, 2: V.drop_node(d2, nid)}, table, P)
    out["drop_diamond"] = r
    chk["drop diamond -> C3 FAIL"] = r["C"][2]["closure_violations"] > 0 and r["C"][2]["verdict"] == "FAIL"
    # duplicate a node -> A3 FAIL
    dup = json.loads(json.dumps(d2))
    dup["nodes"].append(dict(dup["nodes"][1], id=len(dup["nodes"])))
    r = run_toy({1: d1, 2: dup}, table, P)
    out["duplicate_node"] = r
    chk["duplicate node -> A3 FAIL"] = r["A3"] == "FAIL"
    # replace a node by a disconnected graph -> A1 FAIL
    dis = json.loads(json.dumps(d1))
    dis["nodes"][1]["edges"] = [[0, 1, 1], [2, 3, 1]]
    r = run_toy({1: dis, 2: d2}, table, P)
    out["disconnected_node"] = r
    chk["disconnected node -> A1 FAIL"] = r["A1"] == "FAIL"
    out["result"] = "PASS" if all(chk.values()) else "FAIL"
    return out


def _double_edge_swap(rng, a):
    e = V.edges_of(a)
    for _ in range(30):
        if len(e) < 2:
            break
        (x, y), (z, w) = rng.sample(e, 2)
        if rng.random() < 0.5:
            z, w = w, z
        if len({x, y, z, w}) < 4:
            continue
        if (a[x] >> w) & 1 or (a[z] >> y) & 1:
            continue
        b = list(a)
        for (p, q) in ((x, y), (z, w)):
            b[p] ^= 1 << q
            b[q] ^= 1 << p
        for (p, q) in ((x, w), (z, y)):
            b[p] ^= 1 << q
            b[q] ^= 1 << p
        return tuple(b), True
    return None, False


def p4(n=100_000):
    import networkx as nx
    P = V.Params(N)
    rng = random.Random(SEEDS["P4"])
    disagree = 0
    wit = []
    stats = dict(permuted_copies=0, swap_negatives=0, random_negatives=0,
                 vf2_isomorphic=0, key_equal=0)

    def nxg(a):
        G = nx.Graph()
        G.add_nodes_from(range(N))
        G.add_edges_from(V.edges_of(a))
        return G

    for i in range(n):
        a = V.random_graph(rng, N)
        if i % 2 == 0:
            b = V.permute(a, V.random_perm(rng, N))
            stats["permuted_copies"] += 1
        else:
            b, ok = _double_edge_swap(rng, a)  # degree-preserving "hard" negative
            if ok:
                stats["swap_negatives"] += 1
            else:
                b = V.random_graph(rng, N, len(V.edges_of(a)) / 45)
                stats["random_negatives"] += 1
            b = V.permute(b, V.random_perm(rng, N))
        ke = V.key_of(a, P) == V.key_of(b, P)
        vf = nx.is_isomorphic(nxg(a), nxg(b))
        stats["key_equal"] += ke
        stats["vf2_isomorphic"] += vf
        if ke != vf:
            disagree += 1
            if len(wit) < 5:
                wit.append(dict(a=V.edges_of(a), b=V.edges_of(b), key_eq=ke, vf2=vf))
    return dict(test="P4", pairs=n, seed=SEEDS["P4"], disagreements=disagree,
                witnesses=wit, **stats, result="PASS" if disagree == 0 else "FAIL")


def cmd_selftest(args):
    T = check_inputs()
    res = dict(inputs="PASS", ignored=ignored_inputs())
    scale = args.scale
    for name, fn, n in (("P2", p2, 10_000), ("P3", p3, None), ("P1", p1, 100_000), ("P4", p4, 100_000)):
        t = time.perf_counter()
        r = fn() if n is None else fn(max(1, int(n * scale)))
        r["seconds"] = round(time.perf_counter() - t, 1)
        res[name] = r
        log(name, r["result"], f"{r['seconds']}s")
    res["all_pass"] = all(res[k]["result"] == "PASS" for k in ("P1", "P2", "P3", "P4"))
    update_summary("P", res)
    if not res["all_pass"]:
        log("SELFTEST FAILED -- real run must not proceed")
        sys.exit(1)


# ----------------------------------------------------------------------------
# C: per-file run (parallel, resumable)
# ----------------------------------------------------------------------------
_P10 = None


def _P():
    global _P10
    if _P10 is None:
        _P10 = V.Params(N)
    return _P10


def _save_npy(path, arr):
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as fh:
        np.save(fh, arr)
    os.replace(tmp, path)


def c_worker(task):
    cid, size, rep_edges = task
    t = time.perf_counter()
    raw = (PAR / f"orbit_{cid}.json").read_bytes()
    row, keys, auts, ext = V.check_orbit(raw, cid, size, rep_edges, _P())
    del raw
    row["seconds"] = round(time.perf_counter() - t, 3)
    _save_npy(CACHE / f"keys_{cid}.npy", keys)
    _save_npy(CACHE / f"aut_{cid}.npy", auts)
    return row, ext


def done_classes():
    done = {}
    if RESULTS.exists():
        with open(RESULTS, "r", encoding="utf-8") as fh:
            for line in fh:
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue  # torn last line after a crash
                cid = r["row"]["class_id"]
                if (CACHE / f"keys_{cid}.npy").exists() and (CACHE / f"aut_{cid}.npy").exists():
                    done[cid] = r
    return done


def cmd_run(args):
    s = load_summary()
    if not s.get("P", {}).get("all_pass"):
        sys.exit("P1-P4 have not all passed; refusing to run (run `selftest` first)")
    T = check_inputs()
    CACHE.mkdir(exist_ok=True)
    done = done_classes()
    todo = [c for c in sorted(T, key=lambda c: -T[c]["size"]) if c not in done]
    log(f"{len(done)} classes done, {len(todo)} to do, workers={args.workers}")
    tasks = [(c, T[c]["size"], T[c]["rep_edges"]) for c in todo]
    t0 = time.perf_counter()
    nfail = 0
    with mp.get_context("spawn").Pool(args.workers, maxtasksperchild=200) as pool, \
            open(RESULTS, "a", encoding="utf-8") as out:
        for i, (row, ext) in enumerate(pool.imap_unordered(c_worker, tasks), 1):
            out.write(json.dumps(dict(row=row, ext=ext)) + "\n")
            out.flush()
            os.fsync(out.fileno())
            if row["verdict"] != "PASS":
                nfail += 1
                log("FAIL", row["class_id"], row["first_witness"][:300])
            if i % 50 == 0 or i == len(tasks):
                log(f"{i}/{len(tasks)} classes, last {row['class_id']} ({row['nodes']} nodes, "
                    f"{row['seconds']}s), fails so far {nfail}, elapsed {time.perf_counter() - t0:.0f}s")
    log("run complete")


# ----------------------------------------------------------------------------
# Benchmark / aut-skip comparison
# ----------------------------------------------------------------------------
def cmd_bench(args):
    T = check_inputs()
    P = _P()
    out = {}
    for cid in args.classes:
        raw = (PAR / f"orbit_{cid}.json").read_bytes()
        t = time.perf_counter()
        row, keys, auts, ext = V.check_orbit(raw, cid, T[cid]["size"], T[cid]["rep_edges"], P,
                                             aut_skip=args.autskip)
        dt = time.perf_counter() - t
        calls = ext["lc_calls"] + 2 * row["nodes"] + 1
        out[cid] = dict(nodes=row["nodes"], seconds=round(dt, 2), canonical_calls=calls,
                        us_per_node=round(dt / max(1, row["nodes"]) * 1e6, 1),
                        us_per_call=round(dt / calls * 1e6, 2), verdict=row["verdict"])
        log(cid, out[cid])
    big = max(out, key=lambda c: out[c]["nodes"])
    per_node = out[big]["seconds"] / out[big]["nodes"]
    total_nodes = sum(r["size"] for r in T.values())
    proj = per_node * total_nodes
    est_calls = out[big]["canonical_calls"] / out[big]["nodes"] * total_nodes
    out["projection"] = dict(total_nodes=total_nodes, est_canonical_calls=round(est_calls),
                             projected_cpu_hours=round(proj / 3600, 2),
                             projected_wall_hours_2_workers=round(proj / 3600 / 2, 2),
                             aut_skip=args.autskip)
    log("projection", out["projection"])
    s = load_summary()
    b = s.get("benchmark", {})
    b["autskip" if args.autskip else "plain"] = out
    update_summary("benchmark", b)


def cmd_autskip(args):
    """Show C results are identical with and without the aut-orbit skip (50 files)."""
    T = check_inputs()
    P = _P()
    rng = random.Random(7)
    cids = sorted(rng.sample(sorted(c for c in T if T[c]["size"] <= 3000), 50))
    same = 0
    diffs = []
    for cid in cids:
        raw = (PAR / f"orbit_{cid}.json").read_bytes()
        r = []
        for skip in (False, True):
            row, k, a, ext = V.check_orbit(raw, cid, T[cid]["size"], T[cid]["rep_edges"], P,
                                           aut_skip=skip)
            r.append(({x: row[x] for x in CSV_COLS if x not in ("seconds", "first_witness")},
                      k.tobytes(), a.tobytes()))
        if r[0] == r[1]:
            same += 1
        else:
            diffs.append(cid)
    res = dict(files=cids, identical=same, differing=diffs,
               result="PASS" if same == len(cids) else "FAIL")
    log(res)
    update_summary("autskip_equivalence", res)


# ----------------------------------------------------------------------------
# A: global tests
# ----------------------------------------------------------------------------
def load_cache_arrays(T):
    cids = sorted(T)
    keys = [np.load(CACHE / f"keys_{c}.npy") for c in cids]
    auts = [np.load(CACHE / f"aut_{c}.npy") for c in cids]
    return cids, keys, auts


def write_per_class_csv(done):
    with open(PER_CLASS, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_COLS)
        w.writeheader()
        for cid in sorted(done):
            w.writerow({k: done[cid]["row"][k] for k in CSV_COLS})


def cmd_global(args):
    T = check_inputs()
    P = _P()
    done = done_classes()
    missing = sorted(set(T) - set(done))
    if missing:
        sys.exit(f"{len(missing)} classes not yet verified, e.g. {missing[:5]}")
    write_per_class_csv(done)
    rows = {c: done[c]["row"] for c in done}
    exts = {c: done[c]["ext"] for c in done}
    t = time.perf_counter()
    # A1
    a1_nodes = sum(e["a1_fail"] for e in exts.values())
    a1_w = [w for e in exts.values() for w in e["witnesses"] if w["test"] == "A1"][:20]
    rep_bad = []
    for c in sorted(T):
        ok, why = V.rep_a1(T[c]["rep_edges"], N)
        if not ok:
            rep_bad.append((c, why))
    # A2 / A3
    cids, keys, auts = load_cache_arrays(T)
    total_nodes = sum(len(k) for k in keys)
    a2 = V.a2_sum(auts, P)
    n, ndup, pairs, (sk, scls, snid) = V.a3_duplicates(cids, keys)
    _save_npy(CACHE / "global_sorted_keys.npy", sk)
    _save_npy(CACHE / "global_sorted_cls.npy", scls)
    _save_npy(CACHE / "global_sorted_nid.npy", snid)
    aut1 = int(sum(int((a == 1).sum()) for a in auts))
    res = dict(
        A1=dict(nodes_checked=total_nodes, nodes_failing=a1_nodes, witnesses=a1_w,
                table_reps_checked=len(T), table_reps_failing=rep_bad,
                result="PASS" if a1_nodes == 0 and not rep_bad else "FAIL"),
        A2=dict(sum_n_fact_over_aut=a2, c10=P.cN, difference=a2 - P.cN,
                nodes_with_aut_1=aut1, result="PASS" if a2 == P.cN else "FAIL"),
        A3=dict(keys=n, duplicates=ndup, duplicate_pairs=pairs,
                total_nodes=total_nodes, expected_total=11_716_571,
                table_sum=sum(r["size"] for r in T.values()),
                total_matches=total_nodes == 11_716_571,
                result="PASS" if ndup == 0 else "FAIL"),
        C=dict(classes=len(rows),
               pass_=sum(r["verdict"] == "PASS" for r in rows.values()),
               fail=sorted(c for c, r in rows.items() if r["verdict"] != "PASS"),
               C1_fail=sorted(c for c in rows if not (exts[c]["json_ok"] and exts[c]["ids_ok"]
                              and exts[c]["count_ok"] and rows[c]["distinct_keys"] == rows[c]["nodes"])),
               C2_fail=sorted(c for c in rows if not rows[c]["rep_ok"]),
               C2_literal_equal=sum(1 for e in exts.values() if e["rep_literal_equal"]),
               C3_fail=sorted(c for c in rows if rows[c]["closure_violations"] or rows[c]["unreached"]),
               C4_fail=sorted(c for c in rows if rows[c]["link_fails"] or rows[c]["file_link_components"] != 1),
               link_format_issues=sum(e["link_format_issues"] for e in exts.values()),
               links_total=sum(r["links_total"] for r in rows.values()),
               link_label_only=sum(r["link_label_only"] for r in rows.values()),
               link_directions={d: sum(e["link_directions"].get(d, 0) for e in exts.values())
                                for d in ("forward", "reverse", "both")},
               closure_violations=sum(r["closure_violations"] for r in rows.values()),
               unreached=sum(r["unreached"] for r in rows.values()),
               link_fails=sum(r["link_fails"] for r in rows.values()),
               lc_canonical_calls=sum(e["lc_calls"] for e in exts.values()),
               aut_skip_used=any(e["aut_skip"] for e in exts.values()),
               cpu_seconds=round(sum(r["seconds"] for r in rows.values()), 1)),
        seconds=round(time.perf_counter() - t, 1),
    )
    log(json.dumps({k: v.get("result", v) if isinstance(v, dict) else v for k, v in res.items()}))
    update_summary("A_and_C", res)


# ----------------------------------------------------------------------------
# B: sampled mapping tests
# ----------------------------------------------------------------------------
_G = {}


def _global_tables():
    if not _G:
        _G["k"] = np.load(CACHE / "global_sorted_keys.npy", mmap_mode="r")
        _G["c"] = np.load(CACHE / "global_sorted_cls.npy", mmap_mode="r")
        _G["n"] = np.load(CACHE / "global_sorted_nid.npy", mmap_mode="r")
    return _G


def lookup(key):
    g = _global_tables()
    i = int(np.searchsorted(g["k"], np.uint64(key)))
    if i < len(g["k"]) and int(g["k"][i]) == key:
        return int(g["c"][i]), int(g["n"][i])
    return None


def load_file_graphs(cid, root=PAR):
    d = json.loads((root / f"orbit_{cid}.json").read_bytes())
    nodes = sorted(d["nodes"], key=lambda n: n["id"])
    adjs = [V.adj_from_edges([e[:2] for e in n["edges"]], N) for n in nodes]
    nbr = [[] for _ in adjs]
    for L in d["links"]:
        nbr[L["source"]].append(L["target"])
        nbr[L["target"]].append(L["source"])
    return adjs, nbr


def b_worker(task):
    cid, b1, b2, b3 = task
    P = _P()
    adjs, nbr = load_file_graphs(cid)
    keys = np.load(CACHE / f"keys_{cid}.npy")
    res = dict(cid=cid, b1_pass=0, b1_fail=[], b2_pass=0, b2_fail=[], b3_pass=0, b3_fail=[],
               b3_path_len=[])
    for nid, seed in b1:
        rng = random.Random(seed)
        b = V.permute(adjs[nid], V.random_perm(rng, N))
        r = lookup(V.key_of(b, P))
        if r and r[0] == cid:
            res["b1_pass"] += 1
        else:
            res["b1_fail"].append(dict(class_id=cid, node_id=nid, seed=seed, found=r))
    for nid, seed in b2:
        rng = random.Random(seed)
        a = adjs[nid]
        L = rng.randint(1, 50)
        for _ in range(L):
            a = V.lc(a, rng.randrange(N))
        a = V.permute(a, V.random_perm(rng, N))
        r = lookup(V.key_of(a, P))
        if r and r[0] == cid:
            res["b2_pass"] += 1
        else:
            res["b2_fail"].append(dict(class_id=cid, node_id=nid, seed=seed, walk=L, found=r))
    if b3:
        parent = [-1] * len(adjs)
        parent[0] = 0
        dq = deque([0])
        while dq:
            x = dq.popleft()
            for y in nbr[x]:
                if parent[y] < 0:
                    parent[y] = x
                    dq.append(y)
        for edges, nid in b3:
            G = V.adj_from_edges(edges, N)
            if parent[nid] < 0:
                res["b3_fail"].append(dict(class_id=cid, node_id=nid, graph=edges,
                                           error="no link path to node 0"))
                continue
            path = []
            x = nid
            while x != 0:
                x = parent[x]
                path.append(x)
            ok = True
            for nxt in path:
                kt = int(keys[nxt])
                for u in range(N):
                    H = V.lc(G, u)
                    if V.key_of(H, P) == kt:
                        G = H
                        break
                else:
                    ok = False
                    res["b3_fail"].append(dict(class_id=cid, node_id=nid, graph=edges,
                                               error=f"no vertex reaches node {nxt}"))
                    break
            if ok and V.key_of(G, P) == int(keys[0]):
                res["b3_pass"] += 1
                res["b3_path_len"].append(len(path))
            elif ok:
                res["b3_fail"].append(dict(class_id=cid, node_id=nid, graph=edges,
                                           error="did not arrive at key(node 0)"))
    return res


def cmd_sampled(args):
    T = check_inputs()
    P = _P()
    cids = sorted(T)
    sizes = np.array([T[c]["size"] for c in cids], np.int64)
    cum = np.cumsum(sizes)
    total = int(cum[-1])
    work = {c: ([], [], []) for c in cids}

    def pick(rng):
        g = rng.randrange(total)
        i = int(np.searchsorted(cum, g, side="right"))
        return cids[i], g - (int(cum[i - 1]) if i else 0)

    rng1 = random.Random(SEEDS["B1"])
    for _ in range(args.b1):
        c, nid = pick(rng1)
        work[c][0].append((nid, rng1.getrandbits(64)))
    rng2 = random.Random(SEEDS["B2"])
    for _ in range(args.b2):
        c, nid = pick(rng2)
        work[c][1].append((nid, rng2.getrandbits(64)))
    rng3 = random.Random(SEEDS["B3"])
    b3_notfound = []
    ps = []
    for i in range(args.b3):
        p = rng3.uniform(0.05, 0.95)
        G = V.random_connected_graph(rng3, N, p)
        ps.append(p)
        r = lookup(V.key_of(G, P))
        if r is None:
            b3_notfound.append(dict(graph=V.edges_of(G), p=p))
        else:
            work[r[0]][2].append((V.edges_of(G), r[1]))
    log(f"B3: {args.b3 - len(b3_notfound)} found, {len(b3_notfound)} NOT FOUND")
    tasks = [(c, *work[c]) for c in sorted(cids, key=lambda c: -T[c]["size"]) if any(work[c])]
    agg = dict(b1_pass=0, b1_fail=[], b2_pass=0, b2_fail=[], b3_pass=0, b3_fail=[], b3_path_len=[])
    t0 = time.perf_counter()
    with mp.get_context("spawn").Pool(args.workers, maxtasksperchild=200) as pool:
        for i, r in enumerate(pool.imap_unordered(b_worker, tasks), 1):
            for k in agg:
                agg[k] = agg[k] + r[k]
            if i % 200 == 0 or i == len(tasks):
                log(f"B: {i}/{len(tasks)} files, elapsed {time.perf_counter() - t0:.0f}s")
    pl = agg.pop("b3_path_len")
    res = dict(
        B1=dict(samples=args.b1, seed=SEEDS["B1"], passed=agg["b1_pass"], failed=len(agg["b1_fail"]),
                witnesses=agg["b1_fail"][:20],
                result="PASS" if agg["b1_pass"] == args.b1 else "FAIL"),
        B2=dict(samples=args.b2, seed=SEEDS["B2"], walk_length="uniform 1..50",
                passed=agg["b2_pass"], failed=len(agg["b2_fail"]), witnesses=agg["b2_fail"][:20],
                result="PASS" if agg["b2_pass"] == args.b2 else "FAIL"),
        B3=dict(samples=args.b3, seed=SEEDS["B3"], p="uniform(0.05, 0.95), rejection-sampled to connected",
                not_found=len(b3_notfound), not_found_witnesses=b3_notfound[:20],
                replay_passed=agg["b3_pass"], replay_failed=len(agg["b3_fail"]),
                replay_witnesses=agg["b3_fail"][:20],
                distinct_classes_hit=sum(1 for c in cids if work[c][2]),
                path_length_mean=round(float(np.mean(pl)), 2) if pl else None,
                path_length_max=max(pl) if pl else None,
                result="PASS" if not b3_notfound and agg["b3_pass"] == args.b3 else "FAIL"),
        files_loaded=len(tasks), seconds=round(time.perf_counter() - t0, 1),
    )
    log({k: res[k]["result"] for k in ("B1", "B2", "B3")})
    update_summary("B", res)


# ----------------------------------------------------------------------------
# P5: fault injection
# ----------------------------------------------------------------------------
def _pick_faultlab_classes(T):
    sizes = {c: T[c]["size"] for c in T}
    mid = min(c for c in T if 200 <= sizes[c] <= 400)
    k1 = min(c for c in T if 1000 <= sizes[c] <= 2000)
    k5 = min(c for c in T if sizes[c] >= 5000)
    return [587, 600, 700, mid, k1, k5]


def _check(data_or_path, cid, T, lc_fn=V.lc):
    raw = data_or_path.read_bytes() if isinstance(data_or_path, Path) else json.dumps(data_or_path).encode()
    row, k, a, ext = V.check_orbit(raw, cid, T[cid]["size"], T[cid]["rep_edges"], _P(), lc_fn=lc_fn)
    return row, k, a, ext


def _summ(row, ext):
    return dict(verdict=row["verdict"], nodes=row["nodes"],
                A1_node_failures=ext["a1_fail"],
                C1=("PASS" if ext["json_ok"] and ext["ids_ok"] and ext["count_ok"]
                    and row["distinct_keys"] == row["nodes"] else "FAIL"),
                C1_within_file_dups=ext["c1_dups"], C1_count_ok=ext["count_ok"],
                C2=("PASS" if row["rep_ok"] else "FAIL"),
                C3_closure=("PASS" if row["closure_violations"] == 0 else "FAIL"),
                closure_violations=row["closure_violations"],
                C3_reachability=("PASS" if row["unreached"] == 0 else "FAIL"),
                unreached=row["unreached"],
                C4=("PASS" if row["link_fails"] == 0 and row["file_link_components"] == 1 else "FAIL"),
                link_fails=row["link_fails"], link_fail_kinds=ext["link_fail_kinds"],
                components=row["file_link_components"],
                first_witness=row["first_witness"][:300])


def _caught(s):
    c = []
    if s["A1_node_failures"]:
        c.append("A1")
    for t in ("C1", "C2", "C3_closure", "C3_reachability", "C4"):
        if s[t] == "FAIL":
            c.append(t)
    return c


def _walk_detection(data, cid, n, seed):
    """B2-style random LC walks restricted to one (tampered) file."""
    P = _P()
    adjs = [V.adj_from_edges([e[:2] for e in nd["edges"]], N) for nd in data["nodes"]]
    S = {V.key_of(a, P) for a in adjs}
    rng = random.Random(seed)
    det = 0
    for _ in range(n):
        a = adjs[rng.randrange(len(adjs))]
        for _ in range(rng.randint(1, 50)):
            a = V.lc(a, rng.randrange(N))
        a = V.permute(a, V.random_perm(rng, N))
        if V.key_of(a, P) not in S:
            det += 1
    return dict(walks=n, seed=seed, detected=det, rate=round(det / n, 4))


def find_disconnected_asym(rng, P):
    tries = 0
    while True:
        tries += 1
        sub = V.random_connected_graph(rng, 9, rng.uniform(0.25, 0.6))
        a = tuple(list(sub) + [0])  # vertex 9 isolated
        k, au = V.key_aut(a, P)
        if au == 1:
            return a, tries


def cmd_p5(args):
    T = check_inputs()
    P = _P()
    rng = random.Random(SEEDS["P5"])
    orig = FAULTLAB / "originals"
    tam = FAULTLAB / "tampered"
    orig.mkdir(parents=True, exist_ok=True)
    tam.mkdir(parents=True, exist_ok=True)
    cl = _pick_faultlab_classes(T)
    for c in cl:
        dst = orig / f"orbit_{c}.json"
        if not dst.exists():
            shutil.copyfile(PAR / f"orbit_{c}.json", dst)
    load = lambda c: json.loads((orig / f"orbit_{c}.json").read_bytes())
    faults = []

    def record(fid, name, level, cid, expected, data=None, lc_fn=V.lc, assert_fn=None, extra=None):
        if data is not None:
            p = tam / f"{fid}_orbit_{cid}.json"
            p.write_text(json.dumps(data), encoding="utf-8")
            row, _, _, ext = _check(p, cid, T, lc_fn)
        else:
            row, _, _, ext = _check(orig / f"orbit_{cid}.json", cid, T, lc_fn)
        s = _summ(row, ext)
        ok = assert_fn(s)
        f = dict(id=fid, fault=name, level=level, class_id=cid, expected=expected,
                 caught_by=_caught(s), detail=s, assertion="PASS" if ok else "FAIL")
        if extra:
            f.update(extra)
        faults.append(f)
        log(fid, name, cid, "caught by", f["caught_by"], "->", f["assertion"])
        return s

    # baseline: the untouched copies must pass
    base = {}
    for c in cl:
        row, k, a, ext = _check(orig / f"orbit_{c}.json", c, T)
        base[c] = dict(verdict=row["verdict"], nodes=row["nodes"], aut1=int((a == 1).sum()),
                       keys=k, auts=a)
        log("baseline", c, row["verdict"], row["nodes"], "nodes, |Aut|=1 nodes:", base[c]["aut1"])
    baseline = {c: dict(verdict=v["verdict"], nodes=v["nodes"], aut1_nodes=v["aut1"]) for c, v in base.items()}

    # 1. delete one node with its links
    c = 600
    d = V.drop_node(load(c), 5)
    s1 = record("F1", "delete node 5 and its links", "file", c, "C3 FAIL (+ C1 count)", d,
                assert_fn=lambda s: s["C3_closure"] == "FAIL" and not s["C1_count_ok"])
    faults[-1]["sampled_walks"] = _walk_detection(d, c, args.walks, SEEDS["P5"] + 1)

    # 2. duplicate one node under a new id
    d = load(c)
    d["nodes"].append(dict(d["nodes"][3], id=len(d["nodes"])))
    record("F2", "duplicate node 3 under a new id", "file", c, "C1 within-file distinctness FAIL", d,
           assert_fn=lambda s: s["C1_within_file_dups"] > 0 and s["C1"] == "FAIL")

    # 3. disconnected replacement of an |Aut| = 1 node
    c3 = next(c for c in cl[::-1] if base[c]["aut1"] > 0)
    j = int(next(i for i in range(1, len(base[c3]["auts"])) if base[c3]["auts"][i] == 1))
    D, tries = find_disconnected_asym(random.Random(SEEDS["P5"] + 3), P)
    d = load(c3)
    nd = next(n for n in d["nodes"] if n["id"] == j)
    nd["edges"] = [[u, v, 1] for u, v in V.edges_of(D)]
    record("F3", f"replace |Aut|=1 node {j} by disconnected |Aut|=1 graph", "file", c3,
           "A1 FAIL and C3 FAIL", d,
           assert_fn=lambda s: s["A1_node_failures"] > 0 and s["C3_closure"] == "FAIL",
           extra=dict(disconnected_graph=V.edges_of(D), search_tries=tries))
    faults[-1]["sampled_walks"] = _walk_detection(d, c3, args.walks, SEEDS["P5"] + 2)

    # 5. flip one edge in one stored node
    c = 700
    d = load(c)
    nd = d["nodes"][7]
    a = V.adj_from_edges([e[:2] for e in nd["edges"]], N)
    u, v = rng.sample(range(N), 2)
    a = list(a)
    a[u] ^= 1 << v
    a[v] ^= 1 << u
    nd["edges"] = [[x, y, 1] for x, y in V.edges_of(tuple(a))]
    record("F5", f"flip edge ({u},{v}) in node 7", "file", c, "FAIL (some test)", d,
           assert_fn=lambda s: s["verdict"] == "FAIL")

    # 6a. corrupt one link's vertex group; 6b. corrupt one link's target
    c = 600
    d = load(c)
    adjs = [V.adj_from_edges([e[:2] for e in n["edges"]], N) for n in sorted(d["nodes"], key=lambda n: n["id"])]
    kk = [V.key_of(x, P) for x in adjs]
    for li, L in enumerate(d["links"]):
        s_, t_ = L["source"], L["target"]
        bad = [w for w in range(N) if V.key_of(V.lc(adjs[s_], w), P) != kk[t_]
               and V.key_of(V.lc(adjs[t_], w), P) != kk[s_]]  # wrong in both directions
        if bad:
            old = L["equivs"]
            L["equivs"] = [[bad[0]]]
            break
    record("F6a", f"link {li}: vertex group {old} -> {[[bad[0]]]}", "file", c, "C4 FAIL", d,
           assert_fn=lambda s: s["C4"] == "FAIL")
    d = load(c)
    L = d["links"][0]
    newt = next(t for t in range(len(adjs)) if kk[t] != kk[L["target"]] and t != L["source"])
    oldt = L["target"]
    L["target"] = newt
    record("F6b", f"link 0: target {oldt} -> {newt}", "file", c, "C4 FAIL", d,
           assert_fn=lambda s: s["C4"] == "FAIL")

    # 7. negative control: relabel every stored node (and its links' groups)
    for c in (600, cl[4]):
        d = load(c)
        ad = {n["id"]: V.adj_from_edges([e[:2] for e in n["edges"]], N) for n in d["nodes"]}
        kd = {i: V.key_of(a, P) for i, a in ad.items()}
        owner = []  # endpoint whose labelling the group refers to (decided before relabelling)
        for L in d["links"]:
            s_, t_ = L["source"], L["target"]
            fwd = all(V.key_of(V.lc(ad[s_], v), P) == kd[t_] for g in L["equivs"] for v in g)
            owner.append(s_ if fwd else t_)
        perms = {}
        for n in d["nodes"]:
            p = V.random_perm(rng, N)
            perms[n["id"]] = p
            n["edges"] = [[p[e[0]], p[e[1]], 1] for e in n["edges"]]
        for L, o in zip(d["links"], owner):
            p = perms[o]
            L["equivs"] = [sorted(p[v] for v in g) for g in L["equivs"]]
        record("F7", "randomly relabel every stored node (negative control)", "file", c,
               "everything PASS", d, assert_fn=lambda s: s["verdict"] == "PASS")

    # 8. LC replaced by the identity
    for c in cl:
        record("F8", "LC routine replaced by identity", "code", c,
               "C3 reachability FAIL and C4 FAIL (closure passes trivially)", None,
               lc_fn=V.lc_identity,
               assert_fn=lambda s: s["C3_reachability"] == "FAIL" and s["C4"] == "FAIL"
               and s["C3_closure"] == "PASS")

    res = dict(classes=cl, baseline=baseline, seed=SEEDS["P5"], faults=faults,
               note="array-level faults (2,3,4) are run by `p5array` after the global cache exists",
               all_assertions_pass=all(f["assertion"] == "PASS" for f in faults)
               and all(b["verdict"] == "PASS" for b in baseline.values()))
    s = load_summary()
    p5 = s.get("P5", {})
    p5["file_level"] = res
    update_summary("P5", p5)
    log("P5 file-level:", "PASS" if res["all_assertions_pass"] else "FAIL")


def cmd_p5array(args):
    T = check_inputs()
    P = _P()
    cids, keys, auts = load_cache_arrays(T)
    idx = {c: i for i, c in enumerate(cids)}
    out = []

    def run(fid, name, edit, expect, assert_fn):
        K, A = list(keys), list(auts)
        detail = edit(K, A)
        a2 = V.a2_sum(A, P)
        _, nd, pairs, _ = V.a3_duplicates(cids, K)
        s = dict(A2="PASS" if a2 == P.cN else "FAIL", A2_diff=a2 - P.cN,
                 A3="PASS" if nd == 0 else "FAIL", A3_dups=nd, A3_pairs=pairs[:3])
        ok = assert_fn(s)
        out.append(dict(id=fid, fault=name, level="array", expected=expect, result=s,
                        detail=detail, caught_by=[t for t in ("A2", "A3") if s[t] == "FAIL"],
                        assertion="PASS" if ok else "FAIL"))
        log(fid, name, s, "->", out[-1]["assertion"])

    def e0(K, A):
        return "no edit"
    run("A0", "untouched arrays (control)", e0, "A2 PASS, A3 PASS",
        lambda s: s["A2"] == s["A3"] == "PASS")

    def e2(K, A):
        i = idx[600]
        K[i] = np.append(K[i], K[i][3])
        A[i] = np.append(A[i], A[i][3])
        return "class 600: node 3 duplicated"
    run("F2", "duplicate one node under a new id", e2, "A3 FAIL", lambda s: s["A3"] == "FAIL")

    fl = load_summary().get("P5", {}).get("file_level", {})
    f3 = next((f for f in fl.get("faults", []) if f["id"] == "F3"), None)

    def e3(K, A):
        c = f3["class_id"]
        j = int(f3["fault"].split("node ")[1].split()[0])
        D = V.adj_from_edges([tuple(e) for e in f3["disconnected_graph"]], N)
        kd, ad = V.key_aut(D, P)
        i = idx[c]
        assert int(A[i][j]) == 1 and ad == 1
        K[i] = K[i].copy()
        K[i][j] = np.uint64(kd)
        return f"class {c} node {j} (|Aut|=1) -> disconnected graph key (|Aut|=1)"
    if f3:
        run("F3", "disconnected replacement with equal |Aut|", e3,
            "A2 PASS and A3 PASS (shows A1 is needed)",
            lambda s: s["A2"] == "PASS" and s["A3"] == "PASS")

    def e4(K, A):
        ia = idx[700]
        j = 5
        x = int(A[ia][j])
        for c in cids:
            if c == 700:
                continue
            m = np.nonzero(A[idx[c]] == x)[0]
            if len(m):
                K[ia] = K[ia].copy()
                K[ia][j] = K[idx[c]][m[0]]
                return f"class 700 node 5 (|Aut|={x}) key := key of class {c} node {int(m[0])}"
    run("F4", "cross-file duplicate key with same |Aut|", e4, "A3 FAIL (A2 unchanged)",
        lambda s: s["A3"] == "FAIL" and s["A2"] == "PASS")

    s = load_summary()
    p5 = s.get("P5", {})
    p5["array_level"] = dict(faults=out, all_assertions_pass=all(f["assertion"] == "PASS" for f in out))
    update_summary("P5", p5)


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("selftest")
    s.add_argument("--scale", type=float, default=1.0)
    s = sub.add_parser("p5")
    s.add_argument("--walks", type=int, default=10_000)
    sub.add_parser("p5array")
    s = sub.add_parser("bench")
    s.add_argument("--classes", type=int, nargs="+", default=[3602, 600])
    s.add_argument("--autskip", action="store_true")
    sub.add_parser("autskip")
    s = sub.add_parser("run")
    s.add_argument("--workers", type=int, default=2)
    sub.add_parser("global")
    s = sub.add_parser("sampled")
    s.add_argument("--workers", type=int, default=2)
    s.add_argument("--b1", type=int, default=200_000)
    s.add_argument("--b2", type=int, default=100_000)
    s.add_argument("--b3", type=int, default=20_000)
    a = ap.parse_args()
    dict(selftest=cmd_selftest, p5=cmd_p5, p5array=cmd_p5array, bench=cmd_bench,
         autskip=cmd_autskip, run=cmd_run, sampled=cmd_sampled, **{"global": cmd_global})[a.cmd](a)


if __name__ == "__main__":
    main()
