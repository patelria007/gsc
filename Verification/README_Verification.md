# Verification of the n = 10 LC-orbit dataset

This folder checks the n = 10 LC-orbit dataset without using gsc. It proves three claims:

1. **Completeness:** every connected 10-vertex graph class appears exactly once.
2. **Orbit correctness:** each orbit file is exactly one LC orbit, and it is the orbit the class table names.
3. **Mapping correctness:** looking up any connected 10-vertex graph returns its LC orbit.

The results are in `REPORT.md`. This file explains how to run the code. It also covers `lookup.py`, which tells you which class (orbit file) a given graph state belongs to.

---

## 1. Folder contents

| File | Purpose |
|---|---|
| `verify.py` | Command-line tool that runs all tests (see section 4) |
| `vlib.py` | Library: LC operation, canonical key, per-file checks |
| `lookup.py` | Finds the class (orbit file) of a given graph state (see section 5) |
| `test_vlib.py` | Quick unit tests |
| `REPORT.md` | Results of the full verification |

## 2. One-time setup

You need Python 3.11 or newer and three packages: `numpy`, `networkx` and `igraph`.

```powershell
cd Verification_Submission
py -3.13 -m venv .venv
.venv\Scripts\python.exe -m pip install numpy networkx igraph
```

On Linux or macOS:

```bash
python3 -m venv .venv
.venv/bin/pip install numpy networkx igraph
```

The commands below use `python` for short. Use the environment's interpreter, for example `.venv\Scripts\python.exe` on Windows or `.venv/bin/python` on Linux/macOS.

## 3. Input data and where to point the code

The code reads two inputs. It never changes them.

| Input | Default location (relative to this folder) |
|---|---|
| Class table `entanglement10.txt` | `../Orbital Search/entanglement10.txt` |
| Folder with `orbit_587.json` … `orbit_3718.json` | `../Orbital Search/results/parallel` |

**To use other locations, edit lines 42–43 of `verify.py`:**

```python
TABLE_PATH = "../Orbital Search/entanglement10.txt"
RESULTS_PATH = "../Orbital Search/results/parallel"
```

Relative paths are taken relative to this folder. Absolute paths also work. `lookup.py` reads the same two lines, so this is the only place to edit.

**Example: data from the archive `orb_search_results.tar.gz`**

```bash
tar -xzf orb_search_results.tar.gz        # creates results_c5/parallel and results_c5/serial
```

If the archive is extracted next to this folder, set:

```python
RESULTS_PATH = "../results_c5/parallel"
```

The `parallel/` and `serial/` folders of the archive hold the same orbit files, so either one can be used.

**Without editing the file:** you can set the environment variables `VERIFY_TABLE` and `VERIFY_RESULTS`. They take priority over lines 42–43.

```powershell
$env:VERIFY_RESULTS = "C:\data\results_c5\parallel"     # PowerShell
```
```bash
export VERIFY_RESULTS=/data/results_c5/parallel         # bash
```

The results folder may contain other files, such as logs or timing CSVs, and subfolders. They are ignored. Only `orbit_<id>.json` files directly inside the folder are read. All 3132 of them must be present.

## 4. Running the verification

Run every command from inside this folder, in this order.

| Step | Command | What it does | Time* |
|---|---|---|---|
| 0 | `python -m unittest test_vlib` | Unit tests | ~10 s |
| 1 | `python verify.py selftest` | Self-tests P1–P4. Step 4 refuses to start unless these pass | ~1.5 min |
| 2 | `python verify.py p5` | Fault injection on copied files in `faultlab/` | ~1 min |
| 3 | `python verify.py bench` | Times two classes and estimates the full run | ~15 s |
| 4 | `python verify.py run --workers 2` | **Main check (C1–C4) of all 3132 orbit files** | ~45 min |
| 5 | `python verify.py global` | Completeness checks A1–A3; writes `per_class.csv` and the lookup index | ~1 min |
| 6 | `python verify.py p5array` | Fault injection on the saved key arrays (needs step 5) | ~10 s |
| 7 | `python verify.py sampled` | Sampled mapping tests B1–B3 (needs step 5) | ~5 min |

\*Measured on a laptop with 2 worker processes.

**Notes**
- **Resuming:** step 4 can be stopped and restarted. Classes already checked are skipped. To start from scratch, delete `results.jsonl` and `cache/`.
- **Workers:** `--workers` sets the number of processes. More workers run faster but use more memory, roughly 0.5 GB each.
- **Logging:** to keep a log, append `> run.log 2>&1` to a command. On Windows, follow it with `Get-Content run.log -Tail 5 -Wait`.
- **Sample sizes:** step 7 accepts `--b1`, `--b2` and `--b3` (defaults 200000, 100000, 20000).
- **Optional:** `python verify.py autskip` shows that skipping symmetric vertices gives identical results.

### What each test checks

| Test | Checks |
|---|---|
| P1–P4 | The checking code itself: key invariance, LC correctness, a hand-built 4-vertex dataset, agreement with networkx isomorphism |
| P5 | Planted errors in copies of the data are detected |
| A1 | Every stored graph has vertices 0–9, no loops or repeated edges, and is connected |
| A2 | Σ 10!/\|Aut\| over all stored graphs equals the number of connected labelled 10-vertex graphs |
| A3 | No graph class is stored twice anywhere |
| C1 | Valid JSON, node count matches the table, no duplicates inside a file |
| C2 | Node 0 of each file is the table's representative |
| C3 | LC applied to any stored graph stays in the file (closure), and every node is reachable from node 0 |
| C4 | Every stored link is a real LC step |
| B1–B3 | Relabelled graphs, LC-walked graphs and new random graphs are all found in the correct orbit |

## 5. Looking up a graph state: `lookup.py`

Given a 10-qubit graph state (that is, its graph), `lookup.py` reports:
- which entanglement class (LC orbit) it belongs to;
- which orbit file holds it, and its node id in that file;
- the qubit relabelling that maps the input onto that stored node.

### Input formats

| Option | Example |
|---|---|
| `--edges` | `python lookup.py --edges "0-1 1-2 2-3 3-4 4-5 5-6 6-7 7-8 8-9"` |
| `--graph6` | `python lookup.py --graph6 "IhCGGC@?G"` |
| `--file` (edge list) | a text file with one edge per line, `u v` or `u-v` |
| `--file` (adjacency matrix) | a text file with 10 rows of 10 zeros/ones (the matrix Γ of the graph state) |
| `--file` (JSON) | `[[0,1],[1,2],...]`, or `{"edges": [[0,1,1], ...]}` as in the orbit files |
| `--random K` | K random connected graphs, as a demonstration |

Vertices are numbered 0–9. Add `--one-based` if they are numbered 1–10.

### How it finds the class

| `--method` | How it works | Needs |
|---|---|---|
| `index` | Computes the canonical key and binary-searches it among all 11,716,571 stored keys | `cache/` from steps 4–5 |
| `search` | Explores the input's LC orbit until it reaches a class representative from the table | Only the table and orbit files |
| `auto` (default) | `index` if the cache exists, otherwise `search` | — |

The two methods are independent: `index` relies on the dataset, while `search` relies only on the definition of LC and the table. On 300 test graphs both gave the same class every time. `search` takes up to about 10 s for the largest orbits.

Add `--path` to also print an **LC certificate**: a sequence of qubits to apply LC to, followed by a relabelling, that turns the input into the class representative exactly.

### Example

```
> python lookup.py --graph6 "IhCGGC@?W" --path
input graph      : 0-1 1-2 2-3 3-4 4-5 5-6 6-7 7-8 7-9 8-9
graph6           : IhCGGC@?W
canonical key    : ...
class (LC orbit) : 692   (method: search)
orbit size       : 1246 graphs
orbit file       : .../orbit_692.json
stored as node   : 4   edges: 0-9 1-7 1-8 2-3 2-4 3-5 4-6 5-7 6-9 7-8
qubit relabelling: ...
LC sequence      : LC at qubits [8] (in order), then relabel ... -> class representative (node 0)
```

A disconnected input is reported with its components, since the dataset holds connected graphs only. A disconnected graph state is the product of its components' states.

### From Python

```python
import lookup as L, vlib as V
adj = V.adj_from_edges([(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9)], 10)
res = L.lookup(adj, method="search", want_path=True)
print(res["class_id"], res["node_id"], res["lc_sequence"])
```

## 6. Main functions

| Function | File | Purpose |
|---|---|---|
| `lc(adj, v)` | `vlib.py` | Local complementation at vertex v |
| `key_of(adj, P)` | `vlib.py` | Canonical key: equal for two graphs exactly when they are isomorphic |
| `key_aut(adj, P)` | `vlib.py` | Canonical key and \|Aut\| |
| `is_connected(adj, N)` | `vlib.py` | Connectivity test |
| `check_orbit(raw, cid, size, rep_edges, P)` | `vlib.py` | All per-file checks (A1 per node, C1–C4) on one orbit file |
| `a2_sum(...)`, `a3_duplicates(...)` | `vlib.py` | Completeness checks A2 and A3 |
| `parse_table(path)` | `vlib.py` | Reads `entanglement10.txt` |
| `lookup(adj, method, want_path)` | `lookup.py` | Class of a graph state |

A graph is stored as a tuple of 10 integers: bit u of `adj[v]` is set if edge v–u exists.

**Example: check one orbit file by hand**

```python
import vlib as V, verify as vf
T = V.parse_table(vf.TABLE); P = V.Params(10)
raw = (vf.PAR / "orbit_600.json").read_bytes()
row, keys, auts, ext = V.check_orbit(raw, 600, T[600]["size"], T[600]["rep_edges"], P)
print(row["verdict"], row)
```

## 7. Output files

| File | Contents |
|---|---|
| `REPORT.md` | Summary of all results |
| `per_class.csv` | One row per class: sizes, check counts, PASS/FAIL, first failure witness, SHA-256 of the input file |
| `global_summary.json` | All numbers from every test, seeds, software versions, input paths |
| `results.jsonl` | Raw per-class results (used for resuming step 4) |
| `cache/` | Per-class key and \|Aut\| arrays, and the lookup index `global_sorted_*.npy` |
| `faultlab/` | Copies of 6 orbit files and their tampered versions |
| `run.log` | Log of the full run |
