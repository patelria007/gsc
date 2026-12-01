# Verification Report: n = 10 LC-Orbit Dataset

**Dataset:** `Orbital Search/results/parallel/orbit_<id>.json`: 3132 files, class ids 587–3718.
**Archive copy:** the orbit files in `orb_search_results.tar.gz` (`results_c5/parallel` and `results_c5/serial`) were compared file by file with these. They are identical except for the stored `"hash"` field, which the verification does not use, so the results below apply to them as well.
**Verdict: PASS.** Every test passed; no class failed.

---

## 1. Summary

| Claim | Tests | Result |
|---|---|---|
| **1. Completeness:** every connected 10-vertex graph class appears exactly once | A1, A2, A3 | **PASS** |
| **2. Orbit correctness:** each file is exactly one LC orbit, and it is the orbit the table says | C1, C2, C3, C4 | **PASS** (3132 / 3132 files) |
| **3. Mapping correctness:** looking up any 10-vertex connected graph returns its LC orbit | follows from 1 + 2; B1, B2, B3 as sampled evidence | **PASS** |
| The checking code itself works | P1–P4 self-tests, P5 fault injection | **PASS** |

---

## 2. Method

- **Independent of gsc:** the code that made the dataset (gsc) is never imported, and its stored `"hash"` field is never used.
- **LC operation:** written from scratch with bitmasks. At vertex v, every pair of v's neighbours has its edge toggled.
- **Canonical key:** every graph gets a 45-bit integer from igraph (BLISS). Two graphs have the same key exactly when they are isomorphic.
- **Code:** `verify.py` (commands), `vlib.py` (functions) and `lookup.py` (class of a given graph state). See `README_Verification.md` for how to run them.
- **Link direction:** in the orbit files, a link's vertex group can refer to either end of the link. This is how gsc saves its data, so a link is accepted if it is valid in either direction.

---

## 3. Self-tests (P1–P4): all PASS

| Test | What it checks | Samples | Result |
|---|---|---|---|
| P1 | Relabelling a graph does not change its key | 100,000 random graphs | PASS (0 errors) |
| P2 | LC is correct: path 0-1-2-3 at vertex 1 gives the paw, LC twice gives the original graph, and it matches a networkx version | 10,000 random graphs | PASS (0 errors) |
| P3 | Full test suite on a hand-built 4-vertex dataset passes, and three planted errors are caught | 2 toy orbits | PASS |
| P4 | Key equality agrees with networkx's isomorphism test | 100,000 graph pairs | PASS (0 disagreements) |

---

## 4. Completeness (A1–A3): all PASS

| Test | What it checks | Result |
|---|---|---|
| A1 | Every stored graph has vertices 0–9, no loops or repeated edges, and is connected | PASS: 11,716,571 graphs, 0 bad |
| A2 | The number of labelled graphs covered, Σ 10!/\|Aut\|, equals the number of connected labelled 10-vertex graphs, c₁₀ | PASS: 34,496,488,594,816 = c₁₀ exactly |
| A3 | No graph class appears twice anywhere in the dataset | PASS: 0 duplicates |
| — | Total graph count | 11,716,571, matches the table |

**Why this proves Claim 1:**
- Every stored graph is a valid connected graph (A1).
- No class is stored twice (A3).
- The labelled count is exactly right (A2).

So no class can be missing, and every class appears exactly once.

---

## 5. Orbit correctness (C1–C4): 3132 / 3132 files PASS

| Test | What it checks | Result |
|---|---|---|
| C1 | The file is valid JSON, its node count matches the table, and there are no duplicates inside the file | PASS (all files) |
| C2 | The file's first node (node 0) is the table's representative for that class | PASS (all files) |
| C3 | **Closure:** applying LC to any node at any vertex gives a graph already in the file. **Reachability:** every node can be reached from node 0 by LC steps | PASS: 0 violations, 0 unreached nodes |
| C4 | Every stored link is a real LC step | PASS: 0 bad links out of 54,479,434 |

**Why this proves Claim 2:**
- Closure and reachability together mean the file contains exactly the LC orbit of node 0.
- C2 shows that node 0 is the table's class.

---

## 6. Mapping (B1–B3): all PASS

**Why it is proved:** completeness puts every graph in exactly one file, and that file is its LC orbit. So looking a graph up by its key always returns the right orbit.

The sampled checks below confirm this in practice.

| Test | What it checks | Samples | Result |
|---|---|---|---|
| B1 | A relabelled stored graph is found in its own orbit | 200,000 | PASS (all) |
| B2 | A graph after a random LC walk of 1–50 steps (then relabelled) is still found in the same orbit | 100,000 | PASS (all) |
| B3 | Brand-new random connected graphs (not taken from the dataset) are all found, and following the file's links leads back to node 0 | 20,000 | PASS (all found, all paths work) |

**Lookup tool.** `lookup.py` returns the class of any 10-qubit graph state in two independent ways:
- `index`: binary search of the graph's key among all stored keys.
- `search`: explore the graph's LC orbit until a table representative is reached. This method does not use the stored orbits.

On 300 test graphs both methods agreed every time: 150 random connected graphs, and 150 table representatives after random LC walks and relabelling. Every LC certificate printed by `--path` was replayed and reached the representative exactly.

---

## 7. Fault injection (P5): every planted error was caught

Errors were planted in **copies** of six orbit files (`faultlab/`) and in copies of the saved key arrays. The original files were never changed.

| # | Planted error | Caught by |
|---|---|---|
| 1 | Delete a node | C1, C3 |
| 2 | Duplicate a node | C1, A3 |
| 3 | Replace a node with a disconnected graph | A1, C3 |
| 4 | Copy a key from another orbit | A3 |
| 5 | Flip one edge in a stored graph | C3, C4 |
| 6 | Corrupt a link's vertex, or its target | C4 |
| 7 | Relabel every graph (a harmless change) | correctly **not** flagged |
| 8 | Replace LC with "do nothing" | C3, C4 |

---

## 8. Run details

| Item | Value |
|---|---|
| Main run time | about 42 min on 2 worker processes (full pipeline about 50 min) |
| Software | Python 3.13.3, igraph 1.0.0, numpy 2.5.5, networkx 3.7 |
| Random seeds | fixed and recorded in `global_summary.json` |
| Per-class results | `per_class.csv` (one row per class) |
| All numbers | `global_summary.json` |
