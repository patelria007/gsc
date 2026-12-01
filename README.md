# gsc - Graph State Compass (Parallel $n=10$ Orbit Pipeline)

This repository modifies the work of Sam Morley-Short in [gsc](https://github.com/sammorley-short/gsc/tree/v2.0). Our work is for the **CSC 791 / ECE 591: Quantum Communications & Networks** graduate class at NC State University.

* **Professor:** Dr. Jianqing Liu  
* **Group Members:** Ria Patel, Michael Ruhmel, Abhishek Das, Selina Nie
* **Semester:** Fall 2026

Base `gsc` source files were imported from the [Zenodo artifact](https://zenodo.org/records/2582616) rather than [GitHub](https://github.com/sammorley-short/gsc), modernized from Python 2 / NetworkX 1.x to Python 3.10+ / NetworkX 3.x, and wrapped in a 3-tier Largest Processing Time (LPT) multiprocessing pipeline to enumerate and verify all 3,132 local Clifford (LC) equivalence classes for $n=10$ qubits.

---

## Installation & Dependencies

**Requirements:** Python `>=3.10` and [`uv`](https://github.com/0xdolan/uv-cheatsheet). Core dependencies (`networkx`, `pynauty>=2.8.8.1`, `numpy`, `sympy`, `matplotlib`, `abp`) are pinned in `pyproject.toml` and `uv.lock`.

```bash  
# 1. Install dependencies into a local virtual environment  
uv sync

# 2. Activate the environment  
source .venv/bin/activate  
```

--- 

# Configuration Parameters (main.py)  
Edit the settings block at the top of `main.py` before running:

| Parameter | Default | Description |
| :---- | :---- | :---- |
| MODE | "parallel" | "serial" (1 core), "parallel" (3-tier LPT multiprocessing), or "compare" (runs both and cross-validates results). |
| NUM_CLASSES | 3132 | Number of LC classes to read from entanglement10.txt (3132 = full $n=10$ dataset). Set to 10 or 50 for a quick test. |
| RECALCULATE | True | True overwrites existing outputs for a fresh benchmark; False pre-filters verified JSONs and resumes from checkpoints. |
| DATA_FILE | entanglement10.txt | Input database of $n=10$ representative graphs and expected orbit sizes (Reference 17). |
| RESULTS_DIR | results/ | Root output directory (writes to `<RESULTS_DIR>/<mode>/`). |
| TOTAL_CORES | Auto-detected | Uses SLURM_CPUS_PER_TASK if set, otherwise falls back to `os.cpu_count()`. |

### Parallel Scheduling Tiers (`TIERS` in `main.py`)  
Orbits are bucketed by expected size and sorted largest-first (LPT) within each tier (`chunksize=1`) to avoid straggler tail latency, with worker recycling (`maxtasksperchild`) to return fragmented memory to the OS:

| Tier | Orbit Size Range | Workers | maxtasksperchild |
| :---- | :---- | :---- | :---- |
| **Extreme** | **$\geq 15,000$** | TOTAL_CORES | 5 |
| **Heavy** | **$5,000 - 14,999$** | TOTAL_CORES | 20 |
| **Light** | **$<5,000$** | TOTAL_CORES | 50 |

## Running & Testing the Code

### Quick Verification Test (Recommended for Grading)  
To test the pipeline end-to-end and cross-validate serial vs. parallel outputs in a few seconds:

1. Open `main.py` and set `MODE = "compare"`, `NUM_CLASSES = 10`, and `RECALCULATE = True`.  
2. Run `python main.py`. This executes both modes, asserts that serial and parallel produce identical (`class_id`, `expected_size`) mappings, and writes verified JSONs and `timings_<mode>.csv` logs.

### Full $n=10$ Dataset Generation  
Set `MODE = "parallel"` and `NUM_CLASSES = 3132` in `main.py`, then run `python main.py`.

On an HPC cluster with Slurm, adapt `submit_job.sh` and submit via `sbatch submit_job.sh`.

## 

## Verification & Completeness Functions  
Correctness and completeness are enforced at three levels inside main.py:

1. **In-Memory Orbit Size Check (calculate_orbit):** Compares `orbit.number_of_nodes()` against `expected_size` from `entanglement10.txt` immediately after `explore_lc_orbit()` finishes, raising a `ValueError` on any mismatch.  
2. **Post-Export JSON Validation & Atomic Writes (is_orbit_complete + os.replace):** Each orbit is exported to a hidden temp file (.`orbit_<id>_tmp.json`), reloaded from disk, and checked by `is_orbit_complete()` to confirm valid JSON, presence of both "nodes" and "links" keys, and exact `len(data["nodes"]) == expected_size`. Only verified files are atomically renamed to `orbit_<id>.json`.  
3. **Cross-Mode Validation (`MODE = "compare"` in main):** Asserts that serial and parallel execution produce identical sorted (`class_id`, `expected_size`) tuples across all processed classes.

## Independent Verification of the Dataset

The `Verification/` folder contains an independent check of the full $n=10$ dataset (completeness, orbit correctness and state-to-orbit mapping) that does not use gsc, plus `lookup.py`, which returns the entanglement class of any 10-qubit graph state. Setup, input paths, commands and results are described in [`Verification/README_Verification.md`](Verification/README_Verification.md); the results are summarised in `Verification/REPORT.md`.

## Output & Dataset Structure

* **Per-Class Orbit Files:** `<RESULTS_DIR>/<mode>/orbit_<class_id>.json` 
  * "nodes": List of LC-equivalent graph states, each containing "edges" (edge list), "hash" (canonical Nauty hash), and "id".  
  * "links": Local complementation transitions between states ("source", "target", "ops", "equivs").  
* **Timing Logs:** `<RESULTS_DIR>/<mode>/timings_<mode>.csv` (flushed per class with columns `class_id,expected_size,elapsed_sec,status`).  
* **Full $n=10$ Dataset Archive:** All 3,132 verified JSON files (11,716,571 total graph states) are archived in `results/orb_search_results.tar.gz` (~1.4 GB). 
   *(Note: If cloning via Git, run git lfs pull to fetch the archive, or download it directly from the repo: https://github.com/patelria007/gsc/tree/master.*

## Benchmark Summary (NC State ARC Cluster, Node c2)

* **Hardware:** 16 CPU cores (AMD EPYC Turin), 125 GiB usable RAM (128 GB DDR5), 0B swap.  
* **Dataset Scale:** 3,132 LC classes, 11,716,571 graph states (orbit sizes: min 2, median 1,366, max 27,356).  
* **Runtime:** **5.19 hours** (18,686.5 s) serial vs. **~24 to 30 minutes** 16-core parallel wall time (6.34 CPU-hours total; **~10.7x to 13.1x speedup**).  
* **Memory:** Peak RSS stayed at **~480 MB per worker** on the Extreme tier (**< 8 GB total** across all 16 cores). Worker recycling eliminated the late-run GC/memory stalls observed on 115 classes in serial mode.

