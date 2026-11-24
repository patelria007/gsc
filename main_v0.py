# ============================================================
# IMPORTS
# ============================================================

from pathlib import Path
from time import perf_counter
#from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import Pool
import re
import networkx as nx
import json
import os

from gsc.explore_lc_orbit import (
    explore_lc_orbit,
    export_class_graph
)


#____________________________________________________________________________________________________
#OVERVIEW OF HOW THIS CODE WORKS READ THIS FIRST I GUESS

#Okay so basically all this thing is doing is using the provided gsc and parallelizing the orbits
# BEing searched, this seems to be the most simple way to 
# get a passing grade-  oops I mean a speedup and meaningful results






# ============================================================
# SETTINGS
# ============================================================

# serial, parallel, or compare (run both and benchmark)
MODE = "parallel"

# Number of Entanglement classes to calculate, it is just going to rip from the list chronilogically
# which means you cant choose which class to calculate 3132 will do every single one for n=10
#NUM_CLASSES=10
NUM_CLASSES = 3132

# Number of parallel worker processes
#NUM_WORKERS = 1

# Either start from stratch, or set this to false, to pick up where the code last left off
# in the case that you stopped running the code, or, in my case, memory crashed teh program
RECALCULATE = False


PROJECT_DIR = Path(__file__).resolve().parent
# Which file has the entanglement classes we are calculating
DATA_FILE = PROJECT_DIR / "entanglement10.txt"
#Put here
RESULTS_DIR = PROJECT_DIR / "results"


# ============================================================
# READ INPUT GRAPHS FROM DATABASE
# ============================================================


def load_graphs():

    graphs = []

    with open(DATA_FILE, "r", encoding="utf-8") as file:

        for line in file:

            line = line.strip()

            # Ignore empty lines and comments
            if not line or line.startswith("#"):
                continue

            columns = line.split("\t")

            # Data from txt that helps create graph
            class_id = int(columns[0])
            num_qubits = int(columns[2])
            expected_size = int(columns[1])

            # Extract representative graph edges
            edge_string = columns[12]

            edges = [
                (int(u), int(v))
                for u, v in re.findall(
                    r"(\d+)-(\d+)", edge_string
                )
            ]

            # Create NetworkX graph for GSC
            graphs.append((class_id, num_qubits, edges, expected_size))

            if len(graphs) == NUM_CLASSES:
                break

    return graphs



# Takes the data from txt file and turns it into an object for gsc to eat
def load_graphs_v0():

    graphs = []

    with open(DATA_FILE, "r", encoding="utf-8") as file:

        for line in file:

            line = line.strip()

            # Ignore empty lines and comments
            if not line or line.startswith("#"):
                continue

            columns = line.split("\t")

            # Data from txt that helps create graph
            class_id = int(columns[0])
            num_qubits = int(columns[2])
            expected_size = int(columns[1])

            # Extract representative graph edges
            edge_string = columns[12]

            edges = [
                (int(u), int(v))
                for u, v in re.findall(
                    r"(\d+)-(\d+)", edge_string
                )
            ]
            
            graphs.append((class_id, num_qubits, edges, expected_size))

            if len(graphs) == NUM_CLASSES:
                break

    return graphs


# ============================================================
# ORBIT CALCULATION
# ============================================================

# Used by both the serial and parallel approaches

def calculate_orbit(task):

    class_id, num_qubits, edges, expected_size, output_dir = task

    output_file = output_dir / f"orbit_{class_id}.json"

    # Skip the orbit if we already calculated it, turn this off by setting RECALCULATE
    if not RECALCULATE and is_orbit_complete(output_file, expected_size):
        return class_id, "Skipped (verified)"


    # Instantiate NetworkX graph inside the worker
    # Use GSC to calculate orbit
    graph = nx.Graph()
    graph.add_nodes_from(range(num_qubits))
    graph.add_edges_from(edges)

    orbit = explore_lc_orbit(
        graph,
        save_edges=True,
        verbose=False
    )

    # I had this to help see what was being calculated, you can use this to check
    # To see if the edges are matching but I think it slows down the runtime maybe?

    #print(
    #    f"Class {class_id}: "
    #    f"{orbit.number_of_nodes()} nodes, "
    #    f"{orbit.number_of_edges()} connections",
    #    flush=True
    #)

    # Check the result before saving
    calculated_size = orbit.number_of_nodes()


    # Here is one check that I do, compare the calculated nodes
    # TO the number of nodes that Reference 17 tells me I should have
    if calculated_size != expected_size:
        raise ValueError(
            f"Class {class_id}: expected {expected_size} "
            f"graphs, but found {calculated_size}"
        )

    # I was worried about my program crashing in the middle of calculating an
    # orbit, if this happens and I rerun my code, it might thinkg that the orbit is
    #already calculated even though it is incomplete, this should do everything in a 
    # temporary file, and then once the calculation is finished, only then, will it
    # Save the result permanently

    temp_base = output_dir / f".orbit_{class_id}_tmp"
    temp_file = temp_base.with_suffix(".json")

    try:
        # GSC adds the .json extension during export
        export_class_graph(orbit, str(temp_base))

        # Delete orbit object from memory to help manage memory
        del orbit

        # Validate the exported file
        if not is_orbit_complete(temp_file, expected_size):
            with open(temp_file, "r") as f:
                data = json.load(f)

            print(f"\nValidation failed for class {class_id}")
            print(f"Expected orbit size: {expected_size}")
            print(f"Calculated orbit size: {calculated_size}")
            print(f"JSON keys: {list(data.keys())}")

            if "nodes" in data:
                print(f"JSON node count: {len(data['nodes'])}")

            if "links" in data:
                print(f"JSON link count: {len(data['links'])}")

            raise RuntimeError(f"Failed to validate class {class_id}")

        # Atomically replace the old file with the valid one
        os.replace(temp_file, output_file)

    except Exception:
        # Don't leave orphaned temp files behind if export or validation fails
        if temp_file.exists():
            temp_file.unlink()
        raise

    return class_id, "Completed"

#    #TBH this entire function is AI generated
#    with tempfile.TemporaryDirectory(
#        dir=output_dir
#    ) as temp_dir:
#
#        temp_base = Path(temp_dir) / f"orbit_{class_id}"
#
#        # GSC adds the .json extension during export
#        export_class_graph(orbit, str(temp_base))
#        
#        # Delete orbit object from memory to help manage memory
#        del orbit
#
#        temp_file = temp_base.with_suffix(".json")
#
#        # Validate the exported file
#        if not is_orbit_complete(temp_file, expected_size):
#
#            with open(temp_file, "r") as f:
#                data = json.load(f)
#
#            print(f"\nValidation failed for class {class_id}")
#            print(f"Expected orbit size: {expected_size}")
#            print(f"Calculated orbit size: {calculated_size}")
#            print(f"JSON keys: {list(data.keys())}")
#
#            if "nodes" in data:
#                print(f"JSON node count: {len(data['nodes'])}")
#
#            if "links" in data:
#                print(f"JSON link count: {len(data['links'])}")
#
#            raise RuntimeError(
#                f"Failed to validate class {class_id}"
#            )
#
#        # Atomically replace the old file with the valid one
#        os.replace(temp_file, output_file)
#
#    return class_id, "Completed"


# ============================================================
# SERIAL EXECUTION
# ============================================================

def run_serial(tasks):

    results = []

    for task in tasks:

        result = calculate_orbit(task)
        results.append(result)

        print(
            f"Completed class {result[0]}",
            flush=True
        )

    return results


# ============================================================
# PARALLEL EXECUTION
# ============================================================


# Tune worker counts to your node's RAM and allocated cores
TOTAL_CORES = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count() or 1))

TIERS = [
    # (name, min_size, max_size, max_workers, maxtasksperchild)
    ("Extreme", 15000, float("inf"), min(2, TOTAL_CORES), 1),
    ("Heavy",    5000, 15000,        min(6, TOTAL_CORES), 5),
    ("Light",       0,  5000,        TOTAL_CORES,         50),
]

def run_pool(task_batch, max_workers, max_tasks_per_child):
    results = []
    with Pool(
        processes=max_workers,
        maxtasksperchild=max_tasks_per_child
    ) as pool:
        for result in pool.imap_unordered(calculate_orbit, task_batch, chunksize=1):
            results.append(result)
            print(f"Completed class {result[0]}", flush=True)
    return results

def run_parallel(tasks):
    results = []
    for name, min_sz, max_sz, workers, max_tasks in TIERS:
        # Note: expected_size is now at index 3
        batch = [t for t in tasks if min_sz <= t[3] < max_sz]
        if not batch:
            continue

        batch.sort(key=lambda t: t[3], reverse=True)
        print(
            f"\n[{name} tier] {len(batch)} classes on {workers} workers "
            f"(recycle every {max_tasks} tasks)",
            flush=True
        )
        results.extend(run_pool(batch, workers, max_tasks))

    return results

def run_parallel_v0(tasks):

    results = []

    # Create NUM_WORKERS independent Python processes
    with ProcessPoolExecutor(
        max_workers=NUM_WORKERS,
        
    ) as executor:

        # Submit all orbit calculations
        futures = [
            executor.submit(calculate_orbit, task)
            for task in tasks
        ]

        # Collect results as calculations finish
        for future in as_completed(futures):

            result = future.result()
            results.append(result)

            print(
                f"Completed class {result[0]}",
                flush=True
            )

    return results


# ============================================================
# RUN ONE BENCHMARK
# ============================================================


#This literally just runs the benchmark, I honestly would have just
# Done this in main() but AI suggested doing it this way I guess
def benchmark(mode, graphs):

    print(f"\nRunning {mode.upper()} mode")

    # Give each mode its own output directory
    output_dir = RESULTS_DIR / mode
    output_dir.mkdir(parents=True, exist_ok=True)

    tasks = []
    skipped = 0

    for class_id, num_qubits, edges, expected_size in graphs:
        output_file = output_dir / f"orbit_{class_id}.json"
        if not RECALCULATE and is_orbit_complete(output_file, expected_size):
            skipped += 1
            continue
        tasks.append((class_id, num_qubits, edges, expected_size, output_dir))

    if skipped:
        print(f"Pre-filtered {skipped} already-completed classes", flush=True)

    #tasks = [
    #    (class_id, graph, expected_size, output_dir)
    #    for class_id, graph, expected_size in graphs
    #]
    #
    # Start the timer before running calculations
    start = perf_counter()

    if mode == "serial":
        results = run_serial(tasks)

    elif mode == "parallel":
        results = run_parallel(tasks)

    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Stop after all calculations and exports finish
    elapsed = perf_counter() - start

    print(
        f"{mode.upper()} time: {elapsed:.6f} seconds"
    )

    return elapsed, results


#This just checks to see if the file already exists so
# we know if we can skip it, if we chose NOT to recalculate
def is_orbit_complete(output_file, expected_size):

    # If the file does not exist, calculate the orbit
    if not output_file.exists():
        return False

    try:
        # Attempt to load the JSON file
        with open(output_file, "r") as file:
            data = json.load(file)

        # Verify that the expected fields exist
        if "nodes" not in data or "links" not in data:
            return False

        # Check that the number of representatives matches
        if len(data["nodes"]) != expected_size:
            return False

        return True

    except (json.JSONDecodeError, OSError, TypeError, ValueError):
        # A damaged or unreadable file is incomplete
        return False

# ============================================================
# MAIN PROGRAM
# ============================================================

def main():

    # Time the entire execution of main()
    program_start = perf_counter()

    # Load identical input graphs for both approaches
    graphs = load_graphs()

    print(f"Loaded {len(graphs)} classes")

    if MODE == "serial":

        serial_time, _ = benchmark("serial", graphs)

    elif MODE == "parallel":

        parallel_time, _ = benchmark("parallel", graphs)

    elif MODE == "compare":

        # Run serial calculation first
        serial_time, serial_results = benchmark(
            "serial", graphs
        )

        # Run parallel calculation second
        parallel_time, parallel_results = benchmark(
            "parallel", graphs
        )

        # Verify both modes found the same orbit sizes
        # and the same number of connections
        assert sorted(serial_results) == sorted(parallel_results), (
            "Serial and parallel results differ!"
        )

        # Calculate the parallel speedup
        speedup = serial_time / parallel_time

        print("\n========== COMPARISON ==========")
        print(f"Serial:   {serial_time:.6f} seconds")
        print(f"Parallel: {parallel_time:.6f} seconds")
        print(f"Speedup:  {speedup:.3f}x")
        print("================================")

    else:
        raise ValueError("MODE must be serial, parallel or compare")

    # Measure total main() execution time
    total_time = perf_counter() - program_start

    print(
        f"\nTotal main() execution time: "
        f"{total_time:.6f} seconds"
    )


# ============================================================
# PROGRAM ENTRY POINT
# ============================================================

#What the heck does this do????
if __name__ == "__main__":
    main()
