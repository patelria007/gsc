# ============================================================
# IMPORTS
# ============================================================

from pathlib import Path
from time import perf_counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import re
import networkx as nx
import json
import os
import tempfile
import argparse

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
# READ INPUT GRAPHS FROM DATABASE
# ============================================================


# Takes the data from txt file and turns it into an object for gsc to eat
def load_graphs(data_file, num_classes):

    graphs = []

    with open(data_file, "r", encoding="utf-8") as file:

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
            graph = nx.Graph()
            graph.add_nodes_from(range(num_qubits))
            graph.add_edges_from(edges)

            graphs.append((class_id, graph, expected_size))

            if len(graphs) == num_classes:
                break

    return graphs


# ============================================================
# ORBIT CALCULATION
# ============================================================

# Used by both the serial and parallel approaches

def calculate_orbit(task):

    class_id, graph, expected_size, output_dir, recalculate = task

    pid = os.getpid()
    print(f"[DEBUG] [PID: {pid}] Worker picked up class {class_id}...", flush=True)

    output_file = output_dir / f"orbit_{class_id}.json"

    # Skip the orbit if we already calculated it, turn this off by setting RECALCULATE
    if not recalculate and is_orbit_complete(output_file, expected_size):
        return class_id, "Skipped (verified)"

    try:

        # Use GSC to calculate orbit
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

        #TBH this entire function is AI generated
        with tempfile.TemporaryDirectory(
            dir=output_dir
        ) as temp_dir:

            temp_base = Path(temp_dir) / f"orbit_{class_id}"

            # GSC adds the .json extension during export
            export_class_graph(orbit, str(temp_base))

            temp_file = temp_base.with_suffix(".json")

            # Validate the exported file
            if not is_orbit_complete(temp_file, expected_size):

                import json

                with open(temp_file, "r") as f:
                    data = json.load(f)

                print(f"[DEBUG] [PID: {pid}] Validation failed for class {class_id}")
                print(f"[DEBUG] [PID: {pid}] Expected orbit size: {expected_size}")
                print(f"[DEBUG] [PID: {pid}] Calculated orbit size: {calculated_size}")
                print(f"[DEBUG] [PID: {pid}] JSON keys: {list(data.keys())}")

                if "nodes" in data:
                    print(f"[DEBUG] [PID: {pid}] JSON node count: {len(data['nodes'])}")

                if "links" in data:
                    print(f"[DEBUG] [PID: {pid}] JSON link count: {len(data['links'])}")

                raise RuntimeError(
                    f"Failed to validate class {class_id}"
                )

            # Atomically replace the old file with the valid one
            os.replace(temp_file, output_file)

        # Nuke heavy objects before returning
        # Forces garbage collection to free memory - important in parallel execution
        del orbit
        import gc
        gc.collect()

        return class_id, "Completed"

    except Exception as e:
        # This prevents a single graph error from taking down the entire pool
        print(f"[ERROR] [PID: {pid}] Class {class_id} crashed: {str(e)}", flush=True)
        return class_id, f"Failed: {str(e)}"


# ============================================================
# SERIAL EXECUTION
# ============================================================

def run_serial(tasks):
    pid = os.getpid()
    results = []
    for task in tasks:
        result = calculate_orbit(task)
        results.append(result)
        print(f"[DEBUG] [PID: {pid}] Completed class {result[0]}", flush=True)
    return results


# ============================================================
# PARALLEL EXECUTION
# ============================================================

def run_parallel(tasks, num_workers):
    print(f"[DEBUG] [PID {os.getpid()}] Starting parallel pool with {num_workers} workers...")

    # Map orbit calculations before submitting - chunk them first to avoid bloating head process
    # Basically, batches tasks together - reduces inter-process communication (IPC) overhead
    # executor.map handles the iteration and chunking directly
    with ProcessPoolExecutor(max_workers=num_workers) as executor:
        results = list(executor.map(calculate_orbit, tasks, chunksize=10))
            
    return results

# def run_parallel(tasks):

#     results = []

#     # Create NUM_WORKERS independent Python processes
#     with ProcessPoolExecutor(
#         max_workers=NUM_WORKERS,
        
#     ) as executor:

#         futures = [
#             executor.map(calculate_orbit, tasks, chunksize=10)
#             #executor.submit(calculate_orbit, task)
#             for task in tasks
#         ]

#         # Collect results as calculations finish
#         for future in as_completed(futures):

#             result = future.result()
#             results.append(result)

#             print(
#                 f"Completed class {result[0]}",
#                 flush=True
#             )

#     return results


# ============================================================
# RUN ONE BENCHMARK
# ============================================================
def benchmark(mode, graphs, args):

    print(f"[DEBUG] [PID: {os.getpid()}] Running {mode.upper()} mode")

    # Give each mode its own output directory
    output_dir = args.results_dir / mode
    output_dir.mkdir(parents=True, exist_ok=True)

    # Converted [] to () to make it a generator expression - more memory efficient for large datasets
    print(f"[DEBUG] [PID: {os.getpid()}] CREATING TASKS...")
    tasks = (
        (class_id, graph, expected_size, output_dir, args.recalculate)
        for class_id, graph, expected_size in graphs
    )
    print(f"[DEBUG] [PID: {os.getpid()}] TASKS PREPARED")

    # Start the timer before running calculations
    start = perf_counter()

    if mode == "serial":
        print(f"[DEBUG] [PID: {os.getpid()}] RUNNING TASKS IN SERIAL...")
        results = run_serial(tasks)
    elif mode == "parallel":
        print(f"[DEBUG] [PID: {os.getpid()}] RUNNING TASKS IN PARALLEL...")
        results = run_parallel(tasks, args.workers)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    print(f"[DEBUG] [PID: {os.getpid()}] {mode.upper()} MODE COMPLETED")

    # Stop after all calculations and exports finish
    elapsed = perf_counter() - start

    print(f"[DEBUG] [PID: {os.getpid()}] {mode.upper()} time: {elapsed:.6f} seconds")

    return elapsed, results


# This just checks to see if the file already exists so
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

def print_arguments(args):
    print("[DEBUG] ARGUMENTS:")
    for key, value in vars(args).items():
        print(f"  {key.upper()}: {value}")

def main():

    pid = os.getpid()

    print(f"[DEBUG] [PID: {pid}] READING SETTINGS...")

    # ============================================================
    # SETTINGS
    # ============================================================
    parser = argparse.ArgumentParser(description="Parallel Orbit Calculator for GSC")
    parser.add_argument("--mode", choices=["serial", "parallel", "compare"], default="parallel", help="Execution mode: serial, parallel, or compare")
    parser.add_argument("--num-classes", type=int, default=3132, help="Number of entanglement classes to calculate")
    parser.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count())), help="Number of parallel worker processes")
    parser.add_argument("--recalculate", action="store_true", help="Force recalculation of existing orbits")
    
    project_dir = Path(__file__).resolve().parent
    parser.add_argument("--data-file", type=Path, default=project_dir / "entanglement10.txt", help="Path to the input data file")
    parser.add_argument("--results-dir", type=Path, default=project_dir / "results", help="Directory to store results")
    args = parser.parse_args()

    print_arguments(args)

    # Time the entire execution of main()
    print(f"[DEBUG] [PID: {pid}] STARTING TIMER...")
    program_start = perf_counter()

    # Load identical input graphs for both approaches
    graphs = load_graphs(args.data_file, args.num_classes)
    print(f"[DEBUG] [PID: {pid}] Loaded {len(graphs)} classes")

    if args.mode == "serial":
        serial_time, _ = benchmark("serial", graphs, args)
    elif args.mode == "parallel":
        parallel_time, _ = benchmark("parallel", graphs, args)
    elif args.mode == "compare":
        serial_time, serial_results = benchmark("serial", graphs, args)
        parallel_time, parallel_results = benchmark("parallel", graphs, args)
        
        assert sorted(serial_results) == sorted(parallel_results), "Serial and parallel results differ!"
        print("\n========== COMPARISON ==========")
        print(f"Serial:   {serial_time:.6f} seconds")
        print(f"Parallel: {parallel_time:.6f} seconds")
        print(f"Speedup:  {(serial_time / parallel_time):.3f}x")
        print("================================")

    print(f"\nTotal main() execution time: {perf_counter() - program_start:.6f} seconds")


# ============================================================
# PROGRAM ENTRY POINT
# ============================================================

# What the heck does this do????
# RP: This is a common Python idiom that checks if script is being ran directly (instead of being imported as a module). 
# If it's ran directly, it calls main() to start program. This allows the script to be used both as standalone program
# and as importable module without executing main logic upon import.
if __name__ == "__main__":
    main()
