import time

from quash import (
    Bucket,
    query_bucket,
    Cost,
    IntervalQuery,
    should_split_bucket
)

from recursive_splitting import recursive_split
from lookahead_splitting import lookahead_split
from generate_data import generate_events



# Goal: Evaluate and compare the performance of original QUASH, greedy recursive splitting, and lookahead splitting.

# The benchmark measures how different splitting strategies affect query efficiency as the number of genomic events
# increases, while checking that query results remain consistent.

# How it works:
# - Generate synthetic datasets of 100, 1,000, and 10,000 events.
# - Create separate buckets using the same genomic events.
# - Apply each splitting strategy using the optimization workload.
# - Evaluate performance using an independent query workload.
# - Verify that all methods return identical query results.
# - Calculate the cost reduction compared to original QUASH.

# Performance metrics:
# - Splitting time: Time required to optimize the index.
# - Execution time: Time required to process the test queries.
# - Nodes visited: Number of bucket nodes accessed.
# - Probability evaluations: Number of overlap calculations.
# - Weighted cost: Combined cost of node visits and evaluations.

# Limitations:
# - Uses synthetic genomic data rather than real biological data.
# - Execution time may vary depending on system conditions.
# - Performance depends on the query workload and event distribution.


def measure_performance(root, workload, cost):

    total_nodes = 0
    total_evaluations = 0
    total_cost = 0
    query_results = []

    start = time.perf_counter()

    # Run each query in the workload
    for q in workload:

        results, stats = query_bucket(
            root, q.a, q.b, q.tau
        )

        total_nodes += stats.nodes_visited
        total_evaluations += stats.probability_evaluations
        total_cost += cost.evaluate(stats)

        query_results.append({
            e.event_id: p for e, p in results
        })

    end = time.perf_counter()

    return {
        "time": end - start,
        "nodes": total_nodes,
        "evaluations": total_evaluations,
        "cost": total_cost,
        "results": query_results
    }


def main():

    sizes = [100, 1000, 10000]
    # Optimization workload:
    # Used to determine which bucket partitions are beneficial.
    # All splitting strategies use the same optimization queries.
    # Use the same workload from our previous test

    workload = [
        IntervalQuery(42800, 43200, 0.10),
        IntervalQuery(42900, 43100, 0.20),
        IntervalQuery(47000, 47500, 0.10)
    ]
    # Independent test workload:
    # Contains queries that were not used during index optimization.
    # Used to evaluate whether the splitting strategies improve
    # performance beyond the original optimization queries.
    
    test_workload = [
    IntervalQuery(42100, 42500, 0.10),
    IntervalQuery(43100, 43500, 0.20),
    IntervalQuery(46000, 46500, 0.10),
    IntervalQuery(47800, 48200, 0.15),
    IntervalQuery(49000, 49500, 0.20)
    ]

    # Weighted cost = alpha * nodes visited
    #               + beta * probability evaluations
    #
    # Probability evaluations are assigned a higher weight
    # because they are computationally more expensive.
    # These weights are assumed rather than empirically measured.

    cost = Cost(alpha=1, beta=5)

    for n in sizes:

        events = generate_events(n)

        # Create three separate buckets using the same data
        unsplit = Bucket(40000, 50000, events)
        original = Bucket(40000, 50000, events)
        recursive = Bucket(40000, 50000, events)
        lookahead = Bucket(40000, 50000, events)

        # Original QUASH: evaluate and perform one split
        start = time.perf_counter()

        if should_split_bucket(original, workload, cost):
            original.split()

        original_build_time = time.perf_counter() - start

        # Extended QUASH: recursively split the buckets
        start = time.perf_counter()

        splits = recursive_split(recursive, workload, cost)

        recursive_build_time = time.perf_counter() - start

        # Evaluate lookahead recursive splitting
        start = time.perf_counter()

        lookahead_splits = lookahead_split(
            lookahead, workload, cost
            )

        lookahead_build_time = time.perf_counter() - start

        before = measure_performance(
            unsplit, test_workload, cost
        )

        baseline = measure_performance(
            original, test_workload, cost
        )

        after = measure_performance(
            recursive, test_workload, cost
        )

        improved = measure_performance(
            lookahead, test_workload, cost
        )

        # Check that splitting does not change query results
        assert before["results"] == baseline["results"]
        assert baseline["results"] == after["results"]
        assert baseline["results"] == improved["results"]

        print("\nDataset size:", n)
        print("Recursive splits:", splits)
        print("Query consistency check passed")

        print("\n--- BEFORE SPLITTING ---")
        print("Execution time:", before["time"])
        print("Nodes visited:", before["nodes"])
        print("Probability evaluations:", before["evaluations"])
        print("Weighted cost:", before["cost"])

        print("\n--- ORIGINAL QUASH ---")
        print("Splitting time:", original_build_time)
        print("Execution time:", baseline["time"])
        print("Nodes visited:", baseline["nodes"])
        print("Probability evaluations:", baseline["evaluations"])
        print("Weighted cost:", baseline["cost"])

        print("\n--- RECURSIVE QUASH ---")
        print("Splitting time:", recursive_build_time)
        print("Execution time:", after["time"])
        print("Nodes visited:", after["nodes"])
        print("Probability evaluations:", after["evaluations"])
        print("Weighted cost:", after["cost"])

        print("\n--- LOOKAHEAD QUASH ---")
        print("Total splits:", lookahead_splits)
        print("Splitting time:", lookahead_build_time)
        print("Execution time:", improved["time"])
        print("Nodes visited:", improved["nodes"])
        print("Probability evaluations:", improved["evaluations"])
        print("Weighted cost:", improved["cost"])

        # Calculate improvement over original QUASH
        lookahead_reduction = (
            (baseline["cost"] - improved["cost"])
            / baseline["cost"]
        ) * 100

        print("Lookahead cost reduction:",
              round(lookahead_reduction, 2), "%")

        # Calculate improvement from greedy recursive splitting
        reduction = (
            (baseline["cost"] - after["cost"])
            / baseline["cost"]
        ) * 100

        print("\nCost reduction:", round(reduction, 2), "%")
        print("-" * 50)


if __name__ == "__main__":
    main()


# Benchmark findings:
# - Greedy recursive splitting improves performance for smaller
#   datasets but stops after the first split for larger datasets.
# - Lookahead splitting overcomes this limitation by evaluating
#   the potential benefits of deeper partitions.
# - Lookahead reduces weighted query costs by approximately
#   55-65% compared to the original QUASH baseline.
# - Lookahead requires additional splitting time but reduces
#   the number of probability evaluations during queries.
# - All methods return consistent results for the tested queries.