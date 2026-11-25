from quash import (
    Bucket,
    Cost,
    IntervalQuery,
    query_bucket
)

from generate_data import generate_events


# Goal: Determine whether deeper splitting
# can reduce the query cost
# Investigate how splitting depth affects query performance
# and identify potential limitations of greedy recursive splitting.
#
# How it works:
# - Generate datasets of 100, 1000, and 10000 genomic events.
# - Force buckets to split to different depths from 0 to 5.
# - Execute the same query workload at each depth.
# - Measure nodes visited, probability evaluations, and weighted cost.
# - Compare performance across different splitting depths.
#
# Findings:
# - Deeper partitions can reduce probability evaluations.
# - For larger datasets, the query cost increases at depth 2
#   but decreases significantly at depth 3.
# - Greedy splitting may miss these deeper improvements.
# - These findings motivate the use of lookahead splitting.
#
# Limitation:
# - Forced splitting does not consider whether individual
#   splits are beneficial or account for splitting overhead.


def split_to_depth(bucket, max_depth, depth=0):

    # Stop when the maximum depth is reached
    if depth >= max_depth:
        return

    # Stop if the bucket contains too few events
    if bucket.summary.count < 2:
        return

    # Split the bucket
    if bucket.split():

        # Continue splitting the children
        split_to_depth(bucket.left, max_depth, depth + 1)
        split_to_depth(bucket.right, max_depth, depth + 1)


def main():

    sizes = [100, 1000, 10000]

    workload = [
        IntervalQuery(42800, 43200, 0.10),
        IntervalQuery(42900, 43100, 0.20),
        IntervalQuery(47000, 47500, 0.10)
    ]

    cost = Cost(alpha=1, beta=5)

    for n in sizes:

        events = generate_events(n)

        print("\nDataset size:", n)

        # Test different levels of splitting
        for depth in range(6):

            root = Bucket(40000, 50000, events)

            split_to_depth(root, depth)

            total_cost = 0
            total_nodes = 0
            total_evaluations = 0

            for q in workload:

                results, stats = query_bucket(
                    root, q.a, q.b, q.tau
                )

                total_cost += cost.evaluate(stats)
                total_nodes += stats.nodes_visited
                total_evaluations += stats.probability_evaluations

            print("\nDepth:", depth)
            print("Nodes visited:", total_nodes)
            print("Probability evaluations:", total_evaluations)
            print("Weighted cost:", total_cost)

        print("-" * 50)


if __name__ == "__main__":
    main()
