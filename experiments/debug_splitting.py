from quash import (
    Bucket,
    Cost,
    IntervalQuery,
    evaluate_split,
    should_split_bucket
)

from generate_data import generate_events


# Goal: Understand why additional splits are rejected
# Investigate why greedy recursive splitting stops
# after the first split for larger datasets.
#
# How it works:
# - Generate datasets of different sizes.
# - Evaluate the splitting benefit of the root bucket.
# - Calculate the amortized splitting cost and net gain.
# - Evaluate the left and right child buckets.
# - Determine whether each bucket should be split.
#
# Findings:
# - The root bucket has a positive net gain for all datasets.
# - Both child buckets have negative net gains for datasets
#   containing 1000 and 10000 events.
# - These results explain why greedy splitting stops early
#   and motivate the development of lookahead splitting.

workload = [
    IntervalQuery(42800, 43200, 0.10),
    IntervalQuery(42900, 43100, 0.20),
    IntervalQuery(47000, 47500, 0.10)
]

cost = Cost(alpha=1, beta=5)


def inspect_bucket(bucket, name):

    benefit = evaluate_split(bucket, workload, cost)

    # Use the default cost parameters from quash.py
    split_cost = bucket.summary.count / 1000

    print("\nBucket:", name)
    print("Range:", bucket.low, "-", bucket.high)
    print("Number of events:", bucket.summary.count)
    print("Split benefit:", benefit)
    print("Amortized split cost:", split_cost)

    if benefit is not None:
        print("Net gain:", benefit - split_cost)

    print("Should split:",
          should_split_bucket(bucket, workload, cost))


for n in [100, 1000, 10000]:

    print("\nDataset size:", n)

    events = generate_events(n)

    root = Bucket(40000, 50000, events)

    inspect_bucket(root, "Root")

    if should_split_bucket(root, workload, cost):

        root.split()

        inspect_bucket(root.left, "Left child")
        inspect_bucket(root.right, "Right child")

    print("-" * 50)

