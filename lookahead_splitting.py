from quash import Bucket, query_bucket


# Goal: Evaluate future splitting benefits
# instead of only considering immediate gains
# Improves greedy recursive splitting by considering the potential benefits of deeper partitions.
# A single split may increase the query cost, while further splitting may significantly reduce it. Lookahead evaluates
# these possibilities before accepting or rejecting a split.

# How it works:
# - Calculate the current query cost of the bucket.
# - Create temporary buckets to evaluate candidate partitions.
# - Evaluate one-level and two-level splitting candidates.
# - Select the candidate with the highest positive net gain.
# - Apply the selected partition and continue recursively.
# - Stop when no beneficial candidate is found or the
#   depth or minimum event limit is reached.

# Advantages:
# - Helps overcome the local optimum problem.
# - Can reduce query costs and probability evaluations.

# Limitations:
# - Requires additional computation during optimization.
# - May increase memory usage due to additional tree nodes.
# - Does not guarantee a globally optimal partition.

# Parameters:
# bucket: Current bucket containing genomic events.
# workload: Collection of queries used to optimize the index.
# cost: Weighted query cost function.
# max_depth: Maximum allowed depth of the bucket tree.
# min_events: Minimum number of events required for splitting.
# lookahead: Number of splitting levels evaluated in advance.
# depth: Current depth of the bucket in the tree.
#
# Returns:
# Total number of successful bucket splits.


def workload_cost(bucket, workload, cost):

    total = 0

    for q in workload:

        _, stats = query_bucket(
            bucket, q.a, q.b, q.tau
        )

        total += cost.evaluate(stats)

    return total


def temporary_split(bucket, levels, min_events):

    if levels <= 0:
        return 0, 0

    if bucket.summary.count < min_events:
        return 0, 0

    # Estimate the restructuring cost
    split_cost = bucket.summary.count

    if not bucket.split():
        return 0, 0

    left_splits, left_cost = temporary_split(
        bucket.left, levels - 1, min_events
    )

    right_splits, right_cost = temporary_split(
        bucket.right, levels - 1, min_events
    )

    total_splits = 1 + left_splits + right_splits

    total_cost = split_cost + left_cost + right_cost

    return total_splits, total_cost


def lookahead_split(bucket, workload, cost,
                    max_depth=5, min_events=2,
                    lookahead=2, depth=0):

    if depth >= max_depth:
        return 0

    if not workload:
        return 0

    splits = 0

    if bucket.is_leaf():

        if bucket.summary.count < min_events:
            return 0

        # Calculate the current average query cost
        before = workload_cost(
            bucket, workload, cost
        ) / len(workload)

        best_gain = 0
        best_candidate = None
        best_splits = 0

        levels = min(lookahead, max_depth - depth)

        # Evaluate candidate partitions
        for level in range(1, levels + 1):

            candidate = Bucket(
                bucket.low,
                bucket.high,
                bucket.events
            )

            count, split_cost = temporary_split(
                candidate, level, min_events
            )

            if count == 0:
                continue

            after = workload_cost(
                candidate, workload, cost
            ) / len(workload)

            # Include the amortized restructuring cost
            gain = before - after - split_cost / 1000

            if gain > best_gain:

                best_gain = gain
                best_candidate = candidate
                best_splits = count

        # Reject the partition if no improvement exists
        if best_candidate is None:
            return 0

        # Apply the best candidate partition
        bucket.left = best_candidate.left
        bucket.right = best_candidate.right
        bucket.events = []

        splits = best_splits

    # Continue evaluating the children
    left_splits = lookahead_split(
        bucket.left, workload, cost,
        max_depth, min_events,
        lookahead, depth + 1
    )

    right_splits = lookahead_split(
        bucket.right, workload, cost,
        max_depth, min_events,
        lookahead, depth + 1
    )

    return splits + left_splits + right_splits
