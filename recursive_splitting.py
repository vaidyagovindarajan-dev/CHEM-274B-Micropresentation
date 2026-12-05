from quash import should_split_bucket

# Extend the original QUASH implementation using recursive splitting

def recursive_split(bucket, workload, cost,
                    max_depth=5, min_events=2, depth=0):

    #prevent the tree from splitting indefinitely
    if depth >= max_depth:
        return 0

    splits = 0

    if bucket.is_leaf():

         # Avoid splitting buckets with too few events
        if bucket.summary.count < min_events:
            return 0
        # Check if splitting reduces the expected cost
        if not should_split_bucket(bucket, workload, cost):
            return 0

        if not bucket.split():
            return 0

        splits = 1

    # Recursively evaluate both children
    left_splits = recursive_split(
        bucket.left, workload, cost,
        max_depth, min_events, depth + 1
    )

    right_splits = recursive_split(
        bucket.right, workload, cost,
        max_depth, min_events, depth + 1
    )

    #Calculate the total number of splits performed throughout the tree
    return splits + left_splits + right_splits
