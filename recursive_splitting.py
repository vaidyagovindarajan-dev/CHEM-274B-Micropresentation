from quash import should_split_bucket

"Goal: Extend the spatial directory to support recursive adaptive splitting"

# The algorithm evaluates the immediate benefit of splitting
# a bucket before deciding whether to continue partitioning.
#
# How it works:
# - Calculate the expected net gain of splitting a bucket.
# - Accept the split if the net gain is positive.
# - Recursively evaluate the left and right child buckets.
# - Stop if the maximum depth is reached, the bucket contains
#   too few events, or the split is not beneficial.
#
# Advantages:
# - Reduces unnecessary probability evaluations.
# - Avoids splitting buckets without immediate benefits.
#
# Limitations:
# - Only considers immediate improvements.
# - May become trapped in a local optimum and miss




def recursive_split(bucket, workload, cost,
                    max_depth=5, min_events=2, depth=0):

    #We need a stopping condition to prevent the tree from splitting indefinitely
    if depth >= max_depth:
        return 0

    splits = 0

    #Check if the current bucket is a leaf or has already been split
    if bucket.is_leaf():

        #If there are too few events in the bucket, further splitting
        #may not be necessary
        if bucket.summary.count < min_events:
            return 0

        #Use the cost model from quash.py to determine whether
        #splitting the current bucket would be beneficial
        if not should_split_bucket(bucket, workload, cost):
            return 0

        #If splitting is beneficial, divide the bucket into two children
        if not bucket.split():
            return 0

        splits = 1

    #Now we need to evaluate the left and right children of the bucket
    #Increase the depth by 1 each time we move down the tree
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
