from quash import (
    GenomicEvent,
    Bucket,
    query_bucket,
    Cost,
    IntervalQuery
)

from recursive_splitting import recursive_split


def main():

    # Synthetic genomic events
    events = [
        GenomicEvent("SV1", "chr7", 42000, 100),
        GenomicEvent("SV2", "chr7", 43000, 200),
        GenomicEvent("SV3", "chr7", 44000, 150),
        GenomicEvent("SV4", "chr7", 47000, 100),
        GenomicEvent("SV5", "chr7", 48000, 200),
        GenomicEvent("SV6", "chr7", 49000, 500)
    ]

    root = Bucket(40000, 50000, events)

    workload = [
        IntervalQuery(42800, 43200, 0.10),
        IntervalQuery(42900, 43100, 0.20),
        IntervalQuery(47000, 47500, 0.10)
    ]

    cost = Cost(alpha=1, beta=5)
######################################################################################
    #Store the results of each query before splitting
    workload_results_before = []

    for q in workload:
        results, stats = query_bucket(root, q.a, q.b, q.tau)
        workload_results_before.append(results)
#####################################################################################
    # Query before recursive splitting
    results_before, stats_before = query_bucket(
        root, 42800, 43200, 0.10
    )

    #Instead of splitting the root bucket only once, we want
    #to recursively evaluate and split its children based on
    #the expected computational benefit

    # Perform recursive splitting
    splits = recursive_split(root, workload, cost)
#############################################################################################
    #Now we need to check if recursive splitting affects
    #the results of any query in our workload
    for i, q in enumerate(workload):

        results, stats = query_bucket(root, q.a, q.b, q.tau)

        before = {
            e.event_id: p
            for e, p in workload_results_before[i]
        }

        after = {
            e.event_id: p
            for e, p in results
        }

    #Make sure no valid events were lost during partitioning
        assert before == after

        print("Query", i + 1, "passed")

    print("All workload queries passed")
###################################################################################################
    # Query after recursive splitting
    results_after, stats_after = query_bucket(
        root, 42800, 43200, 0.10
    )

    #Keep track of how many times the buckets were split
    print("Total splits:", splits)


    ####This section compares the performance before and after recursive splitting using three metrics:
    ###- Nodes visited: How many buckets the algorithm examines during a query.
    ###- Probability evaluations: How many individual genomic event probabilities are calculated.
    ###- Cost: The total weighted computational cost of performing the query.


    #Compare the computational cost before recursive splitting
    print("\n--- BEFORE SPLITTING ---")
    print("Nodes visited:", stats_before.nodes_visited)
    print("Probability evaluations:",
          stats_before.probability_evaluations)
    print("Cost:", cost.evaluate(stats_before))

    #Now evaluate the computational cost after recursive splitting
    print("\n--- AFTER SPLITTING ---")
    print("Nodes visited:", stats_after.nodes_visited)
    print("Probability evaluations:",
          stats_after.probability_evaluations)
    print("Cost:", cost.evaluate(stats_after))

    # Check that query results remain consistent
    assert {
        e.event_id: p for e, p in results_before
    } == {
        e.event_id: p for e, p in results_after
    }

    print("\nQuery consistency check passed")


if __name__ == "__main__":
    main()