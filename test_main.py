# -*- coding: utf-8 -*-
"""
Created on Sat Nov 21 20:47:46 2026

@author: vaidy
"""

from quash import (
                GenomicEvent,
                Bucket,
                query_bucket,
                Cost, 
                IntervalQuery,
                evaluate_split,
                should_split_bucket)

def main():
    
    print("Starting QUASH...")
    
    #Synthetic genomic breakpoints
    
    events = [
        GenomicEvent("SV1", "chr7", 42000, 100),
        GenomicEvent("SV2", "chr7", 43000, 200),
        GenomicEvent("SV3", "chr7", 44000, 150),
        GenomicEvent("SV4", "chr7", 47000, 100),
        GenomicEvent("SV5", "chr7", 48000, 200),
        GenomicEvent("SV6", "chr7", 49000, 500)
    ]
    
    #Initialize spatial director
    root = Bucket(40000, 50000, events)
    
    #Example probabilistic genomic query
    a = 42800
    b = 43200
    tau = 0.10
    
    #Execute query: pre-partition
    results_before, stats_before = query_bucket(
                            root, a, b, tau)
    
    print("\n --- PRE-SPLIT QUERY ---")
    
    for event, probability in results_before:
        print(event.event_id, probability)
        
    print("Nodes visited:", stats_before.nodes_visited)
    print("Probability evaluations:",
          stats_before.probability_evaluations)
    
    #Generate workload
    workload = [
        IntervalQuery(42800, 43200, 0.10),
        IntervalQuery(42900, 43100, 0.20),
        IntervalQuery(47000, 47500, 0.10)
    ]
    
    #Cost model
    cost = Cost(alpha=1, beta=5)
    
    #Benefit estimation
    benefit = evaluate_split(root, workload, cost)
    
    print("\n--- SPLIT EVALUATION ---")
    print("Predicted benefit:", benefit)
    
    #Actual partition based on benefit
    if should_split_bucket(root, workload, cost):
        root.split()
        print("Split performed")
        
    else:
        print("Split rejected")
        
    #Repeat query
    results_after, stats_after = query_bucket(root, a, b, tau)
    
    print("\n--- QUERY AFTER SPLITTING ---")
    
    for event, probability in results_after:
        print(event.event_id, probability)
        
    print("Nodes visited:", stats_after.nodes_visited)
    print("Probability evaluations:",
          stats_after.probability_evaluations)
    
    #Cost comparison
    before = cost.evaluate(stats_before)
    
    after = cost.evaluate(stats_after)
    
    print("\n--- PERFORMANCE COMPARISON ---")
    print("Cost before:", before)
    print("Cost after:", after)
    print("Cost reduction:", before - after)
    
    #Check for information loss post-partitioning
    assert {
        e.event_id: p for e, p in results_before
    } == {
        e.event_id: p for e, p in results_after
    }

    print("\nQuery consistency check passed")
    
if __name__ == "__main__":
    main()