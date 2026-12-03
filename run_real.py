#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 17:19:08 2026

@author: adamtodd
"""

import random, sys, time
from quash import GenomicEvent, Bucket, Cost, IntervalQuery, query_bucket, overlap_probability
from lookahead_splitting import lookahead_split

LENGTH = 64_444_167  # chr20, GRCh38

events = []
for line in open(sys.argv[1]):
    if line.startswith("#"):
        continue
    c = line.split("\t")
    info = dict(x.split("=", 1) for x in c[7].split(";") if "=" in x)
    if c[0] == "chr20":
        events.append(GenomicEvent(c[2], c[0], float(c[1]), float(info["STDEV_POS"])))

def run(roots_for, load):
    nodes = evals = total = 0
    results = []
    start = time.perf_counter()
    for q in load:
        found = {}
        for root in roots_for(q):
            hits, s = query_bucket(root, q.a, q.b, q.tau)
            found.update({e.event_id: p for e, p in hits})
            nodes += s.nodes_visited
            evals += s.probability_evaluations
            total += Cost().evaluate(s)
        results.append(found)
    return nodes, evals, total, results, time.perf_counter() - start

# fixed-width bins: look up only the bins within reach of the query
def fixed(k):
    w = LENGTH / k
    groups = [[] for _ in range(k)]
    for e in events:
        groups[int(e.mu // w)].append(e)
    bins = [Bucket(i * w, (i + 1) * w, g) for i, g in enumerate(groups)]
    reach = 6 * max(e.sigma for e in events)
    return lambda q: bins[max(int((q.a - reach) // w), 0):min(int((q.b + reach) // w), k - 1) + 1]

# 10 kb windows placed near randomly chosen calls
def queries(n, seed):
    rng = random.Random(seed)
    starts = [rng.choice(events).mu - rng.uniform(0, 10_000) for _ in range(n)]
    return [IntervalQuery(a, a + 10_000, 0.10) for a in starts]

opt, test = queries(100, 1), queries(500, 2)
truth = []
for q in test:
    hits = {}
    for e in events:
        p = overlap_probability(e, q.a, q.b)
        if p >= q.tau:
            hits[e.event_id] = p
    truth.append(hits)

start = time.perf_counter()
look = Bucket(0, LENGTH, events)
splits = lookahead_split(look, opt, Cost(), max_depth=14)
print(f"events={len(events)} lookahead splits={splits} build={time.perf_counter() - start:.1f}s")
print(f"brute force cost={5 * len(events) * len(test)}")

best = min((2**i for i in range(1, 17)), key=lambda k: run(fixed(k), opt)[2])
for name, index in [("lookahead", lambda q: [look]), (f"fixed k={best}", fixed(best))]:
    nodes, evals, cost, results, seconds = run(index, test)
    assert results == truth, name
    print(f"{name}: nodes={nodes} evals={evals} cost={cost:.0f} s/query={seconds / len(test):.5f}")
print("all results match brute force")