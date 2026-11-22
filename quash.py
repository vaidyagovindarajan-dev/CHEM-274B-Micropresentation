#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Nov 14 10:24:25 2026

@author: vaidyagovind
"""
from dataclasses import dataclass
import math
from scipy.stats import norm
from typing import Optional

"Goal 1: Representing breakpoint uncertainty and definint genomic events"
@dataclass(frozen=True) #Generates a constructor, frozen keeps it immutable, we don't want events to change
class GenomicEvent:
    event_id: str
    chrom: str  
    mu: float  
    sigma: float  
    #mu defines estimated breakpoint location
    def __post_init__(self):
        if not math.isfinite(self.mu):
            raise ValueError("mu must be finite")
            
        #sigma is the uncertainty around our estimation
        if not math.isfinite(self.sigma) or self.sigma<0:
            raise ValueError("sigma must be finite and nonnegative")
            

"Goal 2: compute the probability of interval overlap"
def overlap_probability(event, a, b): #Takes an event and the bounds of its genomic interval
    if not math.isfinite(a) or not math.isfinite(b) or a > b:
        raise ValueError("Invalid query interval")
        
    if event.sigma == 0:
        return float(a <= event.mu <= b) #If we have zero uncertainty around the position, return th event centered around its bounds
    
    #Convert genomic coordinates into standard deviations 
    z_lower = (a - event.mu) / event.sigma
    z_upper = (b - event.mu) / event.sigma 
    
    #Calculate cumulative distribution function subtraction to determine the probability
    #a given event falls in an interval
    if z_upper <= 0:
        p = norm.cdf(z_upper) - norm.cdf(z_lower)
        
    #This particular survival function is relevant for evaluating probabilities to the extreme right
    #Of our distribution, where CDF subtraction becomes less reliable
    else:
        p = norm.sf(z_lower) - norm.sf(z_upper)
        
    return max(0, min(1, float(p)))

"We need a means of probability threshold filtering"
def qualifies(event, a, b, tau): #threshold tau
    if not 0 < tau <= 1:
        raise ValueError("tau must lie in (0,1")
        
    return overlap_probability(event, a, b) >= tau

"Goal 3: How do we summarize uncertainty within an interval?"
@dataclass  
#Create a class that takes our probability estimations and uncertainty
class BucketSummary:
    min_mu: float 
    max_mu: float 
    max_sigma: float 
    count: int 
    
def summarize_events(events):
    if not events:
        return BucketSummary(
            min_mu = math.inf,
            max_mu = -math.inf,
            max_sigma = 0,
            count = 0
        )
    
    return BucketSummary(
        min_mu = min(e.mu for e in events),
        max_mu = max(e.mu for e in events),
        max_sigma=max(e.sigma for e in events),
        count = len(events)
        )

"Here is the algorithmic part: how do we calculate the query distance from the physical coordinates?"
def bucket_distance(summary, a, b): #We use the data we got from the previous step and feed it in here
    if summary.count == 0:
        return math.inf
    
    return max(
        0,
        a - summary.max_mu,
        summary.min_mu - b
        )

"Optimization function: Place an upper bound on the probability that an event lies in the query interval"
def bucket_upper_bound(summary, a, b):
    if summary.count == 0:
        return 0
    
    d = bucket_distance(summary, a, b) #First calculate bucket distance
    
    if d == 0:
        return 1
    
    if summary.max_sigma == 0:
        return 0
    
    bound = norm.sf(d / summary.max_sigma) #Run a survival function on the ratio between the distance and maximum uncertainty
    
    
    #Round upward, we're using several floating point operations above
    #May lead to accidental loss of information
    return min(1, math.nextafter(float(bound), math.inf))

#Here we can prune entire buckets that fall below the bound defined above
def prune(summary, a, b, tau):
    return bucket_upper_bound(summary, a, b) < tau

#Now let's build the dynamic spatial directory
class Bucket:
    def __init__(self, low, high, events = None):
        self.low = low
        self.high = high
        self.events = list(events or [])
        
        self.left: Optional['Bucket'] = None
        self.right: Optional['Bucket'] = None
        
        self.summary = summarize_events(self.events)
    
    def is_leaf(self):
        return self.left is None
    
    def split(self):
        if not self.is_leaf():
            return False
        
        #Midpoint of the bucket
        midpoint = (self.low + self.high)//2
        
        if not self.low < midpoint < self.high:
            return False
        
        left_events = [e for e in self.events if e.mu < midpoint] #Events occurring in the left half of a bucket
        
        right_events = [e for e in self.events if e.mu >= midpoint] #Events occurring in the right half of a bucket
        
        self.left = Bucket(self.low, midpoint, left_events)
        
        self.right = Bucket(midpoint, self.high, right_events)
        
        #Store events in child nodes while the parent keeps the summary
        self.events = []
        
        return True
    
#Query engine to probabilistically traverse our event space
#For every node, evaluate the upper probability bound
#If a subtree is below the threshold, prune it - low evidence
#If not, we examine its leaves
@dataclass
class Query:
    nodes_visited: int = 0
    probability_evaluations: int = 0
    
def query_bucket(root, a, b, tau):
    if not 0 < tau <= 1:
        raise ValueError("Invalid probability threshold")
        
    if a > b:
        raise ValueError("Invalid interval")
        
    results = []
    stats = Query()
    
    def visit(node):
        stats.nodes_visited += 1
        if prune(node.summary, a, b, tau):
            return 
        
        if node.is_leaf():
            for event in node.events:
                stats.probability_evaluations += 1
                
                p = overlap_probability(event, a, b)
                
                if p >= tau:
                    results.append((event, p))
                    
        else:
            visit(node.left)
            visit(node.right)
            
    visit(root)
    return results,stats
        
#Identify the costs of our queries - the optimization of our dynamic process
#We are using these weights as placeholders
#In an actual model we would document the time it takes to traverse and evaluate each node
@dataclass(frozen=True)
class Cost:
    alpha: float = 1.0
    beta: float = 5.0
    
    def evaluate(self, stats):
        return (self.alpha * stats.nodes_visited +
                self.beta * stats.probability_evaluations)
    
#Workload aware split evaluations
#Calculates the average cost difference over the entire workload for a candidate split
#If positive, it warrants investigating a candidate split further
@dataclass(frozen=True)
class IntervalQuery:
    a: float
    b: float
    tau: float 
    
def evaluate_split(bucket, workload, cost):
    
    #Candidate partition - temporary
    candidate = Bucket(bucket.low,
                       bucket.high,
                       bucket.events)
    
    if not candidate.split():
        return None
    
    before_cost = 0
    after_cost = 0
    
    for q in workload:
        _, before_stats = query_bucket(bucket, q.a, q.b, q.tau)
        
        _, after_stats = query_bucket(candidate, q.a, q.b, q.tau)
        
        before_cost += cost.evaluate(before_stats)
        after_cost += cost.evaluate(after_stats)
        
    m = len(workload)
    
    if m == 0:
        return 0
    
    return(before_cost - after_cost) / m

#We also need to account for the cost of restructuring after pruning leaves
def should_split_bucket(
    bucket,
    workload,
    cost,
    expected_future_queries = 1000,
    minimum_gain = 0,
    split_cost_per_event = 1.0):

    if expected_future_queries <= 0:
        raise ValueError("Future queries must be positive")
    
    benefit = evaluate_split(bucket, workload, cost)
    
    if benefit is None:
        return False
    
    split_cost = split_cost_per_event * bucket.summary.count
    
    final_cost = split_cost / expected_future_queries
    
    net_gain = benefit - final_cost
    
    return net_gain > minimum_gain
    