#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Nov 14 10:24:25 2026

@author: vaidyagovind
"""
from dataclasses import dataclass
import math
from scipy.stats import norm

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
            max_mu = math.inf,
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
        summary.min_u - b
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
    return min(1, math.nextafter(float(bound)), math.inf)
    
    