# Quantifying Uncertainty through Adaptive Spatial Hashing

Overview

QUASH (Quantifying Uncertainty through Adaptive Spatial Hashing) is a research project exploring how genomic observations with uncertain coordinates can be indexed and queried efficiently.

Traditional genomic indexing methods generally organize data according to reference coordinates. However, structural variants and other genomic events may have uncertain breakpoint locations due to limitations in sequencing coverage, read alignment, and breakpoint resolution.

QUASH investigates whether incorporating positional uncertainty and observed query workloads into the indexing process can improve probabilistic retrieval efficiency.

The proposed approach combines:

Dynamic spatial partitioning to organize genomic observations at variable resolutions.

Uncertainty-aware pruning to eliminate regions that cannot satisfy a probabilistic query.

Query-driven adaptation to refine partitions based on expected computational savings.

Exact probability evaluation to preserve query correctness under the specified uncertainty model.

The long-term objective is to develop and evaluate a general-purpose probabilistic spatial indexing algorithm.

Motivation

Existing BAM indexing schemes enable efficient retrieval of aligned reads by genomic coordinate. QUASH addresses a different problem: retrieving inferred genomic events according to the probability that their true positions fall within a queried interval.

For example, two breakpoints may have identical estimated coordinates but substantially different positional uncertainties. A conventional coordinate lookup treats their reported positions identically, whereas a probabilistic query can distinguish their likelihood of occurring within a specified region.

QUASH explores how these uncertainty distributions can inform both query execution and index organization.

