# Quantifying Uncertainty through Adaptive Spatial Hashing

CHEM 274B - Fall 2026\
David Jumper, Marie Grace Deli, Adam Todd, Vaidya Govindarajan


## QUASH Overview

QUASH (Quantifying Uncertainty through Adaptive Spatial Hashing) is a research project exploring how genomic observations with uncertain coordinates can be indexed and queried efficiently.

Traditional genomic indexing methods generally organize data according to reference coordinates. However, structural variants and other genomic events may have uncertain breakpoint locations due to limitations in sequencing coverage, read alignment, and breakpoint resolution. 

For example, two breakpoints may have identical estimated coordinates but substantially different positional uncertainties. A conventional coordinate lookup treats their reported positions the same, whereas a probabilistic query can distinguish their likelihood of occurring within a specified region.

QUASH investigates whether incorporating positional uncertainty and observed query workloads into the indexing process can improve probabilistic retrieval efficiency.

The proposed approach combines:

- Dynamic spatial partitioning to organize genomic observations at variable resolutions.

- Uncertainty-aware pruning to eliminate regions that cannot satisfy a probabilistic query.

- Query-driven adaptation to refine partitions based on expected computational savings.

- Exact probability evaluation to preserve query correctness under the specified uncertainty model.


## Installation and Setup

Clone the repository and create the Conda environment:

```bash
git clone https://github.com/vaidyagovindarajan-dev/CHEM-274B-Micropresentation.git
cd CHEM-274B-Micropresentation
conda env create -f environment.yml
conda activate quash
```

## Running the Notebook

Start JupyterLab or classic Notebook:

```bash
jupyter lab
```

Or run `jupyter notebook`. Open `notebooks/QUASH_Demonstration.ipynb` and choose **Run → Run All Cells**. Run the cells in order.

## How It Works

Breakpoint positions are estimates, not exact coordinates. Two events at the same estimated position can have different uncertainty, so QUASH models each position as a normal distribution with mean `mu` and standard deviation `sigma`. A query asks whether the probability of an event falling in interval `[a, b]` is at least `tau`.

QUASH uses a hierarchical binary partition of coordinate space, not a conventional hash table. Buckets split at their midpoint. Each bucket summarizes its events with the minimum and maximum `mu`, maximum `sigma`, and event count. These summaries give an upper bound on the probability that an event in the bucket overlaps a query. If the bound is below `tau`, QUASH skips the bucket. Otherwise, it searches its children or calculates exact probabilities for events in a leaf. This can avoid checking every event, though some queries still need to check many of them.

The project compares three ways to split buckets:

- **Original QUASH** tests one midpoint split of the root bucket against a query workload.
- **Recursive QUASH** applies that split test to eligible leaves, up to a depth limit.
- **Lookahead QUASH** tests candidate partitions up to two levels ahead before choosing a split, then continues recursively.

All three use midpoint splits. They differ in how far ahead they evaluate and where they decide to split.

## Results

The demonstration notebook compares all three methods with brute force on synthetic datasets of 100, 1,000, 5,000, and 10,000 events. It reports mean query time, nodes visited, probability evaluations, and weighted cost (computational-work estimate, not time). It checks that each method returns the same results.

Adaptive indexing reduced computational cost on some synthetic workloads, but Recursive and Lookahead QUASH did not always beat Original QUASH. In the separate real-data experiment, fixed-width bins performed better than Lookahead QUASH under the tested conditions. Fewer calculations do not necessarily mean a matching reduction in runtime.

## Advantages and Limitations

QUASH accounts for breakpoint uncertainty and can use probability bounds to skip calculations for individual events. Comparing three split strategies helps show when adaptive partitions may be useful.

Results depend on the events, query intervals, probability thresholds, and the workload used to build the index. Recursive and lookahead splitting take more work to build, and adaptive methods are not always faster. The notebook uses synthetic data that may not match real genomic data. The real-data script treats VCF `STDEV_POS` values as `sigma`, but does not check whether they are calibrated uncertainty estimates.

## Potential Applications

If this approach proves useful, it could help make searches across large genomic datasets more efficient. For example, researchers could use it to find structural variants that overlap a particular gene or genomic region, compare events across samples, or search for potentially related variants even when their exact breakpoint locations are uncertain. The same general idea could also apply to other fields that work with location-based data like astronomy or geospatial analysis.

## Time and Space Complexity

Building the initial bucket summary takes **O(n)** time because it scans all `n` events. A query takes about **O(V + E)** work, where `V` is the number of buckets visited and `E` is the number of events checked with exact probability calculations. If the bounds cannot prune much, a query might have to check most or all events.

Recursive and lookahead methods take longer to build because they evaluate possible splits using the query workload. Lookahead also builds temporary candidate partitions while comparing options. How much extra build time they need depends on the data and the splits considered.

The index stores the events and a summary for each bucket. Recursive and lookahead methods also use temporary candidate buckets while choosing splits, so they need extra memory during construction. More buckets add storage, but may reduce work for later queries when pruning is effective.

## Project Structure

- `quash.py` — event model, probability calculations, bucket summaries, pruning, and query traversal.
- `recursive_splitting.py` — recursive bucket splitting.
- `lookahead_splitting.py` — lookahead candidate evaluation and splitting.
- `generate_data.py` — synthetic event generation.
- `benchmark.py` — script-based synthetic benchmark.
- `run_real.py` — real-data comparison with fixed-width bins.
- `test_main.py`, `test_recursive_splitting.py` — query consistency checks.
- `notebooks/QUASH_Demonstration.ipynb` — project walkthrough and benchmarks.
- `hg002_chr20.vcf` — VCF input for the real-data experiment.

## Team Contribution Statement

- David: Organized group communication, researched the problem and reviewed project goals, developed the Python demonstration notebook by integrating teammates' scripts and adding benchmark visualizations, and added instructions and discussion points to the README
- Grace: Developed and implemented the recursive and lookahead splitting algorithms as extensions of the original QUASH base code. Generated synthetic genomic datasets, developed benchmarks to compare the three splitting strategies, and evaluated their performance based on query execution time, nodes visited, probability evaluations, and weighted computational cost. Also implemented tests to verify query consistency and investigated how splitting depth affects computational efficiency.
- Adam: I worked on the final two slides of the presentation and provided the information for them. I wrote a code to test real data (HG002) through QUASH, and for slide 11, some data (from the same database)  was run though my computer using Sniffles2software.
- Vaidya: Developed initial concept and background for the project fundamentals and goals. Developed the basecode that was ultimately integrated into the final notebook. 
