import random
from quash import GenomicEvent

"Goal: Generate larger datasets to evaluate the performance of QUASH"

# Goal: Generate synthetic genomic datasets to evaluate the performance and scalability of different splitting strategies.

# The function generates genomic events with randomly assigned positions and uncertainty values within specified ranges.

# How it works:
# - Generate a unique event ID for each genomic event.
# - Assign each event to chromosome 7.
# - Randomly generate a mean position (mu) between 40000 and 50000.
# - Randomly generate a standard deviation (sigma) between 100 and 500.
# - Store each event as a GenomicEvent object.
# - Return a list of the generated genomic events.

# Advantages:
# - Allows testing with different dataset sizes.
# - Uses a fixed random seed to ensure reproducibility.
# - Provides the same data for comparing splitting strategies.

# Limitations:
# - Uses synthetic data instead of real biological data.

# Parameters:
# n: Number of genomic events to generate.
# low, high: Range of possible genomic mean positions.
# min_sigma, max_sigma: Range of positional uncertainty.
# seed: Random seed used to reproduce the same dataset.
# Returns a list of GenomicEvent objects.

def generate_events(n, low=40000, high=50000,
                    min_sigma=100, max_sigma=500, seed=42):

    #Set a seed so we can reproduce the same dataset
    rng = random.Random(seed)

    events = []

    #Generate n genomic events with different estimated
    #breakpoint locations and levels of uncertainty
    for i in range(n):

        event_id = "SV" + str(i + 1)

        #Randomly select the estimated breakpoint location
        mu = rng.uniform(low, high)

        #Assign a random level of uncertainty to the event
        sigma = rng.uniform(min_sigma, max_sigma)

        #Use the GenomicEvent class from our base code
        event = GenomicEvent(event_id, "chr7", mu, sigma)

        events.append(event)

    return events

# Generate datasets of 100, 1000, and 10000 events to evaluate
# how query performance changes as the dataset size increases.
if __name__ == "__main__":

    # Dataset sizes for performance comparison
    sizes = [100, 1000, 10000]

    # Generate datasets of different sizes
    for n in sizes:

        events = generate_events(n)

        print("Total genomic events:", len(events))

        # Display the first five events
        for event in events[:5]:
            print(event)

        print()