# How memory layout decides search cost

## Question
For the same lower_bound answer, how much do layout, prefetching and page size change the cost, and can the cost be predicted from hardware latency alone?

## Method
- Layouts: std::lower_bound, branchless binary search (with and without prefetch), Eytzinger (with and without prefetch, and on huge pages), static 16-key B-tree with AVX2.
- 33 sizes from 2^10 to 2^26 int32 keys (4 KB to 256 MB), in half powers of two.
- 15 repetitions, random method order, same queries for every method, 100,000 timed queries after a warm-up set.
- Latency mode (next query depends on last answer) and throughput mode (independent).
- Each method checked against std::lower_bound on 300,000 queries per size before timing.
- Median with 95% bootstrap interval (2,000 resamples). Speed-ups are paired by repetition.
- Model: sum, over tree depth, of the measured random-load latency for the working set at that depth. No fitted parameters. It ignores compute, branch mispredictions, TLB differences between layouts and overlapping loads.

## Results
| Latency, ns per search | 4 KB | 4 MB | 256 MB |
|---|---|---|---|
| std::lower_bound | 47.7 | 255.0 | 1214.2 |
| Eytzinger + prefetch | 26.6 | 113.5 | 410.0 |
| static B-tree | 17.2 | 86.8 | 388.7 |

- **The model is only rough.** Mean absolute relative error was 50% (branchless) and 37% (Eytzinger) over all sizes, mostly from underprediction in cache. For arrays of 16 MB and up it was 33% and 19%.
- **Exact powers of two behave differently.** For large arrays, sorted-array search was about 1.5 times slower than at neighbouring sizes. Cache set conflicts are a likely cause, not tested with hardware counters.
- **Eytzinger throughput in small arrays zigzags** with size. Branch prediction of the loop exit is a likely cause, also untested.
- **Prefetch matters for Eytzinger** at large sizes. Without it, Eytzinger was slower than std::lower_bound in latency mode.
- **Huge pages** gave Eytzinger + prefetch a 1.11 times latency gain at 256 MB (95% CI 1.10-1.16).

## Limits
One virtual machine (Intel Xeon 2.30 GHz, KVM), one compiler (g++ -O3 -march=native), uniform random queries, 32-bit keys. No hardware counters. The reported cache sizes of a VM may not reflect the real share. Huge pages were requested with madvise, and their actual use was not verified.

## Prior work
These layouts are well known. See Khuong and Morin, "Array Layouts for Comparison-Based Searching" (arXiv:1509.05053). This is a measurement study, not a new algorithm.

## Run
    g++ -std=gnu++20 -O3 -march=native src/bench.cpp -o bench
    g++ -std=gnu++20 -O2 src/report.cpp -o report
    mkdir -p results && rm -f results/*.csv
    ./bench 20 40 && ./bench 41 52      # about 5 minutes, about 2 GB RAM
    ./report                            # writes results/figure.svg

The benchmark, statistics and chart are C++. The PNG was converted from the SVG with cairosvg.

## Part 2: intervention tests (results/hypotheses.txt was written first)
| Hypothesis | Result (power-of-two ratio or speed-up, 95% CI) | Verdict |
|---|---|---|
| H1: Eytzinger zigzag comes from the loop exit | small arrays: loop 0.54 (0.53-0.58), fixed depth 0.59 (0.56-0.60) | **Rejected** |
| H2: sorted-search penalty comes from power-of-two probe positions | large arrays: probe at 1/2: 1.81 (1.78-1.86), at 7/16: 0.89 (0.88-0.92) | Supported |
| H3: batching 16 B-tree searches gives at least 2x at 256 MB | 2.83x (2.75-2.99); 0.83x at 4 KB | Supported |

H2 is consistent with cache set conflicts but does not prove them: no miss counters were available, and the 7/16 probe also changes the number of steps. It was slower in small arrays. The cause of the Eytzinger zigzag is unknown.

A batch of 32 reached 3.75x at 256 MB.

Absolute times at large sizes varied between runs: probe-at-1/2 search at 256 MB took about 1,200 ns in part 1 and 2,160 ns in part 2. Compare methods within a run, not across runs.

    g++ -std=gnu++20 -O3 -march=native src/hard.cpp -o hard
    rm -f results/hard.csv && ./hard 20 52
    sed -n '/^int main/q;p' src/report.cpp > src/plot.hpp
    g++ -std=gnu++20 -O2 src/report_hard.cpp -o report_hard && ./report_hard

## Part 3: six-panel figure (results/six.svg)
- 5 independent processes, 33 sizes, 7 repetitions each. Lines are the median of run medians; bands are the min-max of runs.
- Power-of-two penalty, arrays 16 MB and up: probe at 1/2: 1.77 (1.59-1.84); 15/32: 1.02; 7/16: 1.00; 3/8: 1.00.
- H4 supported: a trace-driven LRU model (L1 48 KiB, L2 2 MiB) gave extra L2 misses per search at exact powers of two for the 1/2 probe (5.8 with random pages, 10.5 contiguous) and about none for 7/16.
- The model leaves out L3, TLB and hardware prefetchers, so it shows that conflicts occur in this cache design, not how much of the measured time they cause.
- Run-to-run spread was large above about 2 MB (up to 98% of the median). Treat absolute times there as indicative.
- Batch of 64 at 256 MB: 4.33x (3.69-4.90). No gain at 16 KB.

    g++ -std=gnu++20 -O3 -march=native src/hard2.cpp -o hard2 && g++ -std=gnu++20 -O3 src/cachesim.cpp -o cachesim
    rm -f results/rep.csv results/sim.csv && ./cachesim && for r in 0 1 2 3 4; do ./hard2 20 52 $r; done
    g++ -std=gnu++20 -O2 src/report6.cpp -o report6 && ./report6
