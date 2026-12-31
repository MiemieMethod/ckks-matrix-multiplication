# Park25 feasibility at N = 8192

**One matched block per workload.** Sixteen workloads each have five methods, one warm-up and one timed request per method. All 80 timed calls completed. This series is separate from the 20-block primary rankings. There is no Park25 measurement at `N = 32768` or `N = 16384`. No time or memory result is extrapolated to those dimensions.

The [implementation](src/) uses diagonal coefficient blocks following [Park](https://doi.org/10.1007/978-3-031-91101-9_6). The width is `d` for real inputs and `2d` for complex inputs represented by real blocks. The complex check covers both redundant output views. The representation and the ciphertext counts differ across methods.

[Comparison](comparison.csv) lists server seconds, monitored peak memory, key storage, the maximum observed Park25 error, process time caps and a link to each timed event. The cap covers setup and both calls. The maximum observed process peak was approximately 24.2 GiB. A single block cannot estimate timing variability.

| Set | Block ID | Workloads | Records |
| --- | ---: | ---: | --- |
| [ParkA](data/ParkA/) | 20 | 4 | [Timed rows](data/ParkA/per_trial.csv) |
| [ParkB](data/ParkB/) | 21 | 7 | [Timed rows](data/ParkB/per_trial.csv) |
| [ParkC](data/ParkC/) | 22 | 5 | [Timed rows](data/ParkC/per_trial.csv) |

Every set includes its plan, process index and original paired JSONL output. The different sets contain disjoint workloads. The four familiar methods here use fresh inputs for this study. Compare within each row.
