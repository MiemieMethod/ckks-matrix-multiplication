# How to read the measurements

## From a paper row to the underlying events

For eight complex products of order 64, open [Table 1](../tables/table1.csv) and follow these steps.

1. In [per_trial.csv](../data/primary/per_trial.csv), select `point=c8` and `method_id=U`. There are 20 rows, one for each zero-based block. The server median in milliseconds is divided by 1,000 and rounded to three decimal places for the paper.
2. The `raw_path` value locates the timed event with a one-based line number, for example a `#L14` suffix means line 14. The preceding line is its warm-up. Both include timing components, layout counters, data and ciphertext digests, seeds and error checks.
3. Look up `order` in the [process index](../data/primary/index.jsonl) for the pair's first line, recorded binary hash and SHA-256 of both original worker lines including their line endings. The same zero-based order indexes `jobs` in the [plan](../data/primary/plan.json).
4. To check the 3.931 paired ratio, join U and X within `c8` on the same block. Divide X server time by U server time for each block. Take the median of the 20 ratios. [Paired trials](../data/primary/paired_trials.csv) contain these calculations. [Paired statistics](../data/primary/paired_statistics.csv) identify the denominator as `reference` and the numerator as `comparator`.

The named job is the primary identifier. A worker's internal `method` may describe a lower-level kernel. The analysis uses `method_id` from the plan, keeping key-bank variants and schedules distinct. The suffix `_ms` denotes milliseconds, `_s` seconds, `_bytes` bytes and `_mib` mebibytes. Preserve large integers and digest strings when importing CSV files. The fields `k` and `K` are different.

## What is frozen

| Series | Scope | Blocks | Timed | Warm-ups |
| --- | --- | ---: | ---: | ---: |
| C3 | 103 configurations including 19 single-product workloads, controls and one chain workload | 20 | 2,060 | 2,060 |
| C1 | Two workloads, three methods, two entry formats | 5 | 60 | 60 |
| ParkA, ParkB, ParkC | 16 distinct workloads with five methods each | 1 per workload | 80 | 80 |

C3 includes the 40 timed jobs in the switching ablation. Counting them twice would overstate coverage. Each Park group contains different workloads. Their block IDs 20, 21 and 22 record input seeds and do not extend the primary sequence. The two scale-diagnostic processes produce four events altogether. Neither row in either process is used for timing summaries.

Each `records/block-*.jsonl` concatenates the original pairs of worker lines in execution order without reformatting JSON numbers. The public plan retains the exact ordered jobs and time limits. It omits private environment paths and unrelated inventories. The project manifest covers these released files. The original plan and executable digests in each index provide provenance for the original execution. They do not identify the sanitized plan or predict hashes from a different build.

## Pairing and statistics

- Workload order varies by block. Method order rotates within each workload. The test input seed in zero-based block `j` is `202612190101 + j`. Warm-ups subtract 1,000 for single products and add 1,000,000 for chains. Both calls use the process's evaluation keys. The [diagnostic](../data/accuracy/diagnostic.csv) has its own two seeds.
- Timing starts after setup. Server time covers evaluation through the last rescale. Client time covers preparation, encryption, decryption, decoding and recovery. The local total is the **per-request sum** before aggregation. Key generation, input sampling, checking, hashing, serialization, transport and multipack slice copies are outside these intervals.
- With 20 observations, quartiles are the medians of the lower ten and upper ten. With five observations the second and fourth ordered values are used. IQR is their difference. SD is the sample standard deviation. Single observations have no spread estimate.
- Table 6 shows each component's median divided by the server median. Component medians need not sum to the median of the total. A dash in the TeX rows and an empty pack field in the CSV mean that a further pack is unnecessary.
- The first five C3 blocks are a subset of the twenty. [Sensitivity calculations](../supplementary/resources/sensitivity.csv) compare overlapping samples and report four consecutive windows separately. The primary estimate uses all blocks, including slow calls.

## Numerical checks

Single-product real entries are uniform on `[-1/√d, 1/√d]`. The two independent components of a complex entry are uniform on `[-1/√(2d), 1/√(2d)]`. Chain components are uniform integers from −1448 to 1448 multiplied by `2^-14`. The implementation compares the requested entries against compensated long-double dot products.

| Case | Input scale | Main prime bit lengths | Maximum absolute error threshold |
| --- | --- | --- | --- |
| Single products other than complex order 256 | `2^40` | 60, 40, 40 | `10^-6` |
| Complex order 256 in C3 | `2^44` | 60, 40, 40 | `10^-6` |
| Balanced four-factor chain | `2^56` | 60, 60, 60, 60 | `2^-13` |

The auxiliary prime is 60 bits. [Parameters by cell](../data/primary/parameters_by_cell.csv) record the ordered primes, scales, layout and sample event. The two failed 40-bit diagnostics on GL26-Std motivated a common 44-bit scale for all methods on **both** complex order-256 workloads. The acceptance threshold stayed fixed.

The input level counts the main primes in the recorded chain. The column `output_level_origin` identifies which workers logged their final level. For single-product workers that omit the field, the analysis subtracts one level for the final rescale. Chain workers report their final level directly. The physical ring rank can exceed the small-ring parameter `N` in the comparison methods.

For measured RMS values `e_j` over `n_j` entries, pooled RMS is `sqrt(sum(n_j * e_j²) / sum(n_j))`. The script reads the decimal values from the original JSONL and uses 80-digit arithmetic before rounding once to binary64. The [chain audit](../data/accuracy/chain_rms_comparison.csv) compares dense and slot traversal orders. Maximum errors agree exactly. One of 120 RMS comparisons, a warm-up, differs by one binary64 spacing and meets the relative tolerance of `10^-13`. This comparison is separate from the absolute output thresholds.

## Execution context

The reference host was an Intel Xeon w9-3495X workstation with 56 physical cores, 112 logical processors and approximately 1 TiB RAM. Windows 11 Pro for Workstations used its High Performance plan. The WSL2 guest reported 503 GiB RAM and 128 GiB swap. The original workers ran serially on guest CPU 2 with monitoring on guest CPU 10. Guest affinity does not guarantee a fixed physical host core or clock. Host load was shared. The reported times describe this setup.
