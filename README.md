# CKKS matrix multiplication for partially filled batches

Research code and measurements for **Two-Level Block Encoding to Accelerate CKKS Matrix Multiplication for Partially Filled Batches**.

When a request supplies fewer matrix pairs than a cyclic layout can hold, the implementation uses spare slots for terms of the same dot product. It combines groups on each output diagonal before key switching. The repository includes the C++17 evaluators, a frozen 20-block comparison, the original worker output, and the calculations behind the tables.

**[Main table](tables/table1.csv) · [Supplement](supplementary/resources/CKKS_Supplement.pdf) · [Build instructions](docs/build.md) · [Record format](docs/records.md) · [MIT license](LICENSE)**

## Reproduce the tables

From the repository root, use Python 3.11 or 3.12. The analysis needs only the standard library. It runs offline without a compiler or fresh timing measurements.

```sh
python3 -B scripts/rebuild.py
```

This verifies [SHA256SUMS](SHA256SUMS), checks the ordered warm-up and timed records, recalculates the tables and compares 47 outputs with their frozen copies. The full results, including unrounded statistics and the 44,800-case allocation check, go into `build/replay/`. On Windows, use `py -3.12 -B scripts/rebuild.py`. To check file integrity alone, run `python3 -B scripts/verify.py`.

### Build and test the C++ implementation

On Linux x86-64 with the [prerequisites](docs/build.md) installed and CPython 3.11 or 3.12, run the following commands.

```sh
python3 -m pip install --target .deps --only-binary=:all: --no-deps --require-hashes -r requirements-linux.txt
make smoke
make -j4 all
```

The smoke test runs 21 correctness cases on one allowed CPU and ends with `TOTAL_PASS 21`. The optional [measurement driver](scripts/run.py) previews the primary schedule by default. Starting a new run requires `--execute` and a fresh output name. A complete run takes hours and has substantial memory requirements.

## Primary results

The 19 single-product workloads comprise 12 complex and seven real cases. The primary controls are local implementations of LHJ26, SinC and GL26 on the same arithmetic backend. The real dual-channel variants are additional controls. The [implementation guide](docs/methods.md) identifies the sources, adaptations and method IDs.

| Example | Ours | LHJ26 | SinC | GL26-Std |
| --- | ---: | ---: | ---: | ---: |
| 8 complex pairs of order 64 | 0.187 s | 0.700 s | 1.191 s | 2.353 s |
| 12 real pairs of order 64 | 0.316 s | 1.438 s | 2.474 s | 5.394 s |

Times are single-threaded server medians over 20 paired blocks. For each ratio, divide a baseline time by our time **within each block**, then take the median. For the first row, this gives 3.931, 6.360 and 12.731. A ratio above one favors our method.

- Among the four main methods, our implementation had the lowest median server time and local total on all 16 partially filled workloads under the single-channel capacity `C = N/(2d)`.
- In 15 of these workloads the outer width was reduced. The 45 median paired server ratios range from 1.658 to 29.627. The remaining partial case, 48 of 64 complex pairs, used the full-width kernel shared with LHJ26. Its paired ratio of 0.9993 is close to parity.
- The 12-pair real workload models independent attention-head products with synthetic inputs. The chain comparison covers 16 balanced four-factor products of shape `(AB)(CD)`. These benchmarks measure local computation, excluding setup, transport and serialization.

The [primary records](data/primary/) include 103 method–workload configurations, each observed in 20 blocks. There are 2,060 timed requests and 2,060 warm-ups. All 691,404,800 designated timed outputs passed their numerical checks. The [accuracy data](data/accuracy/) retain separate scale diagnostics, including the two failed tests at 40 bits. No diagnostic enters the timing summaries.

## Paper and supplement guide

The [14-page public supplement](supplementary/resources/CKKS_Supplement.pdf) uses the numbering below. The earlier 16-page version included a separate historical comparison in S7. That section is omitted here. Its S8 and S9 now appear as S7 and S8.

| Supplement | Paper | What to check |
| --- | --- | --- |
| S1–S2, pp. 1–2 | Section 5 and Section 5.1 | [Protocol](docs/records.md), [layouts and primes](data/primary/parameters_by_cell.csv), [errors](data/accuracy/accuracy.csv) |
| S3, pp. 3–6 | Tables [1](tables/table1.csv), [5a](tables/table5a.csv) and [5b](tables/table5b.csv), Section 5.1 | [Time distributions](data/primary/statistics.csv) |
| S4, pp. 7–10 | Tables 1, 5a and 5b, Section 5.1 | [Paired estimates](data/primary/paired_statistics.csv), [key storage, payload and memory](supplementary/resources/) |
| S5, p. 11 | [Table 6](tables/table6.csv), Section 5.2 | Pack schedules, [classical switching control](supplementary/shared_ks_ablation/) and [right-input alignment](supplementary/right_alignment/) |
| S6, p. 12 | [Table 7](tables/table7.csv), Section 5.3 | [Chain stages](data/primary/chain_stages.csv) and [conditional error checks](data/accuracy/chain_checks.csv) |
| S7, p. 13 | Additional comparison outside the primary tables | [Park25 feasibility](supplementary/park25_feasibility/), one five-way block per workload at `N = 8192` |
| S8, p. 14 | Table 1 and Section 5.1 | [Paired ratios](tables/paired_comparisons.csv) and [sensitivity to the number of blocks](supplementary/resources/sensitivity.csv) |

The [supplementary controls](supplementary/) keep their own scopes. The classical switching comparison uses the `stage8` subset of the primary records. Alignment uses five separate blocks. The coefficient-packing comparison covers 16 workloads at one ring dimension and provides no repeatability estimate. [Additional tests](extras/) are independent of the primary table calculations.

## Scope and version

Use tag `v1.0` to identify this set of code and data. [Source files](src/) and [scripts](scripts/) reproduce the measured functionality. Timing is sensitive to hardware, affinity and host load. The ideal-slot and allocation checks verify the stated identities and fixed-width operation counts. They do not establish minimum latency across widths.

The deterministic test seeds and numerical parameters are for reproducible experiments only. The implementations have not been validated for protecting real data. Equal small-ring rank does not establish security equivalence.

The [MIT license](LICENSE) covers the original code, documentation and companion data in this repository. External libraries are installed separately and retain their own licenses. See [dependencies](docs/build.md#dependencies).
