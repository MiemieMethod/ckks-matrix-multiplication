# Numerical checks

[Accuracy by configuration](accuracy.csv) covers all 103 primary cells. The worst block and the worst output index are retained with the maximum absolute error, maximum per-request RMS and output-weighted pooled RMS. [The record guide](../../docs/records.md) defines the distributions and the two thresholds.

## Scale diagnostic

The [four diagnostic events](diagnostic.csv) compare two inputs at two scales for GL26-Std on 64 complex products of order 256. Both measurements at 40 bits exceeded the prespecified threshold. Both at 44 bits passed. Each input keeps the same evaluation keys and modulus chain across the two scales. The first event in each [process pair](diagnostic/records/) occupies the warm-up position. Both events count as diagnostics and neither enters the timing rankings.

## Exact and conditional checks

- [C2](C2.csv) lists 18 exact ideal-slot fixtures. They check 624 components, with tail groups, zero padding, more cooperating slots than inner terms, and paired real rows. No homomorphic timing is involved.
- [check_math.py](../../scripts/check_math.py) compares the fixed-width allocation rule with a dynamic program for 44,800 combinations. The [summary](summary.json) is distributed, and the full row set is written to `build/replay/math/theorem4.csv` during replay.
- [GL basis checks](GL_bases.csv) verify forward and inverse representation identities in the short-axis implementation.
- [Chain conditions](chain_conditions.csv) and [bounds](chain_bounds.csv) separate the scale and coefficient assumptions from [observed stage errors](chain_checks.csv). The [RMS reconciliation](chain_rms_comparison.csv) compares two traversal orders on the same 120 chain events, including warm-ups.

These are implementation and arithmetic checks. They provide no estimate of cryptographic hardness.
