# Resources and supplementary material

[Public supplement](CKKS_Supplement.pdf) · [Self-contained TeX](CKKS_Supplement.tex) · [Paper and supplement guide](../../README.md#paper-and-supplement-guide)

[Primary](C3.csv) · [Alignment](C1.csv) · [ParkA](ParkA.csv) · [ParkB](ParkB.csv) · [ParkC](ParkC.csv)

Each row reports the resident evaluation-key inventory, input and output ciphertext counts, estimated residue payload in bytes, the worker-reported peak in MiB and the separately monitored process peak in KiB. The payload omits serialization overhead. The evaluation keys are resident during timed requests. Peak memory includes process allocations beyond those keys.

The [matched-path comparisons](matched_paths.csv) test 120 timed pairs with identical arithmetic and different key inventories. [Sensitivity calculations](sensitivity.csv) use the first five and all 20 primary blocks and four ordered groups of five. These overlapping summaries are descriptive.

The [primary parameter table](../../data/primary/parameters_by_cell.csv) contains the exact primes. Each supplementary study also records them in its worker output.
