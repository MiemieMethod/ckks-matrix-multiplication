# Shared key switching with a classical multiplication kernel

This control fixes eight complex products of order 64 and `N = 8192`. The layout is `(m, k, K) = (16, 2, 2)`. Each schedule uses the same classical tiled product kernel. For each block, the analysis compares the encrypted inputs, evaluation-key digest and group-product digest before accepting the pair.

| Schedule | First-stage EvkMACs | Second-stage EvkMACs | Median server time |
| --- | ---: | ---: | ---: |
| Late, switch each group's contribution | 92 | 16 | 228.43 ms |
| Early, aggregate before switching | 46 | 16 | 160.54 ms |

The median of the 20 paired late/early server-time ratios is 1.372. The difference isolates the scheduling change for this classical-kernel case. Table 5a uses a recursive kernel and its 0.187 s result belongs to a different configuration.

The [40 timed rows](per_trial.csv) are the `stage8` subset of the primary records. The [comparison](comparison.csv) is recomputed by [supporting.py](../../scripts/supporting.py). [Implementation](src/) · [Original block records](../../data/primary/records/)
