# Supplementary studies

The different comparisons answer different questions. The [supplement](resources/CKKS_Supplement.pdf) and [paper guide](../README.md#paper-and-supplement-guide) locate the corresponding numbers.

| Directory | Design | Relationship to the main comparison |
| --- | --- | --- |
| [Shared switching](shared_ks_ablation/) | 20 blocks, two schedules, classical kernel | A subset of the 103 primary configurations |
| [Right alignment](right_alignment/) | Five paired blocks per configuration | Independent study of client and server entry formats |
| [Park25](park25_feasibility/) | One five-way block per workload, 16 workloads | Feasibility and memory measurements only |
| [Resources](resources/) | Key material, ciphertext payload and peak memory | Accounting for each measured series |

The implementation directories contain target-specific sources. The common headers and the Makefile at the repository root are required for a build.
