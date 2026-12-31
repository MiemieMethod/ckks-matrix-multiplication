# Implementations and notation

The code implements the following methods locally on a common arithmetic backend. The timings come from the included workers. They do not measure the performance of software distributed by the cited authors.

| Record ID | Label | Implementation and reference |
| --- | --- | --- |
| `U` | Ours | Two-level block encoding, adaptive layouts and early accumulation across groups. The main comparison uses Strassen–Winograd with leaf width 16. |
| `X` | LHJ26 | Full-width cyclic diagonal product following Lee, Hanrot and Jeon, [One Algebra to Multiply Them All](https://eprint.iacr.org/2026/3066). |
| `Y` | SinC | Subring method of Cheon, Kang and Lee, [Fast Batch Matrix Multiplication in Ciphertexts](https://eprint.iacr.org/2025/1957). Both output transpositions are included. |
| `X-RC` and `Y-RC` | L-RC and S-RC | Local variants for real products. Two real rows occupy the real and imaginary channels. Two column blocks are processed. These are controls on X and Y, not extra literature baselines. |
| `GL26` | GL26 | Native ring-trace route for real matrices of order 256, with two switches. See Gentry and Lee, [Fully Homomorphic Encryption for Matrix Arithmetic](https://eprint.iacr.org/2025/1935). The recorded real order-256, four-pair check compares the coefficient path. |
| `GL26-Std` | GL26-Std | Adaptation on the shared backend using standard keys for the other workloads. Table 1 groups both GL routes under GL26. |
| `1`, `2`, `LHJ-chain` | Chain controls | Two packs of eight, one pack of sixteen, and a full-width local composition of three LHJ26 products, respectively. Each includes intermediate conversion. |
| `Park25` | Park25 | Separate coefficient-packing study following Park, [Ciphertext-Ciphertext Matrix Multiplication](https://doi.org/10.1007/978-3-031-91101-9_6). See the [scope note](../supplementary/park25_feasibility/). |

## Source map

| Location | Role |
| --- | --- |
| [Core](../src/core/) | Main CLI, geometry, encrypted products, baseline kernels, preordered layouts and verification |
| [Common implementation](../src/core/impl/) | Encoding and decoding, Std and Prod paths, key operations, recursive multiplication, counters and test fixtures |
| [Native GL26](../src/gl/) | Native comparison and accompanying proposed-method rows at real order 256 |
| [Chains](../src/chain/) and [full-width control](../src/lhj/) | Balanced products, edge conversion, scale checks and layer-specific measurements |
| [Shared switching](../supplementary/shared_ks_ablation/src/) | Classical-kernel early and late accumulation experiment |
| [Entry alignment](../supplementary/right_alignment/src/) | Changes for the two ways to supply the right operand |
| [Coefficient packing](../supplementary/park25_feasibility/src/) | Additional single-block comparison |
| [Monitored headers](../src/variants/monitored/) | Variants of the shared headers required by the measured chain, native and stage workers |
| [Compiler inputs](../scripts/sources.json) | Relative include path to tracked file mapping. Identical files occur once. |

The units in these subdirectories compile through the top-level Makefile. It assembles the exact relative layout expected by quoted includes. A method-specific subdirectory can therefore contain a small set of files that differ from the common implementation.

## Workload IDs and controls

The capacity used for classification is `C = N/(2d)`. The outer width is `m`. Within each dot product, `k` slots cooperate and `K` groups remain. The [parameter file](../data/primary/parameters_by_cell.csv) gives each pack separately, including its load and capacity.

| ID | Domain | Ring dimension | Matrix order | Number of pairs |
| --- | --- | ---: | ---: | --- |
| `c1` through `c64` | Complex | 8,192 | 64 | 1, 2, 4, 8, 12, 16, 32, 48, 64 |
| `b3` | Complex | 8,192 | 128 | 4 |
| `z8`, `z64` | Complex | 32,768 | 256 | 8, 64 |
| `gpt12` | Real | 16,384 | 64 | 12 |
| `r4`, `r8`, `r16` | Real | 8,192 | 128 | 4, 8, 16 |
| `gl1`, `gl4`, `gl16` | Real | 8,192 | 256 | 1, 4, 16 |
| `stage8` | Complex | 8,192 | 64 | 8, classical kernel only |
| `chain16` | Complex | 16,384 | 64 | 16 balanced four-factor products |

The C64/48 schedules `A`, `B` and `C` use the same outer width of 32. A packs 16 + 16 + 16. B packs 32 + 16 and changes the second layout to match the remaining load. C also packs 32 + 16 and leaves half of its second pack unused. The main U path has width 64. The `U1` control at R256/1 uses one real channel.

At C64/4 and R128/4, `fixed` selects a layout-specific evaluation-key bank. At C64/8, `pair` and `joint` compare two packs against one with layout-specific banks. The identical-width check pairs `U` with `joint` at this point. [Matched path checks](../supplementary/resources/matched_paths.csv) also include the three full-width comparisons with X.

The allocation script checks the operation-count model at fixed outer width. The measured choice among different widths also depends on kernel shape, key traffic and the machine.
