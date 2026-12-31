# Table output

Each CSV follows the paper row order. The matching TeX fragment contains the data rows, including the minimum markers and unused-pack dashes. Fragments omit headers, surrounding environments and the bibliography.

| Table | Contents | Output |
| --- | --- | --- |
| 1 | 19 single-product workloads and median paired ratios | [CSV](table1.csv) · [TeX](table1.tex) |
| 5a | Complex products | [CSV](table5a.csv) · [TeX](table5a.tex) |
| 5b | Real products with dual-channel controls | [CSV](table5b.csv) · [TeX](table5b.tex) |
| 6 | Per-pack loads and component shares | [CSV](table6.csv) · [TeX](table6.tex) |
| 7 | Balanced chains and maximum error | [CSV](table7.csv) · [TeX](table7.tex) |

[Unrounded comparisons](paired_comparisons.csv) · [Coverage and interpretation](findings.json) · [Generator](../scripts/paper_tables.py)

Run `python3 -B scripts/rebuild.py` from the repository root to regenerate all five tables under `build/replay/tables/`. The script checks them against these files. For Table 6, a blank pack field indicates that the preceding packs suffice.
