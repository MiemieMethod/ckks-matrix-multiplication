# Primary series

One row of [per_trial.csv](per_trial.csv) represents a timed request. It is linked to the verbatim worker output in [records](records/) through `raw_path`. For each pair, [index.jsonl](index.jsonl) gives the starting line, digest, order and recorded process status. The preceding warm-up for a timed row is excluded from all performance estimates.

The [plan](plan.json) has 20 blocks with 103 jobs each. The [summary](summary.csv) includes the full set of single-product methods, controls, classical switching schedules and three chain layouts. See [methods](../../docs/methods.md) for the mapping from worker identifiers to paper labels.

| File | Contents |
| --- | --- |
| [Statistics](statistics.csv) | Median, quartiles, IQR, mean, sample SD and extrema for each metric |
| [Paired trials](paired_trials.csv) | Individual block ratios, signed time differences and links to both inputs |
| [Paired statistics](paired_statistics.csv) | Distributions of ratios, differences and saved percentages |
| [Parameters](parameters_by_cell.csv) | Ordered prime values, layouts, scales, operation counts and example records |
| [Components](components.csv) | Server breakdowns and residuals calculated before rounding |
| [Chain stages](chain_stages.csv) | Multiplication, product switching, conversion and edge switching |

The first job in a block depends on the frozen permutation. Order in the CSV is execution order. Use the job ID and block for joins. Normalized trials are convenient for inspection. The analysis reads the indexed JSONL records directly.
