# Right-input alignment

The C1 study compares client preordering with server-side alignment for complex order-64 batches of 8 and 64 pairs. The three methods are U, X (LHJ26) and Y (SinC). Each combination has five paired blocks, totaling 60 timed calls and 60 warm-ups.

Within a pair both routes have the same left ciphertext, evaluation keys, product ledger, output count and final scale. The right ciphertext changes. Both routes reserve the union of required keys. The study measures the cost for these entry formats and does not imply a conversion cost for arbitrary existing ciphertexts.

For eight pairs, the proposed method's key-switch count increases from 62 to 92 when alignment moves to the server. The [comparison](comparison.csv) reports the median server and local times for each entry and the median of the server-entry / client-entry ratios within methods. The `CMT` column counts ciphertext matrix transpositions. Their internal rotations are excluded from the separate rotation column.

[Source](src/) · [Plan](data/plan.json) · [Process index](data/index.jsonl) · [Worker output](data/records/) · [Timed trials](per_trial.csv) · [Distributions](statistics.csv) · [Paired estimates](paired_statistics.csv)
