# HOR compatibility

Compared with upstream `HOR.V3.3` and `HORT.R`, trash-py:

- Counts mismatches only for matched pairs, including the last pair at a diagonal boundary.
- Calculates `SNV_per_kbp` using the mean length of blocks A and B.
- Counts region B from its first repeat.
- Writes the HOR table even when only one HOR passes the filters.

Rerun `trash-py hor` on the repeats table to update older results. Saved
sweeps lack the individual mismatch counts needed to correct their totals.
