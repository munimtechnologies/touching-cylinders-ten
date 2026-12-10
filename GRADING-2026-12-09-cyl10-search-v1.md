# Grade of cyl10-search-v1 (2026-12-09)

Frozen rule: PREREGISTRATION.md section 4. Job: `cyl10-search-v1`, Blade, 4 CPUs, 2 GB, started
2026-12-09 12:13Z, killed by its own 300-minute limit at 17:33Z. Unit tests: 11 of 11 passed (51 s).

## Verdict: SEARCH_UNVALIDATED

The verdict function never ran (the job was killed before the fourth case), so this is the rule
applied by hand: the start-count gates failed. Starts finished: `n7_equal` 1 of 2,000 (gate 200),
`n9_free` 1 of 6,000 (gate 500), `n8_equal` 33 of 20,000 (gate 2,000); `n10_free` never started.
No solution was found in any case, so nothing can be said about seven, nine or ten. The negative
control's 33 starts had non-degenerate residuals between 0.50 and 1.16, which says nothing yet.

## Why it was so slow

Single-process unit tests solved 42 small starts in 51 s. In the 4-worker pool one start took about
195 s, roughly 160 times slower. The container has 4 CPUs but NumPy's BLAS sees the host's 16 cores,
so four processes each spawned many threads for tiny matrix calls: classic thread oversubscription.
The code set no thread limits.

## Fix (v2, filed 2026-12-09, code change only)

- `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `NUMEXPR_NUM_THREADS` are set to 1
  before NumPy is imported, in `cylsearch.py` itself.
- Pool `chunksize` 4 -> 1 so the wall-clock budget is checked after every start.
- A per-case progress line every 500 starts.

Nothing else changed: the method, constants, cases, start counts, budgets and verdict rule are the
same as in PREREGISTRATION.md.
