# Grading of cyl10-search-v2 (2026-12-11)

Graded by the rule frozen in PREREGISTRATION.md section 4 (made by AI agents working in MV2's name; no human expert has checked it).

Verdict: **SEARCH_UNVALIDATED**. No statement about ten cylinders is made.

| case | role | starts finished (required) | solutions | smallest residual |
|---|---|---|---|---|
| n7_equal | positive control | 1,222 (200) | 3 | 8.9e-16 |
| n9_free | positive control | 2,495 (500) | 1 | 2.2e-15 |
| n8_equal | negative control | 6,088 (2,000) | 0 | 0.061 |
| n10_free | test | 8,874 (10,000) | 0 | 2.97e-4 |

The only failed gate is the data-completeness gate for n10_free: its 7,200 s case limit ended it 1,126 starts
short of the 10,000 required. Both positive controls found solutions and the negative control found none, so the
solver behaves as intended; the ten-cylinder case simply ran too few starts to count. Raw files: results.json and
summary_*.json from the sealed job (run 2026-12-10, Blade, 12,135 s).

The decisive test of ten is the pre-registered sign-constraint job cyl10-signs-v1 (see cylsigns/), still waiting to run.
