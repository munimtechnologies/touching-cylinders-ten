# Pre-registration: a numerical search for ten mutually touching cylinders

Frozen 2026-12-09, before any run of this code. MV2, Munim, Inc., mv2@munimtech.com.
Text CC BY 4.0, code Apache-2.0. The work is carried out with AI agents working in MV2's name.

## 1. The question and who set it up

Littlewood asked in 1968 whether seven infinite circular cylinders of equal radius can
touch pairwise. Bozóki, Lee and Rónyai (2015) showed that seven can. Kitamura, Liu, Matić,
Radoičić and Spomer ([arXiv:2610.26940](https://arxiv.org/abs/2610.26940), v3 of
2026-11-15) proved that seven is the maximum for equal radii and that at most ten cylinders
of arbitrary radii can touch pairwise. Georgiev, Gómez-Serrano, Tao and Wagner
([arXiv:2511.02864](https://arxiv.org/abs/2511.02864), Problem 6.54) found nine with
unequal radii numerically. So the maximum for arbitrary radii is 9 or 10, and Kitamura et
al. ask (Question 1.3): **is there a configuration of ten infinite circular cylinders that
touch pairwise?** Their paper reports no search for ten. Pikhitsa and Pikhitsa
([arXiv:1705.04019](https://arxiv.org/abs/1705.04019)) gave heuristic counting arguments.

Counting constants: a cylinder has 5 parameters and similarities remove 7, so n cylinders
have 5n - 7 unknowns against n(n-1)/2 touching equations. Nine: 38 unknowns, 36 equations.
Ten: 43 unknowns, 45 equations. Ten is overdetermined by two, so a solution would have to
be special. Equal radii at eight cylinders (26 unknowns, 28 equations) is overdetermined
by the same two and is proved impossible, which makes it a natural negative control.

## 2. What this step is, and is not

A direct numerical search with controls. It can find a candidate ten. It cannot prove that
ten is impossible; if nothing is found, the result is numerical evidence only.

## 3. Method (frozen in `cylsearch.py`)

- A cylinder is a point p, a direction u and a radius r = exp(s). The residual of a pair is
  dist(axis_i, axis_j) - (r_i + r_j). Kitamura et al. (Lemma 2.4) show that seven or more
  touching cylinders have pairwise non-parallel axes, for which this is the touching
  condition.
- Each start draws a random configuration from a fixed seed (case id x 10^7 + start
  number) and runs SciPy `least_squares` (method trf, bounds |p| <= 100, 0.01 <= r <= 100),
  then a polish with a 3-point Jacobian if the residual is below 1e-5.
- A configuration is **non-degenerate** if the smallest sine between two axes is at least
  1e-3, r_max / r_min <= 1e3, every axis passes within 1e3 median radii of the centroid,
  and no bound is active.
- A **solution** is a non-degenerate configuration whose largest pair residual is below
  1e-10.
- Four cases, in this order, with planned starts and wall-clock budgets:
  `n7_equal` (positive control; 2,000 starts, 10 min), `n9_free` (positive control; 6,000,
  25 min), `n8_equal` (negative control; 20,000, 40 min), `n10_free` (the test; 60,000,
  120 min). A case that reaches its budget stops and reports how many starts it finished.

## 4. Verdict rule (frozen in `cylsearch.verdict`)

Gates: at least one solution in `n7_equal` and in `n9_free`; no solution in `n8_equal`;
at least 200 / 500 / 2,000 / 10,000 starts finished in the four cases.

- **CANDIDATE_FOUND**: at least one solution in `n10_free` and none in `n8_equal`. This is
  NOT a claim that ten exist. It triggers section 5.
- **CANDIDATE_UNTRUSTED**: a solution in `n10_free` but also one in `n8_equal` (where none
  can exist), so the solver's tolerance is suspect.
- **NONE_FOUND**: no solution in `n10_free` and every gate passes. Reported with the
  number of starts, the smallest non-degenerate residual, and the same numbers for the
  eight-equal control, as numerical evidence that the maximum is nine.
- **SEARCH_UNVALIDATED**: no solution in `n10_free` and a gate fails. No statement about
  ten is made; the search is fixed and re-registered.

Data completeness is part of the gates: a case that ran too few starts cannot give
NONE_FOUND.

## 5. If a candidate appears

A double-precision residual of 1e-10 in an overdetermined system is not a proof. Before
any public claim: re-solve in 50-digit arithmetic, check the sign pattern against the
four classes that survive at ten points in Kitamura et al.'s verifier, and look for an
exact (algebraic or interval) certificate. A claim that ten cylinders exist goes to
Sheehan with the full evidence and an independent check first.

## 6. Declared before running

- The code has only been read, not run; the sealed job runs the unit tests first.
- Budgets were chosen from rough timing guesses, so some cases may stop early.
- A random-start search samples basins unevenly; NONE_FOUND says nothing about
  configurations the starts cannot reach, such as ones near the degenerate limits excluded
  in section 3.

## 7. Prior-work check (2026-12-09)

arXiv listing and full text of 2610.26940v3; web search for ten mutually touching
cylinders with arbitrary radii. Found: the papers above; Dillon, Koizumi and Luo
([arXiv:2510.03924](https://arxiv.org/abs/2510.03924)) and Höfer
([arXiv:2606.22605](https://arxiv.org/abs/2606.22605)) on equal radii; and a public
report (2026-11-23, an issue on the AlphaEvolve problems repository) that the nine-cylinder
configuration has an exact existence proof, noting that the ten-cylinder system is
overdetermined (45 equations, 43 unknowns). We found no published construction of ten, no
proof that ten is impossible, and no published numerical search for ten with controls.
One arXiv API query for "touching cylinders" got no answer (a timeout, then HTTP 429) and
will be repeated before any result is published.

## 8. Next steps already planned

Whatever the verdict: take the four ten-point sign classes from the authors' verifier
(github.com/maticivan/cyl7), record which nine-point classes real nine-cylinder families
realise, and test whether any ten-point class restricts only to realised nine-point
classes. That is the route to a proof either way.

## 9. Run history

- **v1 (2026-12-09, Blade):** SEARCH_UNVALIDATED. Killed at its 300-minute limit after 1, 1
  and 33 starts in the first three cases; `n10_free` never ran. Cause: BLAS thread
  oversubscription in the worker pool (about 160 times slower than single-process). See
  `GRADING-2026-12-09-cyl10-search-v1.md`.
- **v2 (filed 2026-12-09):** thread limits set to 1 before NumPy is imported, pool chunksize
  1, progress lines. No change to the method, constants, cases, start counts, budgets or
  verdict rule above.
