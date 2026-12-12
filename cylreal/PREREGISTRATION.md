# Pre-registration: can the surviving ten-point sign patterns be realised? (cylreal)

MV2, Munim, Inc., mv2@munimtech.com. Frozen 2026-12-12, before any run of this code. Code Apache-2.0; text CC BY 4.0.
Written by AI agents working in MV2's name; no human expert has checked it. The code has been read but not run;
its unit tests run first.

## Why

Kitamura, Liu, Matic, Radoicic and Spomer (arXiv:2610.26940v3) proved that at most ten cylinders of arbitrary
radii can touch pairwise. Their Question 1.3 asks whether ten is possible. Nine exist (Georgiev, Gomez-Serrano,
Tao and Wagner, arXiv:2511.02864; certified by J. Black). `cylsigns/` adds the unused arbitrary-radius
constraint P3* to the paper's P1 and P2. On the Inspiron run (commit 07149c2), its log line reads
`p3star_n10 SAT`, so a ten-point pattern survives. The verdict is graded separately by cylsigns' own rule.
`NOTE-2026-12-12-saturation.md` shows that P2 + P3* already hold every sign consequence of Corollary 3.4(b).
So the next obstructions must come from realisability or magnitudes. This job climbs that ladder for the
surviving patterns.

## Inputs

- `--models`: `out/models.json` of a finished cylsigns run (patterns `p3star_n10`, `p3prime_n10`, `part1_n10`,
  `p3star_n9`; cylsigns gauge sigma_0j = +1).
- J. Black's 120-digit centre of the nine-cylinder configuration (gist cc3e646a448bcfff737a5f25acc20855), read
  in double precision.

## Method (per pattern; seed 20261212)

1. **chi rung.** Smooth hinge optimisation of 3n direction coordinates, then rounding to integers (scale 10^6)
   and an *exact* integer check of all C(n,3) determinant signs. Up to 10 tries per round.
2. **lines rung.** For those integer directions, an LP (HiGHS) for positions with
   sigma_ij (p_i - p_j).unit(u_i x u_j) >= 1, rounded to rationals (1e-6) and checked *exactly*. If the LP is
   infeasible, a joint smooth fit moves the directions too, then the LP runs again.
   The first success is saved as `certificate_<name>.json`.
3. **touching rung.** From each line realisation: radii by least squares, then scipy `least_squares` (trf) on
   the touching equations (p_i - p_j).unit(u_i x u_j) - sigma_ij (r_i + r_j) = 0, with sigma held fixed, r = exp(rho)
   and gauge rows. One seed per new realisation, until the budget runs out.
   - A **candidate** needs max |touch residual| / mean r < 1e-10, min sin(angle) > 1e-3, min |det| of unit
     directions > 1e-3, and r_min / r_max > 1e-3.

Budgets: nine-pattern control 3600 s / 400 seeds; `p3star_n10` 18000 s / 3000 seeds; `p3prime_n10` and
`part1_n10` 3600 s / 600 seeds each; `p3star_n9` 1800 s / 300 seeds. Stops early after 3 candidates. Pattern
outcomes: CHI_NOT_REALIZED (no exact chi realisation in 200 tries), LINES_NOT_REALIZED (no line realisation
before budget, or 300 LP failures with no success), TOUCHING_NOT_FOUND, CANDIDATE_FOUND.

## Gates (all must pass)

- G1: unit tests pass (`tests exit 0`).
- G2: the real nine-cylinder configuration has a relative touch residual < 1e-10 in this code's convention.
  Perturbed by 1e-3 in every coordinate, it converges back to a candidate in at least 4 of 5 trials.
- G3: the real nine's own sign pattern, solved from scratch through rungs 1-3 with no knowledge of the real
  configuration, yields at least one candidate within its budget.

## Verdicts (for `p3star_n10`)

- **TEN_CANDIDATE**: gates pass and a candidate is found. This is *not* a claim that ten touching cylinders
  exist. It is a numerical candidate. It then needs high-precision refinement (Gauss-Newton at 100+ digits on an
  overdetermined system of 45 equations in 43 unknowns), an exact or interval argument, an independent check, and
  a human read before any announcement.
- **TOUCHING_NOT_FOUND**: gates pass, chi and lines are realised exactly, and no candidate is found. Evidence
  only. The best residual and its quantiles are reported.
- **LINES_NOT_REALIZED** / **CHI_NOT_REALIZED**: gates pass and the rung is not reached. Search failure, not a
  proof. It points to where a non-realisability proof (for example a final polynomial) should be tried next.
- **UNVALIDATED**: a gate fails. No statement about ten.

The secondary patterns are reported with the same outcomes and do not change the verdict. A realised chi or line
certificate for `p3star_n10` is reported as exact.

## What would change the plan

Any change after a run gets a new version (`cylreal-v2`) and a note saying what changed and why.
