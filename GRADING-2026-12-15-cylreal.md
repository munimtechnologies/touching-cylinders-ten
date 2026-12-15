# Grading 2026-12-15: cylreal (Inspiron run of 2026-12-12)

Graded by MV2 (Munim, Inc.) with AI agents, strictly by `cylreal/PREREGISTRATION.md` (frozen 2026-12-12). No human
expert has checked this. Raw outputs, unchanged, are in `results/cylreal-inspiron/` (copied from the Inspiron on
2026-12-14; 18 files, sizes matched, sha256 of `out/results.json` =
`083116eb9b9ce2f644ddd6a520c407abfbb04d6af154ee51c4d7b083088626ca`). Code commit `40f5a0c`; the input
`models.json` has sha256 `bcbe9b12...72e0` (the cylsigns models).

## Verdict: UNVALIDATED

| gate | rule | result |
|---|---|---|
| G1 | unit tests pass | **pass** (8 tests, `tests exit 0`) |
| G2 | the real nine has residual < 1e-10 and returns to a candidate after a 1e-3 perturbation in at least 4 of 5 trials | **pass** (5 of 5; residuals 6e-16 to 1.3e-15) |
| G3 | the real nine's own sign pattern, solved from scratch, gives at least one candidate within 3,600 s | **fail** (8 seeds, 0 candidates; best relative residual 4.1e-6, and that configuration is degenerate: smallest radius ratio 3.1e-4, smallest direction determinant 5.7e-6) |

The program computed this verdict itself; we checked it against the frozen rules and agree. By those rules a
failed gate means **no statement about ten**, and we make none.

## What ran (facts, not claims about ten)

| pattern | role | exact χ realised / tries | line LPs feasible | seeds | candidates | best relative residual |
|---|---|---|---|---|---|---|
| nine_real_pattern | control G3 | 8 / 8 | 8 | 8 | 0 | 4.06e-6 |
| p3star_n10 | test | 44 / 46 | 44 | 44 | 0 | 6.14e-5 |
| p3prime_n10 | secondary | 10 / 11 | 10 | 10 | 0 | 9.18e-4 |
| part1_n10 | secondary | 11 / 12 | 11 | 11 | 0 | 3.30e-5 |
| p3star_n9 | report only | 6 / 6 | 6 | 6 | 0 | 2.24e-5 |

Every "best" ten-point configuration is degenerate (for `p3star_n10`: smallest sine between axes 2.3e-5, smallest
direction determinant 1.7e-13, radius ratio 3.5e-6, and the direction signs χ were not kept). The solver lowers
the residual by collapsing the geometry, not by approaching a real configuration.

One exact by-product, as the pre-registration allows ("a realised chi or line certificate for `p3star_n10` is
reported as exact"): `out/certificate_p3star_n10.json` holds ten lines with integer directions and rational
positions whose direction-triple signs equal χ and whose pair signs equal σ of the ten-point model. So that sign
pattern is not excluded at the level of line arrangements; if it cannot be realised by touching cylinders, the
obstruction is in the touching equations themselves. The certificate was checked only by the program's own exact
arithmetic.

## Why the control failed

Each from-scratch seed on nine cylinders took about 460 s on the Inspiron, so the control had 8 attempts. Finding
nine touching cylinders from scratch was itself a research result (Georgiev, Gómez-Serrano, Tao, Wagner,
arXiv:2511.02864); a plain least-squares search with fixed signs does not reproduce it in an hour. The gate
measured exactly what it should: this search has no power to find ten, so its "not found" means nothing.

## What follows

- `cylclass/` (pre-registered 2026-12-14) uses the same touching search for its G3 and will probably fail that
  gate for the same reason. It runs as registered anyway, because its exact parts do not depend on the search:
  the list of the four admissible ten-point sign classes from the authors' verifier, re-checked independently.
- The next study should not search from scratch. Two routes: continuation from the known nine (add a tenth
  cylinder and deform), or exact obstructions per class (for fixed directions and signs the touching equations
  are linear in positions and radii).

## Lesson

Before making "reproduce X from scratch" a gate, check what X cost its discoverers. A gate nobody could pass with
our budget tells us nothing new; a gate matched to the method (here: continuation from a known solution) would.
