# cylclass: the four admissible ten-point sign classes, and whether any is realised (pre-registration)

Frozen 2026-12-14 by MV2 (Munim, Inc.), before any of this code has run. Text CC BY 4.0, code Apache-2.0.
Written with AI agents; no human expert has checked it.

## Why

Kitamura, Liu, Matić, Radoičić and Spomer ([arXiv:2610.26940v3](https://arxiv.org/abs/2610.26940)) prove that at
most ten infinite circular cylinders of arbitrary radii can touch pairwise and ask (Question 1.3) whether ten is
possible. Nine exist (Georgiev, Gómez-Serrano, Tao, Wagner, [arXiv:2511.02864](https://arxiv.org/abs/2511.02864);
exact certificate by J. Black). Their verifier ([github.com/maticivan/cyl7](https://github.com/maticivan/cyl7),
MIT) keeps, up to relabelling and reorientation, every pair-sign pattern σ for which some triple-sign pattern χ
satisfies (P1) and (P2): 2, 3, 5, 10, 20, 30, 25, 4, 0 classes on 3, ..., 11 points. So **any ten touching cylinders
carry one of exactly four σ-classes**. The paper does not list them. Our two earlier SAT studies (cylsigns,
cylcheck; both graded UNVALIDATED on 2026-12-14 because the 11-point control timed out) found ten-point models
under P1, P2 and P3*, but they searched (σ, χ) blindly, not class by class.

This study lists the four classes, checks them independently, and searches each for an actual configuration of ten
touching cylinders. It turns Question 1.3 into four explicit realisability questions.

## What runs (cylclass.py, seed 20261214)

1. **G0, the authors' verifier.** Download `verifier.cpp` at commit `cd038d12650a02e556ba20eac2e0bbbe2aa755c4`
   (sha256 recorded). Insert one line before the statement that prints `m points: k survive`, which prints every
   kept code when m is 9 or 10. Nothing else changes. Compile with `g++ -O2 -std=c++17`, run (limit 3600 s).
   Pass: the printed counts contain Part 1 = 2,3,5,10,20,30,25,4,0 (m = 3..11) followed by Part 2 =
   2,3,5,10,12,0 (m = 3..8), and exactly 25 codes on 9 points and 4 on 10 were dumped.
2. **Gdec, independent re-check.** Decode each code (σ_0j = +1; bit k = k-th pair (a,b), 1 ≤ a < b, in
   lexicographic order; set bit = −1). Our own CNF of (P1) and (P2) (Definition 4.1 of the paper, written
   independently of cyl7; glucose4 through python-sat) must find a χ for every one of the 29, and the χ must pass a
   direct evaluation of P1 and P2. The 25 must be pairwise inequivalent, and the 4 too (equivalence =
   isomorphism of the two-graphs of odd triples, which is exactly relabelling + reorientation).
3. **Gown, independent reproduction on small n.** Enumerate every σ with σ_0j = +1 on 5, 6 and 7 points, keep
   those our CNF finds admissible, and count classes. Pass: 5, 10, 20 admissible classes, and 7 and 16 classes of
   all σ on 5 and 6 points (the number of two-graphs, OEIS A002854). Limit 1800 s in total.
4. **Gx, cross-mapping.** Every n = 9 and n = 10 σ in our earlier models (cylsigns `models.json`, cylcheck
   `check_models.json`, cylsigns `nine_config.json`) and σ of J. Black's nine (as computed by
   `cylreal.pattern_from_config`) must fall in one of the 25 or 4 classes. At least three models must be mapped.
5. **G2, convention check.** Black's nine, relabelled and reoriented into the class representative of its own
   class, must touch with that representative's signs to a relative residual below 1e-10 (`cylreal.quality`).
6. **G3, from-scratch control.** The realisation search below, run on the nine's class for 2400 s, must find at
   least one candidate.
7. **The test.** The realisation search on each of the four ten-point classes, 5400 s each, stopping a class at
   three candidates.
8. **Secondary.** The search on each of the other 24 nine-point classes, 450 s each, stopping at one candidate.
   Reported only (how many distinct sign classes of nine touching cylinders we can find).

**Realisation search (per class σ).** Seeds cycle through strategies: *lines* (random integer directions, then
cylreal's exact LP for line positions with the class's signs, 40 tries; on success `cylreal.seed_from_lines`),
*random* (random unit directions, positions and radii), and for ten-point classes whose 9-point restriction is in
the nine's class, *nine+1* (Black's nine mapped into that restriction plus a random tenth cylinder). Each seed is
solved by `cylreal.touching_search` (scipy least_squares, signs fixed, r = exp ρ, gauge rows). A **candidate** is
`cylreal.is_candidate`: relative touch residual below 1e-10, min sin(angle), min |det| and r_min/r_max all above
1e-3. Reported per class: seeds by strategy, LP success rate, best residual and quantiles, counts below 1e-4,
1e-6, 1e-8, and every candidate and the best configuration as JSON.

Also reported (exact, from the class lists alone): which nine-point classes the ten restrictions of each
ten-point class fall into; which classes our earlier P3* models (cylsigns and cylcheck `p3star_n10`) fall into;
the class of Black's nine and of its negation.

## Gates (all must pass)
G1 the unit tests pass (`tests exit 0`); G0; Gdec (both parts); Gown; Gx; G2; G3.

## Verdicts (frozen in cylclass.py)
- **TEN_CANDIDATE**: gates pass and some ten-point class gives a candidate. A numerical candidate only: before any
  public claim it needs high-precision Newton (100+ digits) on the overdetermined system (45 equations, 43
  unknowns), an exact or interval argument, an independent check and a human review.
- **NO_TEN_FOUND**: gates pass and no class gives a candidate. Evidence only, never a proof that ten is
  impossible; it says which classes to attack with exact obstructions (final polynomials, the linear stress
  certificates of NOTE-2026-12-12-saturation.md's sequel).
- **UNVALIDATED**: a gate failed. The class lists may still be reported if G0 and Gdec passed, but nothing is said
  about ten.

## Declared before running
- The code has been read but not run; unit tests run first in the same job. Any change after a run becomes
  cylclass-v2 with a note of what changed and why.
- The search budget per ten-point class (1.5 h on a slow 2011 laptop CPU) is small; a NO_TEN_FOUND is weak
  evidence and is labelled so.
- The completeness of the four classes rests on the authors' verifier (G0); our own enumeration (Gown) checks
  the same pipeline only up to 7 points.
- Prior-work search 2026-12-14 (arXiv listing of 2610.26940, still v3 of 2026-11-15; web search for ten touching
  cylinders; the cyl7 repository, which prints counts only): the four classes are not listed anywhere we found.
