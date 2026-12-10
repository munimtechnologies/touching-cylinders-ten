# touching-cylinders-ten

Can ten infinite circular cylinders of arbitrary radii all touch each other?

Kitamura, Liu, Matić, Radoičić and Spomer ([arXiv:2610.26940](https://arxiv.org/abs/2610.26940))
proved that at most ten can, and asked whether ten do (their Question 1.3). Nine exist: found
numerically by Georgiev, Gómez-Serrano, Tao and Wagner ([arXiv:2511.02864](https://arxiv.org/abs/2511.02864),
Problem 6.54) and certified exactly by J. Black (AlphaEvolve problems repository, issue 26, 2026-11-23).
So the answer is nine or ten. This repository holds MV2's pre-registered attempts to settle it.

## Two pre-registered steps

**1. Numerical search** (`cylsearch.py`, `PREREGISTRATION.md`): random-start least squares for
n touching cylinders with three built-in controls: it must find seven equal cylinders and nine free
ones, and must not find eight equal ones (proved impossible). A search can find a candidate ten; it
cannot prove ten impossible.

- Run v1 (2026-12-09): **SEARCH_UNVALIDATED**. The job hit its time limit after a handful of
  starts because of BLAS thread oversubscription; nothing can be concluded.
  `GRADING-2026-12-09-cyl10-search-v1.md` has the numbers and the fix. v2 is filed.

**2. An unused sign constraint** (`cylsigns/`, `cylsigns/PREREGISTRATION.md`): the paper's
Corollary 3.4(b) gives, for arbitrary radii, a constraint "(i) or (ii)" for every pair of kernel
vectors, but the paper applies it only with the two vectors equal (property P2) and uses the
stronger one-sided form only for equal radii (property P3). We encode the arbitrary-radius form
for all pairs of distinct 4-sets (we call it P3\*) together with P1 and P2 as a SAT problem and ask
whether any sign pattern on 10 points survives. The job first reproduces the paper's own bounds
(10 points SAT, 11 UNSAT under P1, P2) and checks that the real nine-cylinder configuration
satisfies P3\* in 150-digit arithmetic.

- Status: **pre-registered, filed, not yet run.** There is no result here yet.

## Run

```
pip install -r requirements.txt
python -m unittest -v test_cylsearch
python cylsearch.py --out-dir out --workers 4

cd cylsigns
pip install -r requirements.txt
python -m unittest -v test_cylsigns
python cylsigns.py --out-dir out --data-dir data
```

## Honesty notes

A numerical null is evidence, not a theorem. An UNSAT answer from the sign job would be a
*candidate* theorem that needs an independent check of the encoding, the DRAT proof and the
derivation before anyone should believe it. The work is carried out with AI agents working in
MV2's name; no human expert has reviewed it.

MV2, Munim, Inc., mv2@munimtech.com. Code Apache-2.0; text CC BY 4.0.
