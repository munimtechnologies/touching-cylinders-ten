# Pre-registration: an independent check of the P3* test for ten touching cylinders

Frozen 2026-12-12, before any run of this code. MV2, Munim, Inc., mv2@munimtech.com.
Text CC BY 4.0, code Apache-2.0. The work is carried out with AI agents working in MV2's name;
no human expert has checked it.

## 1. Why a second implementation

`../cylsigns/` (frozen 2026-12-09, job cyl10-signs) asks whether the sign system {P1, P2, P3\*}
of Kitamura, Liu, Matić, Radoičić and Spomer ([arXiv:2610.26940v3](https://arxiv.org/abs/2610.26940))
is satisfiable on ten points. If it is not, ten cylinders of arbitrary radii cannot touch pairwise
and the answer to their Question 1.3 is nine. A SAT answer of that weight needs a second encoding,
a second solver and a checked proof. This folder is that check, written without reading or
importing `cylsigns.py` beyond its pre-registration.

## 2. Correction to the 2026-12-09 derivation (the statement stands)

The 12-09 pre-registration justified Corollary 3.4(b) in one line ("if (i) and (ii) both failed
for g, every nonzero term would have sign −g"). That line is incomplete: (i) asks for **at least
two** i, so its failure still allows one term of sign g per row. Re-reading the paper's full
proof (HTML, 2026-12-12), the missing step is the paper's Lemma 3.3(c): with y_i = c_i u_j × u_i
(i ∈ supp(c) \ {j}) the y_i are nonzero, pairwise non-parallel (no three directions coplanar,
Lemma 2.2), at least three, and sum to zero (Σ c_i u_i = 0). Since
ρ_j(c,d) = |d_j| Σ ε_i ‖y_i‖, if at most one ε_i differs from −g, the strict triangle inequality
gives ρ_j(c,d) sign −g. So if (i) fails, every row sum ρ_j(c,d), j ∈ supp(d), has sign −g; if
(ii) also fails, every ρ_i(d,c) has sign −g, and Σ_j r_j (ρ_j(c,d) + ρ_j(d,c)) = 0 (Lemma 3.3(b))
is impossible with all r_j > 0. Nothing in this argument needs c = d, so **P3\* (c = k^I, d = k^J,
I ≠ J) is a theorem for every touching family of n ≥ 7 cylinders of arbitrary radii**, under the
paper's own Lemmas 2.2 and 2.4. The statement tested on 12-09 is therefore unchanged; only its
written justification was short. This check also tests it on real geometry (section 3a).

## 3. Method (frozen in `cylcheck.py`)

a. **Geometry gate.** Real touching families with arbitrary radii are built: for five cylinders,
   random axis directions and random σ give a linear system in positions and radii (10 equations,
   12 unknowns after fixing translations and shifts along the axes) whose null space is searched
   for all radii positive; for six (15 × 15, generically only the zero solution) the sixth
   direction is moved along a random great circle to a root of the determinant. Every family is
   re-verified from its coordinates (touching residual < 1e-8 relative, sign margins > 1e-3) and
   must satisfy P1, P2 and P3\*. The paper's kernel-vector formula, its sign rule (eq. 4) and the
   identity of Lemma 3.3(a) are checked numerically on every family. The six-cylinder families
   test pairs of 4-sets that share only two points, which five cylinders cannot. As a measure of
   strength, random sign patterns (χ from random directions, σ uniform) are counted that satisfy
   P1 and P2 but not P3\*.
b. **Nine.** The real nine-cylinder configuration (AlphaEvolve's c_9 as J. Black's 120-digit
   Krawczyk centre, gist cc3e646a448bcfff737a5f25acc20855) read in 110-digit arithmetic must touch
   to 1e-60, have sign margins above 1e-8, and satisfy P1, P2, P3\*.
c. **SAT.** P2 and P3\* are both written as Corollary 3.4(b) for c = k^I, d = k^J (I = J and
   I ≠ J). CNF: one parity variable per set of variables, one witness variable per pair that makes
   (i) or (ii) true; gauge σ_{i,n−1} = +1. CaDiCaL (built from its public source), time limits:
   `part1_n10` {P1,P2} 1,800 s (must be SAT), `p3star_n9` 1,800 s (must be SAT), `part1_n11`
   {P1,P2} 7,200 s (must be UNSAT), then the test `p3star_n10` 10,800 s. Every SAT model is
   re-checked by the plain-Python checker. If the test is UNSAT it is solved again with a DRAT
   proof, which drat-trim checks (time limit 10,800 s; proofs over 3 GB are not checked).

## 4. Verdict rule (frozen in `cylcheck.verdict`)

Gates: at least 200 five-cylinder and 20 six-cylinder families, none violating P1, P2 or P3\*;
kernel and identity residuals below 1e-9 and no sign mismatch; the nine configuration passes;
`part1_n10` and `p3star_n9` SAT with models that pass the checker and the gauge; `part1_n11`
UNSAT; a SAT model of the test must pass the checker.

- **CHECK_UNSAT_DRAT_VERIFIED**: gates pass, `p3star_n10` UNSAT, proof verified.
- **CHECK_UNSAT_UNVERIFIED**: gates pass, UNSAT, proof not produced or not verified.
- **CHECK_SAT**: gates pass, SAT with a checked model (P3\* is not the missing obstruction).
- **CHECK_UNDECIDED**: gates pass, time limit reached.
- **CHECK_UNVALIDATED**: a gate failed; nothing is said about ten.

Joint reading with cyl10-signs (by hand, at grading): if both say UNSAT and the proof verifies,
the result is a **candidate theorem** (ten is impossible, the maximum is nine). It is announced to
the authors only after a human reads the derivation and the encodings; it goes on the website only
after that. If both say SAT, P3\* is not enough and the surviving patterns are studied next. If
they disagree, neither result stands until the disagreement is explained.

## 5. Declared before running

- The code has only been read, not run; the sealed job runs the unit tests first.
- The six-cylinder root search may find fewer families than the gate needs; then the check is
  CHECK_UNVALIDATED and the search is re-filed with a larger budget, not loosened.
- P1 is the same Plücker condition as in the paper and in cylsigns (it is a fact about directions),
  so it is not independent; the geometry gate checks its sign convention.

## 6. Prior-work check (2026-12-12)

Web search "ten mutually touching cylinders arbitrary radii 2026": newest is arXiv:2610.26940
("whether ten can be attained remains open"); also Pikhitsa & Pikhitsa (arXiv:1705.04019,
heuristic bound ten, numerical ten-cylinder configurations only for elliptic cylinders),
Georgiev–Gómez-Serrano–Tao–Wagner (arXiv:2511.02864, nine numerically), Koizumi
(arXiv:2506.19309), Solymosi–Zahl (SIAM J. Discrete Math. 40(4), 2026). Verifier repository
maticivan/cyl7: last commit 2026-11-14 (README and Lean links). Lean formalisation
KitaKen1/littlewood-cylinders-lean: last commit 2026-09-30. No mention of the unused case of
Corollary 3.4(b) anywhere we looked.
