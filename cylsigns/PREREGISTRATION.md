# Pre-registration: an unused sign constraint against ten touching cylinders

Frozen 2026-12-09, before any run of this code. MV2, Munim, Inc., mv2@munimtech.com.
Text CC BY 4.0, code Apache-2.0. The work is carried out with AI agents working in MV2's name;
no human expert has checked it.

## 1. The gap

Kitamura, Liu, Matić, Radoičić and Spomer ([arXiv:2610.26940v3](https://arxiv.org/abs/2610.26940))
prove that at most ten cylinders of arbitrary radii touch pairwise, and ask (Question 1.3) whether
ten exist. Their proof attaches signs to a touching family, σ_ij = sgn Kl(ℓ_i, ℓ_j) and
χ(a,b,c) = sgn det[u_a u_b u_c], and shows (Theorem 4.2) that for arbitrary radii the pattern has
properties (P1) and (P2); for equal radii also (P3) and (P4). A computer search then finds that
under {P1, P2} four σ-classes survive on 10 points and none on 11, and under {P1,...,P4} none on 8.

Their Corollary 3.4 is stronger than what the search uses. For any two nonzero kernel vectors
c, d of the direction matrix and either sign g, let

- (i): some j in supp(d) has at least two i in supp(c) \ {j} with σ_ij sgn(c_i d_j) = g;
- (ii): the same with c and d exchanged.

Then (a) for equal radii (i) holds, and (b) **for arbitrary radii (i) or (ii) holds.** The paper
applies (b) only with c = d = k^Q (where (i) and (ii) coincide; this is P2) and applies (a), the
equal-radius part, with c = k^I, d = k^J for 4-sets I, J inside a 5-set (this is P3). The
arbitrary-radius statement with I ≠ J is never used. We call it

- **(P3\*)**: for every two distinct 4-sets I, J and each g, (i) or (ii) holds with c = k^I, d = k^J
  (signs of k^Q from χ as in the paper's eq. (4));
- **(P3')**: the same restricted to I, J inside a common 5-set (|I ∩ J| = 3).

Both are theorems for touching families of arbitrary radii, by the paper's own Corollary 3.4(b).
We re-derived (b): Lemma 3.3(a) gives Σ c_i d_j N_ij = 0 because Σ c_i u_i = Σ d_j u_j = 0, and
with N_ij = σ_ij (r_i + r_j) ‖u_i × u_j‖ this is Σ_j r_j (ρ_j(c,d) + ρ_j(d,c)) = 0; if (i) and (ii)
both failed for g, every nonzero term would have sign −g.

## 2. The question

Does {P1, P2, P3\*} admit any sign pattern on 10 points? If not, ten cylinders of arbitrary radii
cannot touch pairwise, the maximum is nine, and Question 1.3 is answered. If yes, P3\* is not the
missing obstruction and the surviving patterns are the ones to study next.

## 3. Method (frozen in `cylsigns.py`)

- Plain-Python checkers for P1, P2, P3 (paper), P3', P3\*, P4 (paper), used as ground truth.
- A CNF encoding over the C(n,2) σ-variables and C(n,3) χ-variables (plus auxiliaries), solved with
  Glucose 4 through python-sat. Reorientation symmetry is broken by fixing σ_0j = +1. The unit tests
  check, on random patterns, that the CNF accepts exactly what the checkers accept, for every property.
- The real nine-cylinder configuration (AlphaEvolve c_9, as the 120-digit Krawczyk centre published
  by J. Black on 2026-11-24, gist cc3e646a448bcfff737a5f25acc20855; layout per cylinder p, u, r) is
  read in 150-digit arithmetic, its touching residuals and sign margins recorded, and its (σ, χ)
  checked against every property.
- Instances in order, each with a time limit: `part1_n10` {P1,P2}; `part1_n11` {P1,P2};
  `p3prime_n9`, `p3star_n9`; `p3prime_n10`; **`p3star_n10`** (the test); then `part2_n7`,
  `part2_n8` {P1,P2,P3,P4} as secondary reproductions. DRAT proofs are saved for the UNSAT test
  instances when the solver produces them.

## 4. Verdict rule (frozen in `cylsigns.verdict`)

Gates (all must pass): the nine configuration touches to better than 1e-60 with sign margins above
1e-8 and satisfies P1, P2 and P3\*; `part1_n10` is SAT and `part1_n11` is UNSAT (reproducing the
paper's Part 1 bounds); `p3star_n9` is SAT (nine exist, so P3\* must allow nine).

- **TEN_EXCLUDED_BY_P3STAR_CANDIDATE**: gates pass and `p3star_n10` is UNSAT. This is a candidate
  theorem, not a claim: the encoding, the DRAT proof and the derivation of P3\* must be checked
  independently (and the paper's own framework assumptions, such as general position of the
  directions, re-read) before anything is said in public beyond this repository.
- **P3STAR_INSUFFICIENT**: gates pass and `p3star_n10` is SAT. A model is saved.
- **UNDECIDED**: gates pass, the test timed out.
- **UNVALIDATED**: a gate failed. No statement about ten is made.

`p3prime_alone_excludes_ten` is reported separately (whether the 5-set version already suffices).

## 5. Declared before running

- The code has only been read, not run; the sealed job runs the unit tests first.
- Time limits are guesses; `p3star_n10` has about 4.4 million clauses and may not finish.
- The secondary Part 2 reproduction depends on our reading of Lemma 3.7 (P4) from the paper's HTML;
  it does not gate the verdict.

## 6. Prior-work check (2026-12-09)

Full text of 2610.26940v3 (HTML): Corollary 3.4(b) is invoked only in Lemma 3.5 with c = d; no
remark that (ii) is unused or that a weaker P3 holds for arbitrary radii. Web searches for ten
mutually touching cylinders (two queries, 2026-12-09) found only the papers above, Dillon–Koizumi–Luo
([arXiv:2510.03924](https://arxiv.org/abs/2510.03924)), Höfer, Pikhitsa & Pikhitsa, the
AlphaEvolve problems repository issue 26 (nine, exact; "this method does not reach 10"), and the
verifier repository maticivan/cyl7 (no ten-point classes listed, no new commits noted). Two arXiv
API queries for "touching cylinders" timed out and will be repeated before any result is published.
