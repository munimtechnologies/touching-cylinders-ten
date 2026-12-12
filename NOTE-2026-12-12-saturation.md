# Note, 2026-12-12: P2 and P3* already hold every sign consequence of Corollary 3.4(b)

MV2, Munim, Inc., mv2@munimtech.com. Text CC BY 4.0. Written by AI agents working in MV2's name; no human
expert has checked it yet.

**Setting.** Kitamura, Liu, Matic, Radoicic and Spomer (arXiv:2610.26940v3, Section 3). For a touching family of
n >= 7 cylinders with oriented axes (u_i, w_i), K = {c in R^n : sum_i c_i u_i = 0}. Every nonzero c in K has
|supp c| >= 4 (any three directions are independent, Lemmas 2.2 and 2.4). Corollary 3.4(b) holds for **any**
nonzero c, d in K and each g in {+1, -1}:

- (i) some j in supp(d) has at least two i in supp(c) \ {j} with sigma_ij sgn(c_i d_j) = g, **or**
- (ii) the same with c and d exchanged.

The paper uses (b) only with c = d = k^Q, which is Lemma 3.5 (P2). This repository's P3* uses it with c = k^I and
d = k^J for distinct 4-sets I and J, where k^Q is the circuit of Q (eq. (4); its signs are fixed by chi).

**Claim.** Fix a realisation (directions u in general position, so every 3 are independent) and any sigma. Then
Corollary 3.4(b) holds for every pair of nonzero kernel vectors if and only if it holds for every pair of
circuits (k^I, k^J), with I = J allowed. Also, the I = J case is exactly P2. So {P2, P3*} is the complete sign
content of Corollary 3.4(b). Using larger kernel vectors adds nothing.

**Proof.**

1. *Every kernel vector contains a circuit's signs.* Let c in K be nonzero with support S, |S| = k >= 4. Write
   K_S = ker[u_s : s in S], of dimension m = k - 3, and look at the central arrangement of the k coordinate
   hyperplanes H_e = {x in K_S : x_e = 0} inside K_S. c lies in an open cell, which is a pointed cone of dimension
   m. Pointed, because a nonzero x in K_S that vanishes on all of S is impossible. If m = 1, then c is itself a
   circuit. If m >= 2, the closed cell has an extreme ray. That ray lies in at least m - 1 of the hyperplanes. It
   lies in no more than that, since a nonzero kernel vector supported on at most 3 points would contradict general
   position. So the ray is spanned by some v in K with |supp v| = 4: a circuit k^Q, up to sign, with Q in S. Every
   point of the closed cell keeps the cell's sign wherever it is nonzero, so c|_Q = t * sgn k^Q for some t in
   {+1, -1}.
2. *The conditions are monotone in the supports.* For each j in supp(d), the number of i in supp(c) \ {j} with
   sigma_ij sgn(c_i d_j) = g only grows when supp(c) is enlarged with the signs on the old support unchanged.
   Enlarging supp(d) only adds candidates j. So if (i) fails for (c, d, g), it fails for (c|_Q, d|_R, g) for any
   Q in supp(c) and R in supp(d). The same holds for (ii).
3. *Combine.* Suppose (c, d, g) violates Corollary 3.4(b), so both (i) and (ii) fail. Take Q, t for c and R, t'
   for d as in step 1. By step 2, (t k^Q, t' k^R, g) violates it too. Since sgn(t k^Q_i * t' k^R_j) =
   t t' sgn(k^Q_i k^R_j), the circuit pair (k^Q, k^R) violates it with g' = t t' g. If Q != R, P3* is violated. If
   Q = R, the c = d = k^Q case is violated.
4. *The c = d = k^Q case is P2.* Put P = {pairs {i,j} in Q : sigma_ij k_i k_j > 0}. On the four points of Q,
   (i) with g = +1 fails iff no vertex has two P-edges (P is a matching). With g = -1 it fails iff no vertex has
   two non-P-edges (the complement of P is a matching). So the case holds iff |P| = 3, or |P| = 2 with the two
   edges sharing a vertex, or |P| = 4 with the two missing edges sharing a vertex. This is exactly the test
   `p2_shape_ok` / `p2_holds_Q` in `cylsigns/cylsigns.py` (Lemma 3.5).

**Consequence.** If the frozen test `p3star_n10` (cylsigns, and cylcheck independently) is SAT, then no use of
Corollary 3.4(b)'s sign conditions, with kernel vectors of any support, can rule out ten cylinders. Any proof
that ten is impossible must use magnitudes: the weighted identity of Lemma 3.3(b), sum_j r_j (rho_j(c,d) +
rho_j(d,c)) = 0, or the full touching equations. It could also use non-realisability of the surviving chirotope
or line pattern. `cylreal/` (pre-registered 2026-12-12) tests these next rungs on the surviving patterns.

Credit: the corollary, its proof and the sign framework are Kitamura, Liu, Matic, Radoicic and Spomer's. Step 1
is the standard fact that the vectors of an oriented matroid are compositions of its circuits (Bjorner, Las
Vergnas, Sturmfels, White and Ziegler, *Oriented Matroids*, Section 3.7), written out here for kernels.
