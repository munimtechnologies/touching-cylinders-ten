# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
"""Sign-pattern obstructions to ten mutually touching cylinders.

Kitamura, Liu, Matic, Radoicic & Spomer (arXiv:2610.26940v3) attach to a
touching family of oriented axes l_i = (u_i, w_i) the signs
    sigma_ij = sgn Kl(l_i, l_j),   chi(a,b,c) = sgn det[u_a u_b u_c],
and prove (Theorem 4.2) that for arbitrary radii the pattern satisfies (P1)
and (P2), and for equal radii also (P3) and (P4).  Their search finds 4
sigma-classes on 10 points under {P1,P2} and none on 11.

Their Corollary 3.4(b) says: for ANY two nonzero kernel vectors c, d and
either sign g, condition (i) or condition (ii) holds, for arbitrary radii.
(i): some j in supp(d) has at least two i in supp(c)\\{j} with
     sigma_ij sgn(c_i d_j) = g;   (ii): the same with c and d exchanged.
The paper uses (b) only with c = d = k^Q (Lemma 3.5, giving P2) and (a),
the equal-radius case, with c = k^I, d = k^J (Lemma 3.6, giving P3).

This file encodes the unused arbitrary-radius constraint
    (P3*)  for every two distinct 4-sets I, J and each g:
           cond_i(I, J, g) or cond_i(J, I, g),   with c = k^I, d = k^J,
and its 5-set restriction (P3') with |I cap J| = 3, as SAT problems over
(sigma, chi), and asks whether {P1, P2, P3*} is satisfiable on 10 points.
Frozen plan: PREREGISTRATION.md.
"""
import argparse
import itertools
import json
import os
import sys
import threading
import time
import urllib.request

# ---------------------------------------------------------------------------
# Plain-Python ground truth for the properties (used by tests and the
# real-configuration check).  A pattern is (sigma, chi) with
# sigma[(i, j)] in {-1, +1} for i < j and chi[(a, b, c)] for a < b < c.
# ---------------------------------------------------------------------------


def perm_sign(seq):
    """Sign of the permutation sorting seq (distinct items)."""
    s = 1
    seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def sig(sigma, i, j):
    return sigma[(i, j)] if i < j else sigma[(j, i)]


def chi3(chi, a, b, c):
    return perm_sign((a, b, c)) * chi[tuple(sorted((a, b, c)))]


def kappa(chi, Q):
    """Signs of the kernel vector k^Q of a sorted 4-set Q (paper eq. (4))."""
    a, b, c, d = Q
    return {a: chi3(chi, b, c, d), b: -chi3(chi, a, c, d),
            c: chi3(chi, a, b, d), d: -chi3(chi, a, b, c)}


def p1_holds(chi, n):
    for a in range(n):
        others = [v for v in range(n) if v != a]
        for v1, v2, v3, v4 in itertools.combinations(others, 4):
            s1 = chi3(chi, a, v1, v2) * chi3(chi, a, v3, v4)
            s2 = -chi3(chi, a, v1, v3) * chi3(chi, a, v2, v4)
            s3 = chi3(chi, a, v1, v4) * chi3(chi, a, v2, v3)
            if s1 == s2 == s3:
                return False
    return True


def p2_shape_ok(P):
    """P: set of frozenset pairs with sigma_ij kappa_i kappa_j = +1 (Lemma 3.5)."""
    if len(P) == 3:
        return True
    if len(P) == 2:
        a, b = P
        return len(a & b) == 1
    return False


def p2_holds_Q(sigma, chi, Q):
    k = kappa(chi, Q)
    P = {frozenset((i, j)) for i, j in itertools.combinations(Q, 2)
         if sig(sigma, i, j) * k[i] * k[j] == 1}
    if len(P) == 4:
        allp = {frozenset(x) for x in itertools.combinations(Q, 2)}
        comp = list(allp - P)
        return len(comp[0] & comp[1]) == 1
    return p2_shape_ok(P)


def p2_holds(sigma, chi, n):
    return all(p2_holds_Q(sigma, chi, Q) for Q in itertools.combinations(range(n), 4))


def cond_i(sigma, chi, I, J, g):
    """Corollary 3.4 condition (i) with c = k^I, d = k^J."""
    kI, kJ = kappa(chi, I), kappa(chi, J)
    for j in J:
        cnt = sum(1 for i in I if i != j and sig(sigma, i, j) * kI[i] * kJ[j] == g)
        if cnt >= 2:
            return True
    return False


def p3_holds(sigma, chi, n):
    """Paper's (P3): equal radii only. 5-sets, all I, J, condition (i) alone."""
    for S in itertools.combinations(range(n), 5):
        subs = list(itertools.combinations(S, 4))
        for I in subs:
            for J in subs:
                for g in (1, -1):
                    if not cond_i(sigma, chi, I, J, g):
                        return False
    return True


def p3prime_holds(sigma, chi, n):
    """(P3'): 5-set version of the arbitrary-radius constraint, I != J."""
    for S in itertools.combinations(range(n), 5):
        subs = list(itertools.combinations(S, 4))
        for I, J in itertools.combinations(subs, 2):
            for g in (1, -1):
                if not (cond_i(sigma, chi, I, J, g) or cond_i(sigma, chi, J, I, g)):
                    return False
    return True


def p3star_holds(sigma, chi, n):
    """(P3*): all pairs of distinct 4-sets of V."""
    subs = list(itertools.combinations(range(n), 4))
    for I, J in itertools.combinations(subs, 2):
        for g in (1, -1):
            if not (cond_i(sigma, chi, I, J, g) or cond_i(sigma, chi, J, I, g)):
                return False
    return True


# Lemma 3.7 forbidden five-point pattern (paper's (P4), equal radii only).
L37_CHI_PLUS = [(0, 1, 2), (0, 1, 3), (0, 1, 4), (1, 2, 3), (1, 2, 4)]
L37_CHI_MINUS = [(0, 2, 3), (0, 3, 4), (1, 3, 4)]
L37_SIG_S = [(0, 1), (0, 2), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4)]
L37_SIG_MINUS_S = [(0, 3)]


def p4_holds(sigma, chi, n):
    for p in itertools.permutations(range(n), 5):
        for f in itertools.product((1, -1), repeat=5):
            ok_chi = all(f[a] * f[b] * f[c] * chi3(chi, p[a], p[b], p[c]) == 1
                         for a, b, c in L37_CHI_PLUS)
            if not ok_chi:
                continue
            if not all(f[a] * f[b] * f[c] * chi3(chi, p[a], p[b], p[c]) == -1
                       for a, b, c in L37_CHI_MINUS):
                continue
            for s in (1, -1):
                if all(f[a] * f[b] * sig(sigma, p[a], p[b]) == s for a, b in L37_SIG_S) and \
                        all(f[a] * f[b] * sig(sigma, p[a], p[b]) == -s for a, b in L37_SIG_MINUS_S):
                    return False
    return True


# ---------------------------------------------------------------------------
# CNF encoding.  Variable x > 0 is "sign = +1"; a signed literal pair
# (v, s) means the sign value s * (value of v).
# ---------------------------------------------------------------------------


class Encoder:
    def __init__(self, n):
        self.n = n
        self.nv = 0
        self.clauses = []
        self.svar = {}
        self.cvar = {}
        self.xor_cache = {}
        for pr in itertools.combinations(range(n), 2):
            self.svar[pr] = self.new()
        for tr in itertools.combinations(range(n), 3):
            self.cvar[tr] = self.new()

    def new(self):
        self.nv += 1
        return self.nv

    def sigma_lit(self, i, j):
        return (self.svar[(i, j) if i < j else (j, i)], 1)

    def chi_lit(self, a, b, c):
        return (self.cvar[tuple(sorted((a, b, c)))], perm_sign((a, b, c)))

    def kappa_lits(self, Q):
        a, b, c, d = Q
        def neg(l):
            return (l[0], -l[1])
        return {a: self.chi_lit(b, c, d), b: neg(self.chi_lit(a, c, d)),
                c: self.chi_lit(a, b, d), d: neg(self.chi_lit(a, b, c))}

    def forbid_by_table(self, lits, bad):
        """lits: list of (var, sign). bad(values) -> True if the sign tuple
        (values[k] = sign of lit k) violates the property. Adds one clause per
        violating assignment of the underlying variables."""
        vars_ = [v for v, _ in lits]
        signs = [s for _, s in lits]
        for assign in itertools.product((1, -1), repeat=len(vars_)):
            vals = [assign[k] * signs[k] for k in range(len(vars_))]
            if bad(vals):
                # forbid: clause says "some var differs from assign"
                self.clauses.append([-vars_[k] if assign[k] == 1 else vars_[k]
                                     for k in range(len(vars_))])

    # --- P1 ---
    def add_p1(self):
        n = self.n
        for a in range(n):
            others = [v for v in range(n) if v != a]
            for v1, v2, v3, v4 in itertools.combinations(others, 4):
                lits = [self.chi_lit(a, v1, v2), self.chi_lit(a, v3, v4),
                        self.chi_lit(a, v1, v3), self.chi_lit(a, v2, v4),
                        self.chi_lit(a, v1, v4), self.chi_lit(a, v2, v3)]

                def bad(v):
                    s1 = v[0] * v[1]
                    s2 = -v[2] * v[3]
                    s3 = v[4] * v[5]
                    return s1 == s2 == s3
                self.forbid_by_table(lits, bad)

    # --- P2 ---
    def add_p2(self):
        for Q in itertools.combinations(range(self.n), 4):
            pairs = list(itertools.combinations(Q, 2))
            k = self.kappa_lits(Q)
            lits = [self.sigma_lit(i, j) for i, j in pairs] + [k[q] for q in Q]
            pos = {q: m for m, q in enumerate(Q)}

            def bad(v):
                P = {frozenset(pr) for m, pr in enumerate(pairs)
                     if v[m] * v[6 + pos[pr[0]]] * v[6 + pos[pr[1]]] == 1}
                if len(P) == 4:
                    comp = [frozenset(pr) for pr in pairs if frozenset(pr) not in P]
                    return len(comp[0] & comp[1]) != 1
                return not p2_shape_ok(P)
            self.forbid_by_table(lits, bad)

    # --- Corollary 3.4 machinery ---
    def xor3(self, l1, l2, l3):
        """Aux variable t with t = +1 iff product of the three signed literals is +1."""
        key = tuple(sorted((l1, l2, l3)))
        if key in self.xor_cache:
            return self.xor_cache[key]
        t = self.new()
        vars_ = [l1[0], l2[0], l3[0]]
        signs = [l1[1], l2[1], l3[1]]
        for assign in itertools.product((1, -1), repeat=3):
            prod = 1
            for k in range(3):
                prod *= assign[k] * signs[k]
            tlit = t if prod == 1 else -t
            self.clauses.append([-vars_[k] if assign[k] == 1 else vars_[k] for k in range(3)] + [tlit])
        self.xor_cache[key] = t
        return t

    def e_var(self, I, J, j, i):
        """e = +1 iff sigma_ij kappa^J_j kappa^I_i = +1 (symmetric in (I,j)<->(J,i))."""
        kI, kJ = self.kappa_lits(I), self.kappa_lits(J)
        return self.xor3(self.sigma_lit(i, j), kJ[j], kI[i])

    def cond_i_var(self, I, J, g):
        """Aux A with A -> cond_i(I, J, g) (one direction is enough: A is used positively)."""
        A = self.new()
        js = []
        for j in J:
            es = [self.e_var(I, J, j, i) for i in I if i != j]
            Aj = self.new()
            # Aj -> at least two of es have sign g
            lits = [e if g == 1 else -e for e in es]
            for sub in itertools.combinations(lits, len(lits) - 1):
                self.clauses.append([-Aj] + list(sub))
            js.append(Aj)
        self.clauses.append([-A] + js)
        return A

    def add_p3_paper(self):
        """(P3), equal radii: 5-sets, all ordered (I, J), condition (i) alone."""
        for S in itertools.combinations(range(self.n), 5):
            subs = list(itertools.combinations(S, 4))
            for I in subs:
                for J in subs:
                    for g in (1, -1):
                        self.clauses.append([self.cond_i_var(I, J, g)])

    def _add_pair(self, I, J):
        for g in (1, -1):
            self.clauses.append([self.cond_i_var(I, J, g), self.cond_i_var(J, I, g)])

    def add_p3prime(self):
        for S in itertools.combinations(range(self.n), 5):
            subs = list(itertools.combinations(S, 4))
            for I, J in itertools.combinations(subs, 2):
                self._add_pair(I, J)

    def add_p3star(self):
        subs = list(itertools.combinations(range(self.n), 4))
        for I, J in itertools.combinations(subs, 2):
            self._add_pair(I, J)

    # --- P4 ---
    def add_p4(self):
        n = self.n
        for p in itertools.permutations(range(n), 5):
            for f in itertools.product((1, -1), repeat=5):
                for s in (1, -1):
                    clause = []
                    # forbid: all these literal signs hold simultaneously
                    for (a, b, c) in L37_CHI_PLUS:
                        v, sgn = self.chi_lit(p[a], p[b], p[c])
                        want = f[a] * f[b] * f[c] * sgn       # value of v that makes chi' = +1
                        clause.append(-v if want == 1 else v)
                    for (a, b, c) in L37_CHI_MINUS:
                        v, sgn = self.chi_lit(p[a], p[b], p[c])
                        want = -f[a] * f[b] * f[c] * sgn
                        clause.append(-v if want == 1 else v)
                    for (a, b) in L37_SIG_S:
                        v, sgn = self.sigma_lit(p[a], p[b])
                        want = s * f[a] * f[b] * sgn
                        clause.append(-v if want == 1 else v)
                    for (a, b) in L37_SIG_MINUS_S:
                        v, sgn = self.sigma_lit(p[a], p[b])
                        want = -s * f[a] * f[b] * sgn
                        clause.append(-v if want == 1 else v)
                    self.clauses.append(clause)

    def gauge(self):
        """Reorientation lets us fix sigma_0j = +1 for all j (symmetry breaking)."""
        for j in range(1, self.n):
            self.clauses.append([self.svar[(0, j)]])

    def assumptions_for(self, sigma, chi):
        lits = []
        for pr, v in self.svar.items():
            lits.append(v if sigma[pr] == 1 else -v)
        for tr, v in self.cvar.items():
            lits.append(v if chi[tr] == 1 else -v)
        return lits

    def decode(self, model):
        pos = {abs(l) for l in model if l > 0}
        sigma = {pr: (1 if v in pos else -1) for pr, v in self.svar.items()}
        chi = {tr: (1 if v in pos else -1) for tr, v in self.cvar.items()}
        return sigma, chi


PROPS = {"P1": "add_p1", "P2": "add_p2", "P3": "add_p3_paper", "P3p": "add_p3prime",
         "P3s": "add_p3star", "P4": "add_p4"}


def build(n, props, gauge=True):
    enc = Encoder(n)
    for p in props:
        getattr(enc, PROPS[p])()
    if gauge:
        enc.gauge()
    return enc


def solve(enc, time_limit, proof_path=None):
    """Returns (status, model_or_None, seconds). status in SAT/UNSAT/TIMEOUT."""
    from pysat.solvers import Glucose4
    kw = {"bootstrap_with": enc.clauses}
    if proof_path:
        kw["with_proof"] = True
    t0 = time.time()
    with Glucose4(**kw) as s:
        timer = threading.Timer(time_limit, lambda: s.interrupt())
        timer.start()
        try:
            res = s.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()
        dt = time.time() - t0
        if res is None:
            return "TIMEOUT", None, dt
        if res:
            return "SAT", s.get_model(), dt
        if proof_path:
            try:
                proof = s.get_proof()
                with open(proof_path, "w") as f:
                    f.write("\n".join(proof) + "\n")
            except Exception as exc:  # proof is a bonus, never a failure
                with open(proof_path + ".error", "w") as f:
                    f.write(repr(exc))
        return "UNSAT", None, dt


# ---------------------------------------------------------------------------
# The real nine-cylinder configuration (120-digit Krawczyk centre published by
# J. Black, 2026-11-24, for the AlphaEvolve c_9 configuration): layout per
# cylinder [p (3), u (3), r], nine cylinders, 63 numbers under key "x".
# ---------------------------------------------------------------------------
NINE_URL = "https://gist.githubusercontent.com/jblack874/cc3e646a448bcfff737a5f25acc20855/raw"


def load_nine(data_dir):
    txt = None
    if data_dir and os.path.isdir(data_dir):
        for root, _, files in os.walk(data_dir):
            for fn in files:
                try:
                    with open(os.path.join(root, fn)) as f:
                        t = f.read()
                    if '"x"' in t and '"keep"' in t:
                        txt = t
                except Exception:
                    pass
    if txt is None:
        txt = urllib.request.urlopen(NINE_URL, timeout=60).read().decode()
    d = json.loads(txt, parse_float=str)
    xs = d["x"]
    if len(xs) != 63:
        raise ValueError("expected 63 numbers, got %d" % len(xs))
    return xs


def signs_from_configuration(xs, dps=150):
    """Exact-enough signs from a configuration; returns pattern and margins."""
    import mpmath as mp
    mp.mp.dps = dps
    n = len(xs) // 7
    p, u, r = [], [], []
    for i in range(n):
        blk = [mp.mpf(str(v)) for v in xs[7 * i: 7 * i + 7]]
        ui = mp.matrix(blk[3:6])
        p.append(mp.matrix(blk[0:3]))
        u.append(ui)
        r.append(blk[6])

    def cross(a, b):
        return mp.matrix([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])

    def dot(a, b):
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    def det3(a, b, c):
        return dot(a, cross(b, c))

    sigma, chi = {}, {}
    worst_res, min_kl, min_det, min_sin = mp.mpf(0), mp.inf, mp.inf, mp.inf
    for i, j in itertools.combinations(range(n), 2):
        c = cross(u[i], u[j])
        nc = mp.sqrt(dot(c, c))
        ni, nj = mp.sqrt(dot(u[i], u[i])), mp.sqrt(dot(u[j], u[j]))
        kl = dot(p[i] - p[j], c)            # = Kl(l_i, l_j) up to the norms of u
        dist = abs(kl) / nc
        res = abs(dist - (r[i] + r[j]))
        worst_res = max(worst_res, res)
        min_kl = min(min_kl, abs(kl) / (ni * nj))
        min_sin = min(min_sin, nc / (ni * nj))
        sigma[(i, j)] = 1 if kl > 0 else -1
    for a, b, c in itertools.combinations(range(n), 3):
        dd = det3(u[a], u[b], u[c])
        min_det = min(min_det, abs(dd))
        chi[(a, b, c)] = 1 if dd > 0 else -1
    return sigma, chi, {
        "n": n, "max_abs_touch_residual": mp.nstr(worst_res, 5),
        "min_abs_Kl_normalised": mp.nstr(min_kl, 5), "min_abs_det_u": mp.nstr(min_det, 5),
        "min_sin_angle": mp.nstr(min_sin, 5), "radii": [mp.nstr(x, 8) for x in r],
        "digits": dps,
    }


def check_pattern(sigma, chi, n, with_p4=True):
    out = {"P1": p1_holds(chi, n), "P2": p2_holds(sigma, chi, n),
           "P3_paper_equal_radii": p3_holds(sigma, chi, n),
           "P3prime": p3prime_holds(sigma, chi, n), "P3star": p3star_holds(sigma, chi, n)}
    if with_p4:
        out["P4_paper_equal_radii"] = p4_holds(sigma, chi, n)
    return out


# ---------------------------------------------------------------------------
# Frozen plan (PREREGISTRATION.md): instances in order, time limits in seconds.
# ---------------------------------------------------------------------------
PLAN = [
    # name, n, props, limit, role
    ("part1_n10", 10, ["P1", "P2"], 1800, "control: paper Part 1 says SAT"),
    ("part1_n11", 11, ["P1", "P2"], 3600, "control: paper Part 1 says UNSAT"),
    ("p3prime_n9", 9, ["P1", "P2", "P3p"], 1800, "control: nine exist, must be SAT"),
    ("p3star_n9", 9, ["P1", "P2", "P3s"], 1800, "control: nine exist, must be SAT"),
    ("p3prime_n10", 10, ["P1", "P2", "P3p"], 3600, "test (5-set version)"),
    ("p3star_n10", 10, ["P1", "P2", "P3s"], 5400, "TEST"),
    ("part2_n7", 7, ["P1", "P2", "P3", "P4"], 900, "secondary: paper Part 2 says SAT"),
    ("part2_n8", 8, ["P1", "P2", "P3", "P4"], 1800, "secondary: paper Part 2 says UNSAT"),
]


def verdict(results, nine):
    g = {
        "nine_config_touches": nine is not None and float(nine["margins"]["max_abs_touch_residual"]) < 1e-60,
        "nine_config_signs_clear": nine is not None and float(nine["margins"]["min_abs_Kl_normalised"]) > 1e-8
        and float(nine["margins"]["min_abs_det_u"]) > 1e-8,
        "nine_config_P1_P2": nine is not None and nine["properties"]["P1"] and nine["properties"]["P2"],
        "nine_config_P3star": nine is not None and nine["properties"]["P3star"],
        "part1_n10_sat": results.get("part1_n10", {}).get("status") == "SAT",
        "part1_n11_unsat": results.get("part1_n11", {}).get("status") == "UNSAT",
        "p3star_n9_sat": results.get("p3star_n9", {}).get("status") == "SAT",
    }
    validated = all(g.values())
    test = results.get("p3star_n10", {}).get("status")
    test5 = results.get("p3prime_n10", {}).get("status")
    if not validated:
        v = "UNVALIDATED"
    elif test == "UNSAT":
        v = "TEN_EXCLUDED_BY_P3STAR_CANDIDATE"
    elif test == "SAT":
        v = "P3STAR_INSUFFICIENT"
    else:
        v = "UNDECIDED"
    return {"verdict": v, "validated": validated, "gates": g,
            "p3prime_alone_excludes_ten": validated and test5 == "UNSAT",
            "note": "TEN_EXCLUDED_BY_P3STAR_CANDIDATE is not a claim that ten cylinders cannot touch; it is a "
                    "candidate theorem whose encoding and the derivation of P3* must be checked independently "
                    "(DRAT proof saved when available)."}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--only", default="", help="comma list of plan names (tests only)")
    ap.add_argument("--scale", type=float, default=1.0, help="multiplies time limits (tests only)")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    results = {}

    # 1. the real nine-cylinder configuration
    nine = None
    try:
        xs = load_nine(a.data_dir)
        sigma, chi, margins = signs_from_configuration(xs)
        props = check_pattern(sigma, chi, 9, with_p4=True)
        nine = {"source": NINE_URL, "margins": margins, "properties": props,
                "sigma": {"%d,%d" % k: v for k, v in sigma.items()},
                "chi": {"%d,%d,%d" % k: v for k, v in chi.items()}}
        print("nine-config", json.dumps(margins), json.dumps(props), flush=True)
    except Exception as exc:
        nine = None
        print("nine-config FAILED", repr(exc), flush=True)
        with open(os.path.join(a.out_dir, "nine_config_error.txt"), "w") as f:
            f.write(repr(exc))
    if nine:
        with open(os.path.join(a.out_dir, "nine_config.json"), "w") as f:
            json.dump(nine, f, indent=1)

    # 2. SAT instances
    try:
        import pysat  # noqa: F401
        solver_ok = True
    except Exception as exc:
        solver_ok = False
        print("SOLVER_UNAVAILABLE", repr(exc), flush=True)
    only = [s for s in a.only.split(",") if s]
    for name, n, props, limit, role in PLAN:
        if only and name not in only:
            continue
        if not solver_ok:
            results[name] = {"status": "SOLVER_UNAVAILABLE", "n": n, "props": props, "role": role}
            continue
        t0 = time.time()
        enc = build(n, props)
        build_s = time.time() - t0
        proof = os.path.join(a.out_dir, "proof_%s.drat" % name) if name.startswith(("p3star_n10", "p3prime_n10", "part1_n11")) else None
        status, model, dt = solve(enc, limit * a.scale, proof)
        row = {"status": status, "n": n, "props": props, "role": role, "vars": enc.nv,
               "clauses": len(enc.clauses), "build_seconds": round(build_s, 1),
               "solve_seconds": round(dt, 1), "time_limit": limit * a.scale}
        if model is not None:
            sg, ch = enc.decode(model)
            row["model_check"] = check_pattern(sg, ch, n, with_p4=(n <= 8))
            row["sigma"] = {"%d,%d" % k: v for k, v in sg.items()}
            row["chi"] = {"%d,%d,%d" % k: v for k, v in ch.items()}
        if proof and status == "UNSAT" and os.path.exists(proof):
            sz = os.path.getsize(proof)
            row["proof_bytes"] = sz
            if sz > 50_000_000:
                os.remove(proof)
                row["proof_removed_too_big"] = True
        results[name] = row
        print(name, status, "vars", enc.nv, "clauses", len(enc.clauses), "solve_s", round(dt, 1), flush=True)
        with open(os.path.join(a.out_dir, "results_partial.json"), "w") as f:
            json.dump(results, f, indent=1)

    out = verdict(results, nine)
    out["instances"] = {k: {kk: vv for kk, vv in v.items() if kk not in ("sigma", "chi")} for k, v in results.items()}
    out["nine_config"] = None if nine is None else {"margins": nine["margins"], "properties": nine["properties"]}
    with open(os.path.join(a.out_dir, "results.json"), "w") as f:
        json.dump(out, f, indent=1)
    with open(os.path.join(a.out_dir, "models.json"), "w") as f:
        json.dump({k: {kk: v[kk] for kk in ("sigma", "chi") if kk in v} for k, v in results.items()}, f)
    print("VERDICT", out["verdict"], "validated", out["validated"], flush=True)


if __name__ == "__main__":
    main()
