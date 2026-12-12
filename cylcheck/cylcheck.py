# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
"""Independent check of the P3* sign test for ten mutually touching cylinders.

Second, separately written implementation of the question frozen in
../cylsigns/PREREGISTRATION.md: is the sign system {P1, P2, P3*} satisfiable
on ten points?  Nothing is imported from cylsigns.py.  Differences on purpose:

* P2 and P3* are both written as Corollary 3.4(b) of Kitamura, Liu, Matic,
  Radoicic & Spomer (arXiv:2610.26940v3) with c = k^I, d = k^J (I = J gives
  P2, I != J gives P3*), instead of P2's shape description.
* CNF: one parity variable per *set of variables* (literal signs folded into
  constants) and one witness variable per pair (i, i') that makes condition
  (i) or (ii) true, instead of "at least two of k" subset clauses.
* Symmetry gauge sigma_{i,n-1} = +1 instead of sigma_{0,j} = +1.
* Solver: the CaDiCaL binary (built from source) with a DRAT proof checked by
  drat-trim, instead of Glucose 4 through python-sat.
* A geometric gate: real touching families of 5 and 6 cylinders with
  arbitrary radii are constructed (linear algebra; for six, a root search on
  the direction of the sixth axis) and every one must satisfy P1, P2 and P3*.
  This tests the theorem and our sign conventions on actual geometry.

Frozen plan and verdict rule: PREREGISTRATION.md in this folder.
"""
import argparse
import hashlib
import itertools
import json
import math
import os
import shutil
import subprocess
import sys
import threading
import time
import urllib.request

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------------------
# Sign patterns and the plain-Python checker (ground truth).
# sigma[(i, j)] for i < j, chi[(a, b, c)] for a < b < c, values +1 / -1.
# ---------------------------------------------------------------------------


def perm_parity(t):
    s = 1
    for a in range(len(t)):
        for b in range(a + 1, len(t)):
            if t[a] > t[b]:
                s = -s
    return s


def chi_signed(chi, a, b, c):
    return perm_parity((a, b, c)) * chi[tuple(sorted((a, b, c)))]


def sig(sigma, i, j):
    return sigma[(i, j)] if i < j else sigma[(j, i)]


def kappa_sign(chi, Q, q):
    """Sign of entry q of k^Q (Q sorted): (-1)^position * chi(Q minus q), eq. (4)."""
    pos = Q.index(q)
    rest = tuple(x for x in Q if x != q)
    return (1 if pos % 2 == 0 else -1) * chi[rest]


def eps(sigma, chi, C, D, i, j):
    """sigma_ij * sgn(c_i d_j) with c = k^C, d = k^D."""
    return sig(sigma, i, j) * kappa_sign(chi, C, i) * kappa_sign(chi, D, j)


def side_holds(sigma, chi, C, D, g):
    """Condition (i) of Corollary 3.4 for c = k^C, d = k^D."""
    for j in D:
        cnt = 0
        for i in C:
            if i != j and eps(sigma, chi, C, D, i, j) == g:
                cnt += 1
        if cnt >= 2:
            return True
    return False


def corollary_holds(sigma, chi, I, J):
    """Corollary 3.4(b): for each g, (i) or (ii)."""
    for g in (1, -1):
        if not (side_holds(sigma, chi, I, J, g) or side_holds(sigma, chi, J, I, g)):
            return False
    return True


def plucker_holds(chi, n):
    """(P1): [a12][a34] - [a13][a24] + [a14][a23] = 0, so the three terms are not all of one sign."""
    for a in range(n):
        others = [v for v in range(n) if v != a]
        for v1, v2, v3, v4 in itertools.combinations(others, 4):
            t1 = chi_signed(chi, a, v1, v2) * chi_signed(chi, a, v3, v4)
            t2 = -chi_signed(chi, a, v1, v3) * chi_signed(chi, a, v2, v4)
            t3 = chi_signed(chi, a, v1, v4) * chi_signed(chi, a, v2, v3)
            if t1 == t2 == t3:
                return False
    return True


def check(sigma, chi, n):
    quads = list(itertools.combinations(range(n), 4))
    return {
        "P1": plucker_holds(chi, n),
        "P2": all(corollary_holds(sigma, chi, Q, Q) for Q in quads),
        "P3star": all(corollary_holds(sigma, chi, I, J) for I, J in itertools.combinations(quads, 2)),
    }


def reorient(sigma, chi, f):
    """Reverse the axes with f[i] = -1: sigma_ij -> f_i f_j sigma_ij, chi_abc -> f_a f_b f_c chi_abc."""
    s2 = {(i, j): f[i] * f[j] * v for (i, j), v in sigma.items()}
    c2 = {(a, b, c): f[a] * f[b] * f[c] * v for (a, b, c), v in chi.items()}
    return s2, c2


def gauge_normalise(sigma, chi, n):
    """Reorient so that sigma_{i,n-1} = +1 for all i < n-1 (the CNF's gauge)."""
    f = [sigma[(i, n - 1)] for i in range(n - 1)] + [1]
    return reorient(sigma, chi, f)


# ---------------------------------------------------------------------------
# Geometry: real touching families with arbitrary radii.
# Cylinder i: axis through p_i with unit direction u_i, radius r_i > 0.
# Touching: (p_i - p_j) . m_ij = sigma_ij (r_i + r_j), m_ij = u_i x u_j / |u_i x u_j|,
# which is linear in (p, r).  Kl(l_i, l_j) = (p_i - p_j) . (u_i x u_j).
# ---------------------------------------------------------------------------


def rand_unit(rng):
    v = rng.normal(size=3)
    return v / np.linalg.norm(v)


def perp_basis(u):
    a = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(u, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    return e1, e2


def det3(a, b, c):
    return float(np.dot(a, np.cross(b, c)))


def chi_from_dirs(us):
    n = len(us)
    return {t: (1 if det3(us[t[0]], us[t[1]], us[t[2]]) > 0 else -1)
            for t in itertools.combinations(range(n), 3)}


def kvec(us, Q):
    """Kernel vector k^Q by the cofactor formula of the paper (eq. before (4))."""
    a, b, c, d = Q
    k = np.zeros(len(us))
    k[a] = det3(us[b], us[c], us[d])
    k[b] = -det3(us[a], us[c], us[d])
    k[c] = det3(us[a], us[b], us[d])
    k[d] = -det3(us[a], us[b], us[c])
    return k


def family_matrix(us, bases, sigma):
    """Unknowns: p_i = a_i e1_i + b_i e2_i with p_0 = 0 and a_1 = 0 (gauge), then r_0..r_{n-1}."""
    n = len(us)
    cols = {}
    k = 0
    for i in range(1, n):
        if i != 1:
            cols[("a", i)] = k
            k += 1
        cols[("b", i)] = k
        k += 1
    for i in range(n):
        cols[("r", i)] = k
        k += 1
    pairs = list(itertools.combinations(range(n), 2))
    M = np.zeros((len(pairs), k))
    for row, (i, j) in enumerate(pairs):
        m = np.cross(us[i], us[j])
        m = m / np.linalg.norm(m)
        for idx, sg in ((i, 1.0), (j, -1.0)):
            e1, e2 = bases[idx]
            if ("a", idx) in cols:
                M[row, cols[("a", idx)]] += sg * float(e1 @ m)
            if ("b", idx) in cols:
                M[row, cols[("b", idx)]] += sg * float(e2 @ m)
        M[row, cols[("r", i)]] -= sigma[(i, j)]
        M[row, cols[("r", j)]] -= sigma[(i, j)]
    return M, cols


def reconstruct(z, cols, bases, n):
    ps = []
    for i in range(n):
        p = np.zeros(3)
        if ("a", i) in cols:
            p = p + z[cols[("a", i)]] * bases[i][0]
        if ("b", i) in cols:
            p = p + z[cols[("b", i)]] * bases[i][1]
        ps.append(p)
    rs = np.array([z[cols[("r", i)]] for i in range(n)])
    return ps, rs


def verify_family(us, ps, rs, sigma):
    """Recompute everything from the geometry. Returns None if not a clean touching family."""
    n = len(us)
    if rs.min() <= 0:
        return None
    scale = float(rs.max())
    worst, min_kl, min_cross = 0.0, math.inf, math.inf
    sg = {}
    for i, j in itertools.combinations(range(n), 2):
        c = np.cross(us[i], us[j])
        nc = float(np.linalg.norm(c))
        kl = float((ps[i] - ps[j]) @ c)
        worst = max(worst, abs(abs(kl) / nc - (rs[i] + rs[j])) / scale)
        min_kl = min(min_kl, abs(kl) / nc / scale)
        min_cross = min(min_cross, nc)
        sg[(i, j)] = 1 if kl > 0 else -1
    min_det = min(abs(det3(us[a], us[b], us[c])) for a, b, c in itertools.combinations(range(n), 3))
    if not (worst < 1e-8 and min_cross > 1e-3 and min_det > 1e-3 and min_kl > 1e-3):
        return None
    if sg != sigma:
        return None
    return {"n": n, "us": us, "ps": ps, "rs": rs, "sigma": sg, "chi": chi_from_dirs(us),
            "touch_residual": worst, "min_det": min_det, "min_cross": min_cross}


def family5(rng):
    n = 5
    us = [rand_unit(rng) for _ in range(n)]
    bases = [perp_basis(u) for u in us]
    sigma = {pr: int(rng.choice([-1, 1])) for pr in itertools.combinations(range(n), 2)}
    M, cols = family_matrix(us, bases, sigma)
    _, s, Vt = np.linalg.svd(M)
    if s[-1] < 1e-8 * s[0]:
        return None
    N = Vt[M.shape[0]:].T
    if N.shape[1] != 2:
        return None
    rc = [cols[("r", i)] for i in range(n)]
    best = None
    for th in np.linspace(0.0, 2 * math.pi, 720, endpoint=False):
        z = math.cos(th) * N[:, 0] + math.sin(th) * N[:, 1]
        r = z[rc]
        q = float(r.min() / np.linalg.norm(r))
        if best is None or q > best[0]:
            best = (q, z)
    if best[0] < 0.02:
        return None
    ps, rs = reconstruct(best[1], cols, bases, n)
    return verify_family(us, ps, rs, sigma)


def family6(rng, grid=240):
    """Five random axes, the sixth on a random great circle, at a root of det M."""
    n = 6
    us5 = [rand_unit(rng) for _ in range(5)]
    b5 = [perp_basis(u) for u in us5]
    sigma = {pr: int(rng.choice([-1, 1])) for pr in itertools.combinations(range(n), 2)}
    e = rand_unit(rng)
    f, h = perp_basis(e)

    def setup(th):
        u = math.cos(th) * f + math.sin(th) * h
        us = us5 + [u]
        bases = b5 + [(e, np.cross(u, e))]
        return us, bases

    def detf(th):
        us, bases = setup(th)
        if min(np.linalg.norm(np.cross(us[5], us[i])) for i in range(5)) < 1e-3:
            return None
        M, _ = family_matrix(us, bases, sigma)
        return float(np.linalg.det(M))

    ths = np.linspace(0.0, 2 * math.pi, grid + 1)
    vals = [detf(t) for t in ths]
    out = []
    for k in range(grid):
        v0, v1 = vals[k], vals[k + 1]
        if v0 is None or v1 is None or v0 == 0 or v1 == 0 or (v0 > 0) == (v1 > 0):
            continue
        lo, hi, flo = float(ths[k]), float(ths[k + 1]), v0
        bad = False
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            fm = detf(mid)
            if fm is None:
                bad = True
                break
            if (fm > 0) == (flo > 0):
                lo, flo = mid, fm
            else:
                hi = mid
        if bad:
            continue
        th = 0.5 * (lo + hi)
        us, bases = setup(th)
        M, cols = family_matrix(us, bases, sigma)
        _, s, Vt = np.linalg.svd(M)
        if not (s[-1] < 1e-9 * s[0] and s[-2] > 1e-6 * s[0]):
            continue
        z = Vt[-1]
        rc = [cols[("r", i)] for i in range(n)]
        r = z[rc]
        if r.max() < 0:
            z = -z
            r = -r
        if r.min() / np.linalg.norm(r) < 0.01:
            continue
        ps, rs = reconstruct(z, cols, bases, n)
        fam = verify_family(us, ps, rs, sigma)
        if fam is not None:
            out.append(fam)
    return out


def family_report(fam):
    """Theorem checks on one real family: P1, P2, P3*, kernel formula, Lemma 3.3(a)."""
    n, us, rs, sigma, chi = fam["n"], fam["us"], fam["rs"], fam["sigma"], fam["chi"]
    props = check(sigma, chi, n)
    quads = list(itertools.combinations(range(n), 4))
    kres, ires, mism = 0.0, 0.0, 0
    ks = {Q: kvec(us, Q) for Q in quads}
    for Q in quads:
        k = ks[Q]
        kres = max(kres, float(np.linalg.norm(sum(k[q] * us[q] for q in Q)) / np.abs(k).sum()))
        for q in Q:
            if (1 if k[q] > 0 else -1) != kappa_sign(chi, Q, q):
                mism += 1
    for I, J in itertools.combinations_with_replacement(quads, 2):
        c, d = ks[I], ks[J]
        tot, absum = 0.0, 0.0
        for i in range(n):
            for j in range(n):
                if i == j or c[i] == 0 or d[j] == 0:
                    continue
                t = c[i] * d[j] * sig(sigma, i, j) * float(np.linalg.norm(np.cross(us[i], us[j]))) * (rs[i] + rs[j])
                tot += t
                absum += abs(t)
        if absum > 0:
            ires = max(ires, abs(tot) / absum)
    return {"props": props, "kernel_residual": kres, "identity_residual": ires, "kappa_mismatches": mism}


def geometry_phase(seed, n5_target, n6_target, budget_s, teeth_samples=2000):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    st = {"seed": seed, "n5_found": 0, "n5_tries": 0, "n6_found": 0, "n6_tries": 0, "violations": 0,
          "violation_examples": [], "max_kernel_residual": 0.0, "max_identity_residual": 0.0,
          "kappa_mismatches": 0, "max_touch_residual": 0.0, "radius_ratio_max": 0.0}

    def take(fam):
        rep = family_report(fam)
        st["max_kernel_residual"] = max(st["max_kernel_residual"], rep["kernel_residual"])
        st["max_identity_residual"] = max(st["max_identity_residual"], rep["identity_residual"])
        st["kappa_mismatches"] += rep["kappa_mismatches"]
        st["max_touch_residual"] = max(st["max_touch_residual"], fam["touch_residual"])
        st["radius_ratio_max"] = max(st["radius_ratio_max"], float(fam["rs"].max() / fam["rs"].min()))
        if not all(rep["props"].values()):
            st["violations"] += 1
            if len(st["violation_examples"]) < 5:
                st["violation_examples"].append({
                    "n": fam["n"], "props": rep["props"],
                    "u": [list(map(float, u)) for u in fam["us"]],
                    "p": [list(map(float, p)) for p in fam["ps"]],
                    "r": list(map(float, fam["rs"]))})

    while st["n5_found"] < n5_target and time.time() - t0 < budget_s / 2:
        st["n5_tries"] += 1
        fam = family5(rng)
        if fam is not None:
            st["n5_found"] += 1
            take(fam)
    while st["n6_found"] < n6_target and time.time() - t0 < budget_s:
        st["n6_tries"] += 1
        for fam in family6(rng):
            st["n6_found"] += 1
            take(fam)
    # Teeth: random sign patterns (chi from random directions, sigma uniform).
    for n in (5, 6):
        c = {"samples": 0, "P1": 0, "P1_P2": 0, "P1_P2_notP3star": 0}
        for _ in range(teeth_samples):
            us = [rand_unit(rng) for _ in range(n)]
            chi = chi_from_dirs(us)
            sigma = {pr: int(rng.choice([-1, 1])) for pr in itertools.combinations(range(n), 2)}
            pr = check(sigma, chi, n)
            c["samples"] += 1
            if pr["P1"]:
                c["P1"] += 1
                if pr["P2"]:
                    c["P1_P2"] += 1
                    if not pr["P3star"]:
                        c["P1_P2_notP3star"] += 1
        st["teeth_n%d" % n] = c
    st["seconds"] = round(time.time() - t0, 1)
    return st


# ---------------------------------------------------------------------------
# The real nine-cylinder configuration (J. Black's 120-digit Krawczyk centre for
# AlphaEvolve's c_9, gist cc3e646a448bcfff737a5f25acc20855; per cylinder p(3), u(3), r).
# ---------------------------------------------------------------------------
NINE_URL = "https://gist.githubusercontent.com/jblack874/cc3e646a448bcfff737a5f25acc20855/raw"


def load_nine_text(data_dir):
    if data_dir and os.path.isdir(data_dir):
        for root, _, files in os.walk(data_dir):
            for fn in files:
                try:
                    with open(os.path.join(root, fn)) as fh:
                        t = fh.read()
                except Exception:
                    continue
                if '"x"' in t and '"keep"' in t:
                    return t
    return urllib.request.urlopen(NINE_URL, timeout=60).read().decode()


def nine_check(data_dir, dps=110):
    import mpmath as mp
    mp.mp.dps = dps
    d = json.loads(load_nine_text(data_dir), parse_float=str)
    xs = d["x"]
    if len(xs) != 63:
        raise ValueError("expected 63 numbers, got %d" % len(xs))
    n = 9
    P, U, R = [], [], []
    for i in range(n):
        blk = [mp.mpf(str(v)) for v in xs[7 * i: 7 * i + 7]]
        P.append(blk[0:3])
        u = blk[3:6]
        nu = mp.sqrt(sum(x * x for x in u))
        U.append([x / nu for x in u])
        R.append(blk[6])

    def cross(a, b):
        return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b))

    sigma, chi = {}, {}
    worst, min_kl, min_det = mp.mpf(0), mp.inf, mp.inf
    for i, j in itertools.combinations(range(n), 2):
        c = cross(U[i], U[j])
        nc = mp.sqrt(dot(c, c))
        kl = dot([P[i][k] - P[j][k] for k in range(3)], c)
        worst = max(worst, abs(abs(kl) / nc - (R[i] + R[j])))
        min_kl = min(min_kl, abs(kl))
        sigma[(i, j)] = 1 if kl > 0 else -1
    for a, b, c in itertools.combinations(range(n), 3):
        dd = dot(U[a], cross(U[b], U[c]))
        min_det = min(min_det, abs(dd))
        chi[(a, b, c)] = 1 if dd > 0 else -1
    props = check(sigma, chi, n)
    out = {"source": NINE_URL, "digits": dps, "props": props,
           "max_abs_touch_residual": mp.nstr(worst, 5), "min_abs_Kl_unit": mp.nstr(min_kl, 5),
           "min_abs_det_unit": mp.nstr(min_det, 5), "radii": [mp.nstr(x, 8) for x in R],
           "sigma": {"%d,%d" % k: v for k, v in sigma.items()},
           "chi": {"%d,%d,%d" % k: v for k, v in chi.items()}}
    out["ok"] = bool(all(props.values()) and worst < mp.mpf("1e-60") and min_kl > mp.mpf("1e-8")
                     and min_det > mp.mpf("1e-8"))
    return out


# ---------------------------------------------------------------------------
# CNF, streamed to disk.  Variable true = sign +1.
# ---------------------------------------------------------------------------


class Dimacs:
    def __init__(self, n, body_path):
        self.n = n
        self.nv = 0
        self.ncl = 0
        self.body_path = body_path
        self.body = open(body_path, "w")
        self.s = {}
        self.x = {}
        for pr in itertools.combinations(range(n), 2):
            self.nv += 1
            self.s[pr] = self.nv
        for tr in itertools.combinations(range(n), 3):
            self.nv += 1
            self.x[tr] = self.nv
        self.par = {}
        self.n_witness = 0

    def new(self):
        self.nv += 1
        return self.nv

    def add(self, lits):
        self.body.write(" ".join(map(str, lits)) + " 0\n")
        self.ncl += 1

    def sv(self, i, j):
        return self.s[(i, j) if i < j else (j, i)]

    def parity_lit(self, vs, target):
        """Literal true iff the product of the +/-1 values of the variables vs equals target."""
        odd = set()
        for v in vs:
            odd ^= {v}
        S = tuple(sorted(odd))
        if len(S) == 1:
            v = S[0]
        elif len(S) == 3:
            v = self.par.get(S)
            if v is None:
                v = self.new()
                self.par[S] = v
                for bits in itertools.product((True, False), repeat=3):
                    prod = 1
                    for b in bits:
                        prod *= 1 if b else -1
                    self.add([(-S[k] if bits[k] else S[k]) for k in range(3)] + [v if prod == 1 else -v])
        else:
            raise AssertionError("unexpected parity support %r" % (S,))
        return v if target == 1 else -v

    def eps_lit(self, C, D, i, j, g):
        """Literal for sigma_ij * kappa^C_i * kappa^D_j == g."""
        pc, pd = C.index(i), D.index(j)
        xc = self.x[tuple(q for q in C if q != i)]
        xd = self.x[tuple(q for q in D if q != j)]
        target = g * (1 if (pc + pd) % 2 == 0 else -1)
        return self.parity_lit([self.sv(i, j), xc, xd], target)

    def add_corollary(self, I, J):
        dirs = [(I, J)] if I == J else [(I, J), (J, I)]
        for g in (1, -1):
            big = []
            for C, D in dirs:
                for j in D:
                    cand = [i for i in C if i != j]
                    lit = {i: self.eps_lit(C, D, i, j, g) for i in cand}
                    for i1, i2 in itertools.combinations(cand, 2):
                        w = self.new()
                        self.n_witness += 1
                        self.add([-w, lit[i1]])
                        self.add([-w, lit[i2]])
                        big.append(w)
            self.add(big)

    def add_p1(self):
        n = self.n
        for a in range(n):
            others = [v for v in range(n) if v != a]
            for v1, v2, v3, v4 in itertools.combinations(others, 4):
                trip = [(a, v1, v2), (a, v3, v4), (a, v1, v3), (a, v2, v4), (a, v1, v4), (a, v2, v3)]
                vars_ = [self.x[tuple(sorted(t))] for t in trip]
                sgs = [perm_parity(t) for t in trip]
                for bits in itertools.product((1, -1), repeat=6):
                    val = [bits[k] * sgs[k] for k in range(6)]
                    t1, t2, t3 = val[0] * val[1], -val[2] * val[3], val[4] * val[5]
                    if t1 == t2 == t3:
                        self.add([(-vars_[k] if bits[k] == 1 else vars_[k]) for k in range(6)])

    def add_p2(self):
        for Q in itertools.combinations(range(self.n), 4):
            self.add_corollary(Q, Q)

    def add_p3star(self):
        quads = list(itertools.combinations(range(self.n), 4))
        for I, J in itertools.combinations(quads, 2):
            self.add_corollary(I, J)

    def add_gauge(self):
        for i in range(self.n - 1):
            self.add([self.sv(i, self.n - 1)])

    def finish(self, path):
        self.body.close()
        with open(path, "w") as out:
            out.write("p cnf %d %d\n" % (self.nv, self.ncl))
            with open(self.body_path) as b:
                shutil.copyfileobj(b, out, 1 << 20)
        os.remove(self.body_path)


def build_cnf(n, props, path):
    enc = Dimacs(n, path + ".body")
    for p in props:
        {"P1": enc.add_p1, "P2": enc.add_p2, "P3s": enc.add_p3star}[p]()
    enc.add_gauge()
    enc.finish(path)
    return {"vars": enc.nv, "clauses": enc.ncl, "parity_vars": len(enc.par), "witness_vars": enc.n_witness,
            "s": enc.s, "x": enc.x}


def decode(pos, meta):
    sigma = {pr: (1 if v in pos else -1) for pr, v in meta["s"].items()}
    chi = {tr: (1 if v in pos else -1) for tr, v in meta["x"].items()}
    return sigma, chi


def assumptions(sigma, chi, meta):
    return ([v if sigma[pr] == 1 else -v for pr, v in meta["s"].items()]
            + [v if chi[tr] == 1 else -v for tr, v in meta["x"].items()])


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Solvers
# ---------------------------------------------------------------------------


def ensure_tools(tools):
    cad = os.path.join(tools, "cadical-bin")
    drat = os.path.join(tools, "drat-trim-bin")
    if not (os.path.exists(cad) and os.path.exists(drat)):
        try:
            subprocess.run(["bash", os.path.join(HERE, "build_tools.sh"), tools], timeout=1800,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except Exception:
            pass
    info = {"cadical": cad if os.path.exists(cad) else None, "drat_trim": drat if os.path.exists(drat) else None}
    for k in ("cadical-commit.txt", "drat-commit.txt", "build-status.txt"):
        p = os.path.join(tools, k)
        if os.path.exists(p):
            with open(p) as f:
                info[k] = f.read().strip()
    return info


def run_cadical(binary, cnf, limit):
    """Returns (status, positive-literal set or None, seconds, log tail)."""
    def go(cmd, wall):
        t0 = time.time()
        try:
            p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=wall)
            return p.returncode, p.stdout, time.time() - t0
        except subprocess.TimeoutExpired:
            return None, "", time.time() - t0

    rc, out, dt = go([binary, "-t", str(int(limit)), cnf], limit + 900)
    if rc not in (None, 0, 10, 20) and dt < 5:
        rc, out, dt = go([binary, cnf], limit)
    lines = out.splitlines()
    tail = "\n".join([ln for ln in lines if not ln.startswith("v ")][-60:])
    if rc == 10 or any(ln.strip() == "s SATISFIABLE" for ln in lines):
        pos = set()
        for ln in lines:
            if ln.startswith("v "):
                for t in ln[2:].split():
                    v = int(t)
                    if v > 0:
                        pos.add(v)
        return "SAT", pos, dt, tail
    if rc == 20 or any(ln.strip() == "s UNSATISFIABLE" for ln in lines):
        return "UNSAT", None, dt, tail
    return ("TIMEOUT" if rc in (None, 0) else "ERROR_rc%s" % rc), None, dt, tail


def run_pysat(cnf, limit):
    from pysat.formula import CNF
    from pysat.solvers import Solver
    f = CNF(from_file=cnf)
    t0 = time.time()
    with Solver(name="minisat22", bootstrap_with=f.clauses) as s:
        timer = threading.Timer(limit, s.interrupt)
        timer.start()
        try:
            res = s.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()
        dt = time.time() - t0
        if res is None:
            return "TIMEOUT", None, dt, ""
        if res:
            return "SAT", {l for l in s.get_model() if l > 0}, dt, ""
        return "UNSAT", None, dt, ""


def proof_and_check(tools, cnf, limit, workdir, out_dir, max_proof_bytes=20 * 10**9, max_check_bytes=3 * 10**9):
    res = {"proof": None}
    proof = os.path.join(workdir, "p3star_n10.drat")
    t0 = time.time()
    p = subprocess.Popen([tools["cadical"], "-q", "-t", str(int(limit)), cnf, proof],
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    killed = None
    while p.poll() is None:
        time.sleep(15)
        if os.path.exists(proof) and os.path.getsize(proof) > max_proof_bytes:
            p.kill()
            killed = "proof_too_big"
        elif time.time() - t0 > limit + 900:
            p.kill()
            killed = "wall_time"
    p.wait()
    size = os.path.getsize(proof) if os.path.exists(proof) else 0
    res.update({"proof_run_rc": p.returncode, "proof_run_seconds": round(time.time() - t0, 1),
                "proof_bytes": size, "proof_killed": killed})
    if p.returncode != 20 or killed or size == 0:
        res["proof"] = "NOT_PRODUCED"
        return res
    if not tools.get("drat_trim"):
        res["proof"] = "NO_CHECKER"
        return res
    if size > max_check_bytes:
        res["proof"] = "TOO_BIG_TO_CHECK"
        return res
    t1 = time.time()
    try:
        q = subprocess.run([tools["drat_trim"], cnf, proof, "-t", str(int(limit))], stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True, timeout=limit + 900)
        out = q.stdout
    except subprocess.TimeoutExpired:
        out = "WALL_TIMEOUT"
    res["check_seconds"] = round(time.time() - t1, 1)
    res["check_tail"] = "\n".join(out.splitlines()[-15:])
    if any(ln.strip() == "s VERIFIED" for ln in out.splitlines()):
        res["proof"] = "VERIFIED"
    elif any(ln.strip() == "s NOT VERIFIED" for ln in out.splitlines()):
        res["proof"] = "NOT_VERIFIED"
    else:
        res["proof"] = "CHECK_UNFINISHED"
    if size <= 50 * 10**6:
        shutil.copy2(proof, os.path.join(out_dir, "proof_p3star_n10.drat"))
    return res


# ---------------------------------------------------------------------------
# Frozen plan (PREREGISTRATION.md)
# ---------------------------------------------------------------------------
PLAN = [
    # name, n, props, time limit (s), expected / role
    ("part1_n10", 10, ["P1", "P2"], 1800, "control: SAT (paper Part 1)"),
    ("p3star_n9", 9, ["P1", "P2", "P3s"], 1800, "control: SAT (nine exist)"),
    ("part1_n11", 11, ["P1", "P2"], 7200, "control: UNSAT (paper Part 1)"),
    ("p3star_n10", 10, ["P1", "P2", "P3s"], 10800, "TEST"),
]
MODEL_NEEDS = {"part1_n10": ("P1", "P2"), "p3star_n9": ("P1", "P2", "P3star"),
               "p3star_n10": ("P1", "P2", "P3star")}


def verdict(R):
    geo = R.get("geometry") or {}
    nine = R.get("nine") or {}
    inst = R.get("instances") or {}

    def model_ok(name):
        row = inst.get(name, {})
        mc = row.get("model_check") or {}
        return row.get("status") == "SAT" and all(mc.get(k) for k in MODEL_NEEDS[name]) and row.get("gauge_ok", False)

    g = {
        "geometry_n5_at_least_200": geo.get("n5_found", 0) >= 200,
        "geometry_n6_at_least_20": geo.get("n6_found", 0) >= 20,
        "geometry_no_violation": geo.get("violations", 1) == 0,
        "geometry_identities": (geo.get("max_kernel_residual", 1.0) < 1e-9
                                and geo.get("max_identity_residual", 1.0) < 1e-9
                                and geo.get("kappa_mismatches", 1) == 0),
        "nine_config_ok": bool(nine.get("ok")),
        "part1_n10_sat": model_ok("part1_n10"),
        "p3star_n9_sat": model_ok("p3star_n9"),
        "part1_n11_unsat": inst.get("part1_n11", {}).get("status") == "UNSAT",
    }
    validated = all(g.values())
    t = inst.get("p3star_n10", {})
    st = t.get("status")
    if st == "SAT" and not model_ok("p3star_n10"):
        validated = False
        g["p3star_n10_model_passes_checker"] = False
    if not validated:
        v = "CHECK_UNVALIDATED"
    elif st == "UNSAT":
        v = "CHECK_UNSAT_DRAT_VERIFIED" if (t.get("proof") or {}).get("proof") == "VERIFIED" else "CHECK_UNSAT_UNVERIFIED"
    elif st == "SAT":
        v = "CHECK_SAT"
    else:
        v = "CHECK_UNDECIDED"
    return {"verdict": v, "validated": validated, "gates": g,
            "note": "Confirmation run for cylsigns (cyl10-signs). A ten-point exclusion is a candidate theorem only "
                    "if both implementations agree, the DRAT proof verifies, and the derivation is re-read; "
                    "if the two implementations disagree, neither result stands."}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--tools", default="/tmp/mv2tools")
    ap.add_argument("--work", default="/tmp/mv2cnf")
    ap.add_argument("--only", default="", help="comma list of plan names (tests only)")
    ap.add_argument("--scale", type=float, default=1.0, help="multiplies time limits (tests only)")
    ap.add_argument("--geom-scale", type=float, default=1.0, help="multiplies geometry targets (tests only)")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    os.makedirs(a.work, exist_ok=True)
    R = {"started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "python": sys.version}
    path = os.path.join(a.out_dir, "check_results.json")

    def save():
        with open(path, "w") as f:
            json.dump(R, f, indent=1, default=str)

    R["tools"] = tools = ensure_tools(a.tools)
    print("tools", json.dumps(tools), flush=True)
    save()

    gs = a.geom_scale
    R["geometry"] = geometry_phase(20261212, int(300 * gs), int(40 * gs), 1200 * gs, int(2000 * gs))
    print("geometry", json.dumps({k: v for k, v in R["geometry"].items() if k != "violation_examples"}), flush=True)
    save()

    try:
        R["nine"] = nine_check(a.data_dir)
        print("nine", json.dumps({k: R["nine"][k] for k in ("ok", "props", "max_abs_touch_residual",
                                                           "min_abs_Kl_unit", "min_abs_det_unit")}), flush=True)
    except Exception as exc:
        R["nine"] = {"ok": False, "error": repr(exc)}
        print("nine FAILED", repr(exc), flush=True)
    save()

    only = [s for s in a.only.split(",") if s]
    R["instances"] = {}
    models = {}
    for name, n, props, limit, role in PLAN:
        if only and name not in only:
            continue
        lim = limit * a.scale
        cnf = os.path.join(a.work, name + ".cnf")
        t0 = time.time()
        meta = build_cnf(n, props, cnf)
        row = {"n": n, "props": props, "role": role, "time_limit": lim, "vars": meta["vars"],
               "clauses": meta["clauses"], "parity_vars": meta["parity_vars"],
               "witness_vars": meta["witness_vars"], "build_seconds": round(time.time() - t0, 1),
               "cnf_sha256": sha256(cnf), "cnf_bytes": os.path.getsize(cnf)}
        if tools.get("cadical"):
            row["solver"] = "cadical"
            st, pos, dt, tail = run_cadical(tools["cadical"], cnf, lim)
            with open(os.path.join(a.out_dir, "cadical_%s.log" % name), "w") as f:
                f.write(tail)
        else:
            try:
                row["solver"] = "pysat-minisat22 (fallback)"
                st, pos, dt, tail = run_pysat(cnf, lim)
            except Exception as exc:
                row["solver"] = "none"
                st, pos, dt = "SOLVER_UNAVAILABLE", None, 0.0
                row["solver_error"] = repr(exc)
        row["status"], row["solve_seconds"] = st, round(dt, 1)
        if pos is not None:
            sg, ch = decode(pos, meta)
            row["model_check"] = check(sg, ch, n)
            row["gauge_ok"] = all(sg[(i, n - 1)] == 1 for i in range(n - 1))
            models[name] = {"sigma": {"%d,%d" % k: v for k, v in sg.items()},
                            "chi": {"%d,%d,%d" % k: v for k, v in ch.items()}}
        if name == "p3star_n10" and st == "UNSAT" and tools.get("cadical"):
            row["proof"] = proof_and_check(tools, cnf, lim, a.work, a.out_dir)
        R["instances"][name] = row
        print(name, st, "vars", meta["vars"], "clauses", meta["clauses"], "solve_s", round(dt, 1),
              "check", json.dumps(row.get("model_check")), flush=True)
        for junk in (cnf, os.path.join(a.work, "p3star_n10.drat")):
            try:
                os.remove(junk)
            except OSError:
                pass
        save()
        with open(os.path.join(a.out_dir, "check_models.json"), "w") as f:
            json.dump(models, f)

    R["verdict"] = verdict(R)
    R["finished"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    save()
    print("VERDICT", R["verdict"]["verdict"], "validated", R["verdict"]["validated"], flush=True)


if __name__ == "__main__":
    main()
