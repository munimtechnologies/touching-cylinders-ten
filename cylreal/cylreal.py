# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
"""Can the sign patterns that survive the sign constraints be realised?

Kitamura, Liu, Matic, Radoicic & Spomer (arXiv:2610.26940v3) attach to a family
of oriented cylinder axes the signs
    sigma_ij = sgn (p_i - p_j).(u_i x u_j),   chi(a,b,c) = sgn det[u_a u_b u_c].
cylsigns/ and cylcheck/ ask whether the paper's sign constraints plus the
unused arbitrary-radius constraint P3* leave any pattern on ten points.  If one
survives (SAT), sign reasoning of that kind cannot exclude ten (see
NOTE-2026-12-12-saturation.md: P2 + P3* already hold every sign consequence of
Corollary 3.4(b)), and the question moves to magnitudes.  This file takes the
surviving patterns and climbs three rungs, each with an exact certificate when
it succeeds:

  1. chi: find integer directions U with sgn det = chi on every triple
     (exact integer check);
  2. lines: for such U, find positions p with sgn (p_i - p_j).(u_i x u_j) = sigma
     (an LP; exact rational check);
  3. touching: from those lines, least squares on the 45 touching equations
     (p_i - p_j).n_ij = sigma_ij (r_i + r_j), n_ij = unit(u_i x u_j), r > 0.

Rungs 1-2 failing is not a proof of anything (search failure); rung 3 finding
a residual below 1e-10 is a candidate ten that needs high-precision refinement
and an independent check.  Frozen plan: PREREGISTRATION.md.
"""
import argparse
import itertools
import json
import os
import time
import urllib.request
from fractions import Fraction

import numpy as np

NINE_URL = "https://gist.githubusercontent.com/jblack874/cc3e646a448bcfff737a5f25acc20855/raw"


# ---------------------------------------------------------------------------
# patterns
# ---------------------------------------------------------------------------
def parse_pattern(d):
    """d: {"sigma": {"i,j": +-1}, "chi": {"a,b,c": +-1}} -> (n, sigma, chi)."""
    sigma = {tuple(int(x) for x in k.split(",")): int(v) for k, v in d["sigma"].items()}
    chi = {tuple(int(x) for x in k.split(",")): int(v) for k, v in d["chi"].items()}
    n = 1 + max(max(k) for k in sigma)
    if len(sigma) != n * (n - 1) // 2 or len(chi) != n * (n - 1) * (n - 2) // 6:
        raise ValueError("incomplete pattern for n=%d" % n)
    return n, sigma, chi


def pattern_from_config(U, P):
    """Signs of a configuration (floats or exact numbers), cylsigns convention."""
    n = len(U)
    sigma, chi = {}, {}
    for i, j in itertools.combinations(range(n), 2):
        cr = cross(U[i], U[j])
        v = sum((P[i][t] - P[j][t]) * cr[t] for t in range(3))
        sigma[(i, j)] = 1 if v > 0 else -1
    for a, b, c in itertools.combinations(range(n), 3):
        chi[(a, b, c)] = 1 if det3(U[a], U[b], U[c]) > 0 else -1
    return sigma, chi


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def det3(a, b, c):
    bc = cross(b, c)
    return a[0] * bc[0] + a[1] * bc[1] + a[2] * bc[2]


# ---------------------------------------------------------------------------
# rung 1: realise chi with integer directions
# ---------------------------------------------------------------------------
def exact_chi_ok(Ui, chi):
    for (a, b, c), s in chi.items():
        d = det3(Ui[a], Ui[b], Ui[c])
        if d == 0 or (d > 0) != (s > 0):
            return False
    return True


def integerize(X, scale=10 ** 6):
    return [tuple(int(round(float(v) * scale)) for v in row) for row in X]


def _chi_loss(n, T, s, beta, delta, mu):
    from scipy.special import expit

    def f(x):
        X = x.reshape(n, 3)
        nr = np.linalg.norm(X, axis=1)
        nr = np.where(nr < 1e-12, 1e-12, nr)
        Y = X / nr[:, None]
        a, b, c = Y[T[:, 0]], Y[T[:, 1]], Y[T[:, 2]]
        bc, ca, ab = np.cross(b, c), np.cross(c, a), np.cross(a, b)
        dn = np.einsum("ij,ij->i", a, bc)
        z = beta * (delta - s * dn)
        L = float(np.sum(np.logaddexp(0.0, z))) / beta
        w = -s * expit(z)
        GY = np.zeros_like(Y)
        np.add.at(GY, T[:, 0], w[:, None] * bc)
        np.add.at(GY, T[:, 1], w[:, None] * ca)
        np.add.at(GY, T[:, 2], w[:, None] * ab)
        GX = (GY - np.sum(GY * Y, axis=1, keepdims=True) * Y) / nr[:, None]
        L += mu * float(np.sum((nr ** 2 - 1.0) ** 2))
        GX += (4.0 * mu * (nr ** 2 - 1.0))[:, None] * X
        return L, GX.ravel()
    return f


def realize_chi(chi, n, rng, tries=20, deadline=None, beta=40.0, delta=0.1):
    """Returns (integer directions or None, tries used)."""
    from scipy.optimize import minimize
    T = np.array(sorted(chi))
    s = np.array([chi[tuple(t)] for t in T], dtype=float)
    f = _chi_loss(n, T, s, beta, delta, 0.01)
    for t in range(tries):
        if deadline is not None and time.time() > deadline:
            return None, t
        x0 = rng.standard_normal(3 * n)
        res = minimize(f, x0, jac=True, method="L-BFGS-B", options={"maxiter": 3000})
        X = res.x.reshape(n, 3)
        X = X / np.linalg.norm(X, axis=1, keepdims=True)
        a, b, c = X[T[:, 0]], X[T[:, 1]], X[T[:, 2]]
        dn = np.einsum("ij,ij->i", a, np.cross(b, c))
        if np.min(s * dn) > 1e-6:
            Ui = integerize(X)
            if exact_chi_ok(Ui, chi):
                return Ui, t + 1
    return None, tries


# ---------------------------------------------------------------------------
# rung 2: realise sigma with lines over given directions (LP), and a joint
# smooth fallback that also moves the directions
# ---------------------------------------------------------------------------
def unit_rows(Ui):
    U = np.array(Ui, dtype=float)
    return U / np.linalg.norm(U, axis=1, keepdims=True)


def realize_lines(sigma, Ui, n, margin=1.0, bound=1e5):
    """LP: sigma_ij (p_i - p_j).unit(u_i x u_j) >= margin.  Returns float P (n x 3)
    exactly verified (rational P rounded to 1e-6 against integer U), or None."""
    from scipy.optimize import linprog
    U = unit_rows(Ui)
    pairs = sorted(sigma)
    A = np.zeros((len(pairs), 3 * n))
    for k, (i, j) in enumerate(pairs):
        cr = np.cross(U[i], U[j])
        cr /= np.linalg.norm(cr)
        s = sigma[(i, j)]
        A[k, 3 * i:3 * i + 3] = -s * cr
        A[k, 3 * j:3 * j + 3] = s * cr
    b = -margin * np.ones(len(pairs))
    res = linprog(np.zeros(3 * n), A_ub=A, b_ub=b, bounds=[(-bound, bound)] * (3 * n), method="highs")
    if res.status != 0 or res.x is None:
        return None
    P = res.x.reshape(n, 3)
    if not exact_lines_ok(Ui, P, sigma):
        return None
    return P


def rational_rows(P, den=10 ** 6):
    return [tuple(Fraction(int(round(float(v) * den)), den) for v in row) for row in P]


def exact_lines_ok(Ui, P, sigma):
    Pq = rational_rows(P)
    for (i, j), s in sigma.items():
        cr = cross(Ui[i], Ui[j])
        v = sum((Pq[i][t] - Pq[j][t]) * cr[t] for t in range(3))
        if v == 0 or (v > 0) != (s > 0):
            return False
    return True


def joint_sign_fit(sigma, chi, n, Ui, rng, delta=0.1, beta=30.0, maxiter=2000):
    """Smooth hinge on chi and sigma together, moving directions and positions.
    Returns integer directions satisfying chi exactly, or None."""
    from scipy.optimize import minimize
    T = np.array(sorted(chi))
    sc = np.array([chi[tuple(t)] for t in T], dtype=float)
    pairs = np.array(sorted(sigma))
    ss = np.array([sigma[tuple(p)] for p in pairs], dtype=float)
    I, J = pairs[:, 0], pairs[:, 1]

    def f(x):
        X = x[:3 * n].reshape(n, 3)
        P = x[3 * n:].reshape(n, 3)
        Y = X / np.linalg.norm(X, axis=1, keepdims=True)
        dn = np.einsum("ij,ij->i", Y[T[:, 0]], np.cross(Y[T[:, 1]], Y[T[:, 2]]))
        cr = np.cross(Y[I], Y[J])
        cr /= np.linalg.norm(cr, axis=1, keepdims=True)
        dl = np.einsum("ij,ij->i", P[I] - P[J], cr)
        L = np.sum(np.logaddexp(0.0, beta * (delta - sc * dn))) / beta
        L += np.sum(np.logaddexp(0.0, beta * (delta - ss * dl))) / beta
        L += 1e-3 * np.sum(P * P) + 0.01 * np.sum((np.sum(X * X, axis=1) - 1.0) ** 2)
        return float(L)

    x0 = np.concatenate([unit_rows(Ui).ravel(), 0.5 * rng.standard_normal(3 * n)])
    res = minimize(f, x0, method="L-BFGS-B", options={"maxiter": maxiter})
    X = res.x[:3 * n].reshape(n, 3)
    X = X / np.linalg.norm(X, axis=1, keepdims=True)
    Ui2 = integerize(X)
    return Ui2 if exact_chi_ok(Ui2, chi) else None


# ---------------------------------------------------------------------------
# rung 3: touching least squares with sigma fixed
# ---------------------------------------------------------------------------
def make_residual(n, sigma):
    pairs = np.array(sorted(sigma))
    I, J = pairs[:, 0], pairs[:, 1]
    sg = np.array([sigma[tuple(p)] for p in pairs], dtype=float)

    def fun(x):
        U = x[:3 * n].reshape(n, 3)
        P = x[3 * n:6 * n].reshape(n, 3)
        rho = x[6 * n:7 * n]
        r = np.exp(rho)
        cr = np.cross(U[I], U[J])
        nc = np.linalg.norm(cr, axis=1)
        d = np.einsum("ij,ij->i", P[I] - P[J], cr) / nc
        touch = d - sg * (r[I] + r[J])
        norm = np.sum(U * U, axis=1) - 1.0
        slide = np.einsum("ij,ij->i", P, U)
        trans = P.sum(axis=0)
        return np.concatenate([touch, norm, slide, trans, [rho.mean()]])
    return fun, len(pairs)


def pack(U, P, r):
    return np.concatenate([np.asarray(U, float).ravel(), np.asarray(P, float).ravel(), np.log(np.asarray(r, float))])


def unpack(x, n):
    return x[:3 * n].reshape(n, 3), x[3 * n:6 * n].reshape(n, 3), np.exp(x[6 * n:7 * n])


def seed_from_lines(Ui, P, sigma, n):
    U = unit_rows(Ui)
    P = np.array(P, dtype=float)
    pairs = sorted(sigma)
    M = np.zeros((len(pairs), n))
    t = np.zeros(len(pairs))
    for k, (i, j) in enumerate(pairs):
        cr = np.cross(U[i], U[j])
        cr /= np.linalg.norm(cr)
        t[k] = sigma[(i, j)] * float(np.dot(P[i] - P[j], cr))
        M[k, i] = M[k, j] = 1.0
    r = np.linalg.lstsq(M, t, rcond=None)[0]
    med = float(np.median(np.abs(r))) or 1.0
    r = np.maximum(r, 0.1 * med)
    lam = float(np.exp(-np.mean(np.log(r))))
    P = P * lam
    r = r * lam
    P = P - np.sum(P * U, axis=1, keepdims=True) * U
    P = P - P.mean(axis=0)
    return pack(U, P, r)


def quality(x, n, sigma, chi=None):
    fun, m = make_residual(n, sigma)
    res = fun(x)
    U, P, r = unpack(x, n)
    Un = U / np.linalg.norm(U, axis=1, keepdims=True)
    touch = np.abs(res[:m])
    sins = [np.linalg.norm(np.cross(Un[i], Un[j])) for i, j in itertools.combinations(range(n), 2)]
    dets = [abs(float(np.dot(Un[a], np.cross(Un[b], Un[c])))) for a, b, c in itertools.combinations(range(n), 3)]
    q = {"max_rel_touch": float(touch.max() / np.mean(r)), "rms_rel_touch": float(np.sqrt(np.mean(touch ** 2)) / np.mean(r)),
         "min_sin": float(min(sins)), "min_abs_det": float(min(dets)), "r_ratio": float(r.min() / r.max())}
    if chi is not None:
        _, ch = pattern_from_config([tuple(row) for row in Un], [tuple(row) for row in P])
        q["chi_kept"] = all(ch[k] == chi[k] for k in chi)
    return q


def is_candidate(q, tol=1e-10):
    return q["max_rel_touch"] < tol and q["min_sin"] > 1e-3 and q["min_abs_det"] > 1e-3 and q["r_ratio"] > 1e-3


def touching_search(x0, n, sigma, max_nfev=3000):
    from scipy.optimize import least_squares
    fun, _ = make_residual(n, sigma)
    res = least_squares(fun, x0, method="trf", x_scale="jac", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=max_nfev)
    return res.x


# ---------------------------------------------------------------------------
# pattern driver
# ---------------------------------------------------------------------------
def search_pattern(name, n, sigma, chi, rng, budget_s, max_seeds, out_dir, log=print):
    t0 = time.time()
    t_end = t0 + budget_s
    st = {"name": name, "n": n, "chi_tries": 0, "chi_realized": 0, "lines_lp_feasible": 0, "lines_lp_infeasible": 0,
          "lines_joint_rescued": 0, "seeds": 0, "candidates": 0, "best": None, "budget_s": budget_s}
    cert = None
    best_x, best_q = None, None
    hist = []
    while time.time() < t_end and st["seeds"] < max_seeds:
        Ui, k = realize_chi(chi, n, rng, tries=10, deadline=t_end)
        st["chi_tries"] += k
        if Ui is None:
            if st["chi_realized"] == 0 and st["chi_tries"] >= 200:
                break
            continue
        st["chi_realized"] += 1
        P = realize_lines(sigma, Ui, n)
        if P is None:
            st["lines_lp_infeasible"] += 1
            Ui2 = joint_sign_fit(sigma, chi, n, Ui, rng)
            P = realize_lines(sigma, Ui2, n) if Ui2 is not None else None
            if P is None:
                if st["lines_lp_feasible"] == 0 and st["lines_lp_infeasible"] >= 300:
                    break
                continue
            st["lines_joint_rescued"] += 1
            Ui = Ui2
        else:
            st["lines_lp_feasible"] += 1
        if cert is None:
            cert = {"directions_int": [list(map(int, row)) for row in Ui],
                    "positions_rational": [[str(v) for v in row] for row in rational_rows(P)],
                    "note": "exact certificate: integer directions realise chi; rational positions realise sigma"}
            with open(os.path.join(out_dir, "certificate_%s.json" % name), "w") as f:
                json.dump(cert, f)
        x = touching_search(seed_from_lines(Ui, P, sigma, n), n, sigma)
        q = quality(x, n, sigma, chi)
        st["seeds"] += 1
        hist.append(q["max_rel_touch"])
        if best_q is None or q["max_rel_touch"] < best_q["max_rel_touch"]:
            best_x, best_q = x, q
        if is_candidate(q):
            st["candidates"] += 1
            U, Pp, r = unpack(x, n)
            with open(os.path.join(out_dir, "candidate_%s_%d.json" % (name, st["candidates"])), "w") as f:
                json.dump({"U": U.tolist(), "P": Pp.tolist(), "r": r.tolist(), "quality": q}, f)
            log("%s CANDIDATE %s" % (name, json.dumps(q)))
            if st["candidates"] >= 3:
                break
        if st["seeds"] % 25 == 0:
            log("%s seeds %d best %.3e elapsed %.0fs" % (name, st["seeds"], best_q["max_rel_touch"], time.time() - t0))
    st["elapsed_s"] = round(time.time() - t0, 1)
    st["best"] = best_q
    st["has_certificate"] = cert is not None
    if hist:
        h = np.array(hist)
        st["residual_quantiles"] = {str(p): float(np.quantile(h, p / 100)) for p in (0, 10, 50, 90)}
    if best_x is not None:
        U, Pp, r = unpack(best_x, n)
        with open(os.path.join(out_dir, "best_%s.json" % name), "w") as f:
            json.dump({"U": U.tolist(), "P": Pp.tolist(), "r": r.tolist(), "quality": best_q}, f)
    if st["chi_realized"] == 0:
        st["outcome"] = "CHI_NOT_REALIZED"
    elif st["seeds"] == 0:
        st["outcome"] = "LINES_NOT_REALIZED"
    elif st["candidates"] > 0:
        st["outcome"] = "CANDIDATE_FOUND"
    else:
        st["outcome"] = "TOUCHING_NOT_FOUND"
    return st


# ---------------------------------------------------------------------------
# control: the real nine-cylinder configuration, perturbed
# ---------------------------------------------------------------------------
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
    xs = [float(v) for v in json.loads(txt, parse_float=str)["x"]]
    if len(xs) != 63:
        raise ValueError("expected 63 numbers")
    U = np.array([xs[7 * i + 3:7 * i + 6] for i in range(9)])
    P = np.array([xs[7 * i:7 * i + 3] for i in range(9)])
    r = np.array([xs[7 * i + 6] for i in range(9)])
    return U, P, r


def normalise_config(U, P, r):
    U = U / np.linalg.norm(U, axis=1, keepdims=True)
    lam = float(np.exp(-np.mean(np.log(r))))
    P = P * lam
    r = r * lam
    P = P - np.sum(P * U, axis=1, keepdims=True) * U
    c = P.mean(axis=0)
    P = P - c
    P = P - np.sum(P * U, axis=1, keepdims=True) * U   # keep slide gauge (translation residual is tiny)
    return U, P, r


def perturbed_nine_control(U, P, r, rng, trials=5, eps=1e-3):
    n = len(U)
    sigma, chi = pattern_from_config([tuple(x) for x in U], [tuple(x) for x in P])
    U, P, r = normalise_config(U, P, r)
    q0 = quality(pack(U, P, r), n, sigma, chi)
    ok, qs = 0, []
    for _ in range(trials):
        x0 = pack(U + eps * rng.standard_normal(U.shape), P + eps * rng.standard_normal(P.shape),
                  r * np.exp(eps * rng.standard_normal(n)))
        q = quality(touching_search(x0, n, sigma), n, sigma, chi)
        qs.append(q)
        ok += is_candidate(q)
    return {"unperturbed": q0, "trials": trials, "converged": ok, "runs": qs}, sigma, chi


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", required=True, help="cylsigns out/models.json")
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--seed", type=int, default=20261212)
    ap.add_argument("--scale", type=float, default=1.0, help="multiplies budgets (tests only)")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    logf = open(os.path.join(a.out_dir, "log.txt"), "a")

    def log(msg):
        line = "[%7.0fs] %s" % (time.time() - T0, msg)
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    with open(a.models) as f:
        models = json.load(f)
    out = {"gates": {}, "controls": {}, "patterns": {}}

    # G2: perturbed real nine converges back
    try:
        U9, P9, r9 = load_nine(a.data_dir)
        c2, sig9, chi9 = perturbed_nine_control(U9, P9, r9, rng)
        out["controls"]["perturbed_nine"] = c2
        out["gates"]["G2_perturbed_nine"] = c2["converged"] >= 4 and c2["unperturbed"]["max_rel_touch"] < 1e-10
    except Exception as exc:
        out["controls"]["perturbed_nine"] = {"error": repr(exc)}
        out["gates"]["G2_perturbed_nine"] = False
        sig9 = chi9 = None
    log("G2 %s" % out["gates"]["G2_perturbed_nine"])

    # G3: the real nine's own sign pattern, solved from scratch
    if sig9 is not None:
        st = search_pattern("nine_real_pattern", 9, sig9, chi9, rng, 3600 * a.scale, 400, a.out_dir, log)
        out["controls"]["nine_real_pattern"] = st
        out["gates"]["G3_nine_from_scratch"] = st["candidates"] >= 1
    else:
        out["gates"]["G3_nine_from_scratch"] = False
    log("G3 %s" % out["gates"]["G3_nine_from_scratch"])

    plan = [("p3star_n10", 5 * 3600, 3000, "TEST"), ("p3prime_n10", 3600, 600, "secondary"),
            ("part1_n10", 3600, 600, "secondary"), ("p3star_n9", 1800, 300, "report only")]
    for name, budget, seeds, role in plan:
        if name not in models or "sigma" not in models[name] or "chi" not in models[name]:
            out["patterns"][name] = {"outcome": "NO_MODEL", "role": role}
            continue
        n, sigma, chi = parse_pattern(models[name])
        st = search_pattern(name, n, sigma, chi, rng, budget * a.scale, seeds, a.out_dir, log)
        st["role"] = role
        out["patterns"][name] = st
        log("%s %s seeds %d best %s" % (name, st["outcome"], st["seeds"], st["best"] and st["best"]["max_rel_touch"]))
        with open(os.path.join(a.out_dir, "results_partial.json"), "w") as f:
            json.dump(out, f, indent=1)

    validated = all(out["gates"].values())
    test = out["patterns"].get("p3star_n10", {}).get("outcome")
    if not validated:
        v = "UNVALIDATED"
    elif test == "CANDIDATE_FOUND":
        v = "TEN_CANDIDATE"
    elif test in ("CHI_NOT_REALIZED", "LINES_NOT_REALIZED", "TOUCHING_NOT_FOUND", "NO_MODEL"):
        v = test
    else:
        v = "UNDECIDED"
    out["verdict"] = v
    out["validated"] = validated
    out["note"] = ("Only TEN_CANDIDATE says anything positive, and it is a numerical candidate that needs high-precision "
                   "refinement and an independent check. CHI_NOT_REALIZED / LINES_NOT_REALIZED / TOUCHING_NOT_FOUND are "
                   "search failures, not proofs.")
    with open(os.path.join(a.out_dir, "results.json"), "w") as f:
        json.dump(out, f, indent=1)
    log("VERDICT %s validated %s" % (v, validated))


T0 = time.time()

if __name__ == "__main__":
    main()
