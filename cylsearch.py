# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
"""Numerical search for n mutually touching infinite circular cylinders.

Question 1.3 of Kitamura, Liu, Matic, Radoicic & Spomer (arXiv:2610.26940):
is there a configuration of ten infinite circular cylinders, of arbitrary
radii, that touch pairwise?  Frozen plan: PREREGISTRATION.md.

A cylinder is a line (point p, direction u) and a radius r.  Two cylinders
with non-parallel axes touch when dist(axis_i, axis_j) = r_i + r_j.

v2 (2026-12-09): BLAS thread limits set before NumPy is imported, pool
chunksize 1, progress lines.  Method, constants and verdict rule unchanged
(see GRADING-2026-12-09-cyl10-search-v1.md).
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
from multiprocessing import Pool  # noqa: E402

import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

# ---- frozen constants (PREREGISTRATION.md, section 3) ----
P_BOX = 100.0          # |coordinate of p| <= P_BOX during optimisation
R_MIN, R_MAX = 0.01, 100.0
TOL_SOLUTION = 1e-10   # max |pair residual| for a solution
MIN_SIN = 1e-3         # smallest allowed sine of the angle between two axes
MAX_RATIO = 1e3        # largest allowed r_max / r_min
MAX_FOOT = 1e3         # largest allowed (axis distance from centroid) / median r
CASES = {
    # name: (n, equal_radii, starts, wall-clock budget in seconds, role)
    "n7_equal": (7, True, 2000, 600, "positive control"),
    "n9_free": (9, False, 6000, 1500, "positive control"),
    "n8_equal": (8, True, 20000, 2400, "negative control"),
    "n10_free": (10, False, 60000, 7200, "test"),
}
CASE_ID = {"n7_equal": 1, "n9_free": 2, "n8_equal": 3, "n10_free": 4}


def pair_index(n):
    return np.triu_indices(n, k=1)


def unpack(x, n, equal):
    p = x[: 3 * n].reshape(n, 3)
    u = x[3 * n: 6 * n].reshape(n, 3)
    norm = np.linalg.norm(u, axis=1)
    u = u / norm[:, None]
    if equal:
        r = np.ones(n)
    else:
        r = np.exp(x[6 * n: 7 * n])
    return p, u, r


def axis_distances(p, u, ii, jj):
    """Distances between lines i and j, and the sine of the angle between them."""
    c = np.cross(u[ii], u[jj])
    s = np.linalg.norm(c, axis=1)
    kl = np.einsum("ij,ij->i", p[ii] - p[jj], c)
    d = np.abs(kl) / np.maximum(s, 1e-300)
    return d, s


def residuals(x, n, equal, ii, jj):
    p, u, r = unpack(x, n, equal)
    d, _ = axis_distances(p, u, ii, jj)
    return d - (r[ii] + r[jj])


def random_start(rng, n, equal):
    p = rng.normal(0.0, rng.uniform(0.5, 4.0), size=(n, 3))
    u = rng.normal(size=(n, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    parts = [p.ravel(), u.ravel()]
    if not equal:
        parts.append(rng.uniform(math.log(0.1), math.log(3.0), size=n))
    return np.concatenate(parts)


def bounds(n, equal):
    lo = [-P_BOX] * (3 * n) + [-2.0] * (3 * n)
    hi = [P_BOX] * (3 * n) + [2.0] * (3 * n)
    if not equal:
        lo += [math.log(R_MIN)] * n
        hi += [math.log(R_MAX)] * n
    return np.array(lo), np.array(hi)


def describe(x, n, equal, ii, jj):
    """Residual size and the frozen non-degeneracy measures of a configuration."""
    p, u, r = unpack(x, n, equal)
    d, s = axis_distances(p, u, ii, jj)
    res = d - (r[ii] + r[jj])
    foot = p - np.einsum("ij,ij->i", p, u)[:, None] * u   # point of each axis nearest the origin
    centre = foot.mean(axis=0)
    rel = foot - centre
    rel = rel - np.einsum("ij,ij->i", rel, u)[:, None] * u
    far = float(np.max(np.linalg.norm(rel, axis=1)) / np.median(r))
    ratio = float(r.max() / r.min())
    min_sin = float(s.min())
    unorm = np.linalg.norm(x[3 * n: 6 * n].reshape(n, 3), axis=1)
    ok = (min_sin >= MIN_SIN and ratio <= MAX_RATIO and far <= MAX_FOOT
          and r.min() > R_MIN * 1.0001 and r.max() < R_MAX * 0.9999
          and float(np.abs(p).max()) < P_BOX * 0.9999
          and float(unorm.min()) > 1e-3)
    return {
        "max_abs_residual": float(np.max(np.abs(res))),
        "rms_residual": float(np.sqrt(np.mean(res ** 2))),
        "min_sin": min_sin,
        "radius_ratio": ratio,
        "far": far,
        "nondegenerate": bool(ok),
    }


def solve_one(args):
    name, k = args
    n, equal, _, _, _ = CASES[name]
    ii, jj = pair_index(n)
    rng = np.random.default_rng(CASE_ID[name] * 10_000_000 + k)
    x0 = random_start(rng, n, equal)
    lo, hi = bounds(n, equal)
    try:
        sol = least_squares(residuals, x0, args=(n, equal, ii, jj), bounds=(lo, hi),
                            method="trf", jac="2-point", ftol=1e-15, xtol=1e-15,
                            gtol=1e-15, max_nfev=400)
        x = sol.x
        info = describe(x, n, equal, ii, jj)
        if info["max_abs_residual"] < 1e-5:
            # polish with a more accurate Jacobian
            sol = least_squares(residuals, x, args=(n, equal, ii, jj), bounds=(lo, hi),
                                method="trf", jac="3-point", ftol=1e-15, xtol=1e-15,
                                gtol=1e-15, max_nfev=400)
            x = sol.x
            info = describe(x, n, equal, ii, jj)
    except Exception as exc:  # a failed start is recorded, never hidden
        return {"k": k, "error": repr(exc)[:200]}
    info["k"] = k
    info["x"] = [float(v) for v in x]
    return info


def summarise(name, rows, elapsed, finished_all):
    n, equal, starts, budget, role = CASES[name]
    good = [r for r in rows if "error" not in r]
    nondeg = [r for r in good if r["nondegenerate"]]
    sols = [r for r in nondeg if r["max_abs_residual"] < TOL_SOLUTION]
    vals = sorted(r["max_abs_residual"] for r in nondeg)
    q = {}
    if vals:
        arr = np.array(vals)
        for lab, f in (("min", 0.0), ("p01", 0.01), ("p10", 0.1), ("p50", 0.5), ("p90", 0.9)):
            q[lab] = float(np.quantile(arr, f))
    best = sorted(nondeg, key=lambda r: r["max_abs_residual"])[:20]
    return {
        "case": name, "n": n, "equal_radii": equal, "role": role,
        "unknowns_mod_similarity": (4 * n - 6) if equal else (5 * n - 7),
        "equations": n * (n - 1) // 2,
        "starts_planned": starts, "starts_done": len(rows),
        "starts_errored": len(rows) - len(good),
        "starts_nondegenerate": len(nondeg),
        "solutions_found": len(sols),
        "solution_rate": (len(sols) / len(rows)) if rows else 0.0,
        "nondegenerate_max_abs_residual_quantiles": q,
        "finished_all_starts": bool(finished_all),
        "seconds": round(elapsed, 1), "budget_seconds": budget,
        "best": best,
    }


def run_case(name, workers, out_dir, scale):
    n, equal, starts, budget, _ = CASES[name]
    starts = max(8, int(starts * scale))
    budget = budget * scale
    t0 = time.time()
    rows = []
    finished = True
    with Pool(workers) as pool:
        it = pool.imap_unordered(solve_one, ((name, k) for k in range(starts)), chunksize=1)
        for row in it:
            rows.append(row)
            if len(rows) % 500 == 0:
                print("  %s %d starts %.0f s" % (name, len(rows), time.time() - t0), flush=True)
            if time.time() - t0 > budget:
                finished = False
                pool.terminate()
                break
    rows.sort(key=lambda r: r["k"])
    summ = summarise(name, rows, time.time() - t0, finished)
    slim = [{k: v for k, v in r.items() if k != "x"} for r in rows]
    with open(os.path.join(out_dir, "starts_%s.json" % name), "w") as f:
        json.dump(slim, f)
    with open(os.path.join(out_dir, "summary_%s.json" % name), "w") as f:
        json.dump(summ, f, indent=1)
    return summ


def verdict(summaries):
    """The frozen rule of PREREGISTRATION.md, section 4."""
    s7, s9, s8, s10 = (summaries[k] for k in ("n7_equal", "n9_free", "n8_equal", "n10_free"))
    gates = {
        "n7_equal_found": s7["solutions_found"] >= 1,
        "n9_free_found": s9["solutions_found"] >= 1,
        "n8_equal_none": s8["solutions_found"] == 0,
        "n10_enough_starts": s10["starts_done"] >= 10000,
        "controls_enough_starts": s7["starts_done"] >= 200 and s9["starts_done"] >= 500
        and s8["starts_done"] >= 2000,
    }
    validated = all(gates.values())
    if s10["solutions_found"] >= 1:
        v = "CANDIDATE_FOUND" if gates["n8_equal_none"] else "CANDIDATE_UNTRUSTED"
    elif validated:
        v = "NONE_FOUND"
    else:
        v = "SEARCH_UNVALIDATED"
    return {"verdict": v, "validated": validated, "gates": gates}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--scale", type=float, default=1.0,
                    help="multiplies starts and budgets (tests only; the frozen run uses 1)")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    summaries = {}
    for name in ("n7_equal", "n9_free", "n8_equal", "n10_free"):
        summaries[name] = run_case(name, a.workers, a.out_dir, a.scale)
        s = summaries[name]
        print(name, "starts", s["starts_done"], "solutions", s["solutions_found"],
              "min residual", s["nondegenerate_max_abs_residual_quantiles"].get("min"),
              "seconds", s["seconds"], flush=True)
    out = verdict(summaries)
    out["scale"] = a.scale
    out["cases"] = {k: {kk: vv for kk, vv in v.items() if kk != "best"} for k, v in summaries.items()}
    with open(os.path.join(a.out_dir, "results.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("VERDICT", out["verdict"], "validated", out["validated"], flush=True)


if __name__ == "__main__":
    main()
