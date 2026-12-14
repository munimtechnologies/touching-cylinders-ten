#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# cylclass.py -- MV2, Munim, Inc. (mv2@munimtech.com). Written with AI agents; not yet checked by a human expert.
"""The four admissible ten-point sign classes for touching cylinders, and whether any is realised.

Kitamura, Liu, Matic, Radoicic and Spomer (arXiv:2610.26940v3) prove that at most ten circular cylinders of
arbitrary radii can touch pairwise. Their verifier (github.com/maticivan/cyl7, MIT) keeps, up to relabelling and
reorientation, the pair-sign patterns sigma for which some triple-sign pattern chi satisfies (P1) and (P2):
2, 3, 5, 10, 20, 30, 25, 4, 0 classes on 3..11 points. The four ten-point classes are not listed in the paper.

This job (pre-registered in PREREGISTRATION.md):
  1. downloads verifier.cpp at a pinned commit, adds ONE print line that dumps the kept codes on 9 and 10 points,
     compiles and runs it, and requires the published counts (gate G0);
  2. decodes the 25 + 4 classes and re-checks each with an independent SAT encoding of (P1), (P2) (gate Gdec),
     reproduces the counts on 5, 6, 7 points by exhaustive enumeration with that encoding (gate Gown), and maps
     every earlier SAT model of ours and J. Black's nine-cylinder configuration into the lists (gate Gx);
  3. checks that Black's nine, relabelled into its class, touches with the class signs (gate G2), and that the
     realisation search finds a nine from scratch for that class (gate G3);
  4. runs the same realisation search on each of the four ten-point classes (the test), then on the other 24
     nine-point classes (secondary).
The touching residual, gauge, quality metrics and candidate rule are those of ../cylreal/cylreal.py (validated by
its gate G2 on 2026-12-12).
"""
import argparse
import hashlib
import itertools
import json
import os
import re
import subprocess
import sys
import time
import traceback
import urllib.request

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cylreal"))
import cylreal  # noqa: E402

CYL7_COMMIT = "cd038d12650a02e556ba20eac2e0bbbe2aa755c4"
CYL7_URL = "https://raw.githubusercontent.com/maticivan/cyl7/%s/verifier.cpp" % CYL7_COMMIT
PART1 = [(3, 2), (4, 3), (5, 5), (6, 10), (7, 20), (8, 30), (9, 25), (10, 4), (11, 0)]
PART2 = [(3, 2), (4, 3), (5, 5), (6, 10), (7, 12), (8, 0)]
PRINT_MARK = '<< m << " points:'
DUMP_LINE = ('if(m == 9 || m == 10){for(size_t mv2q = 0; mv2q < nextLevel.size(); ++mv2q)'
             '{std::cout << "SURV " << m << " " << nextLevel[mv2q] << "\\n";}}')
OWN_EXPECTED = {5: 5, 6: 10, 7: 20}
TWO_GRAPHS = {3: 2, 4: 3, 5: 7, 6: 16, 7: 54}   # OEIS A002854 (two-graphs = switching classes)
T0 = time.time()


def log(*a):
    print("[%7.0fs]" % (time.time() - T0), *a, flush=True)


# ----------------------------------------------------------------------------------------------- the verifier
def patch_source(src):
    """Insert DUMP_LINE before the single statement that prints '<m> points: <k> survive'."""
    lines = src.split("\n")
    idx = [i for i, l in enumerate(lines) if PRINT_MARK in l]
    if len(idx) != 1:
        raise ValueError("expected exactly one print line containing %r, found %d" % (PRINT_MARK, len(idx)))
    lines.insert(idx[0], DUMP_LINE)
    return "\n".join(lines)


def parse_output(text):
    counts = [(int(a), int(b)) for a, b in re.findall(r"(\d+) points:\s*(\d+) survive", text)]
    surv = {}
    for m, c in re.findall(r"SURV (\d+) (\d+)", text):
        surv.setdefault(int(m), []).append(int(c))
    return counts, surv


def find_run(seq, pat, start=0):
    for i in range(start, len(seq) - len(pat) + 1):
        if seq[i:i + len(pat)] == pat:
            return i
    return -1


def counts_ok(counts):
    i = find_run(counts, PART1)
    if i < 0:
        return False
    return find_run(counts, PART2, i + len(PART1)) >= 0


def decode(code, m):
    """cyl7 code -> sigma matrix (m x m, +-1, zero diagonal). sigma[0][j] = +1; bit k is the k-th pair (a,b),
    1 <= a < b <= m-1 in lexicographic order; a set bit means -1."""
    S = np.ones((m, m), dtype=int)
    np.fill_diagonal(S, 0)
    bit = 0
    for a in range(1, m):
        for b in range(a + 1, m):
            if (code >> bit) & 1:
                S[a, b] = S[b, a] = -1
            bit += 1
    return S


def run_verifier(work, timeout):
    os.makedirs(work, exist_ok=True)
    with urllib.request.urlopen(CYL7_URL, timeout=120) as f:
        src = f.read().decode("utf-8")
    info = {"url": CYL7_URL, "sha256": hashlib.sha256(src.encode("utf-8")).hexdigest(), "bytes": len(src)}
    patched = patch_source(src)
    open(os.path.join(work, "verifier.cpp"), "w").write(src)
    open(os.path.join(work, "verifier_dump.cpp"), "w").write(patched)
    exe = os.path.join(work, "verifier_dump")
    cp = subprocess.run(["g++", "-O2", "-std=c++17", "-o", exe, os.path.join(work, "verifier_dump.cpp")],
                        capture_output=True, text=True, timeout=1800)
    info["compile_rc"] = cp.returncode
    info["compile_stderr"] = cp.stderr[-2000:]
    if cp.returncode != 0:
        return info, ""
    t = time.time()
    rp = subprocess.run([exe], capture_output=True, text=True, timeout=timeout)
    info["run_rc"] = rp.returncode
    info["run_seconds"] = round(time.time() - t, 1)
    open(os.path.join(work, "verifier_stdout.txt"), "w").write(rp.stdout)
    return info, rp.stdout


# ----------------------------------------------------------------------------------------- the sign algebra
def perm_parity(t):
    t = list(t)
    s = 1
    for i in range(len(t)):
        for j in range(i + 1, len(t)):
            if t[i] > t[j]:
                s = -s
    return s


def p2_ok(P, allpairs):
    k = len(P)
    if k == 3:
        return True
    if k == 2:
        return len(set(P[0]) & set(P[1])) == 1
    if k == 4:
        notP = [p for p in allpairs if p not in P]
        return len(set(notP[0]) & set(notP[1])) == 1
    return False


def kappa(chi, Q):
    """kappa^Q for Q = (a<b<c<d); chi(x,y,z) is a function giving the antisymmetric triple sign."""
    a, b, c, d = Q
    return {a: chi(b, c, d), b: -chi(a, c, d), c: chi(a, b, d), d: -chi(a, b, c)}


def chi_fn(chid):
    """chid: dict sorted triple -> +-1. Returns the antisymmetric function."""
    def f(x, y, z):
        t = (x, y, z)
        return perm_parity(t) * chid[tuple(sorted(t))]
    return f


def p1_holds(n, chi):
    for a in range(n):
        others = [v for v in range(n) if v != a]
        for v1, v2, v3, v4 in itertools.combinations(others, 4):
            e = (chi(a, v1, v2) * chi(a, v3, v4), -chi(a, v1, v3) * chi(a, v2, v4), chi(a, v1, v4) * chi(a, v2, v3))
            if e[0] == e[1] == e[2]:
                return False
    return True


def p2_holds(S, chi):
    n = len(S)
    for Q in itertools.combinations(range(n), 4):
        k = kappa(chi, Q)
        allpairs = list(itertools.combinations(Q, 2))
        P = [p for p in allpairs if S[p[0]][p[1]] * k[p[0]] * k[p[1]] == 1]
        if not p2_ok(P, allpairs):
            return False
    return True


class Admiss:
    """CNF of (P1) and (P2) on n points. Variables: chi of sorted triples (1..T), sigma of pairs (T+1..).
    A true variable means +1. sigma is fixed per query through solver assumptions."""

    def __init__(self, n, solver="glucose4"):
        self.n = n
        self.trip = {t: k + 1 for k, t in enumerate(itertools.combinations(range(n), 3))}
        T = len(self.trip)
        self.pair = {p: T + 1 + k for k, p in enumerate(itertools.combinations(range(n), 2))}
        self.clauses = []
        self._p1()
        self._p2()
        self.solver_name = solver
        self._solver = None

    def chi_lit(self, x, y, z):
        return self.trip[tuple(sorted((x, y, z)))], perm_parity((x, y, z))

    @staticmethod
    def _block(vals):
        """vals: list of (var, value +-1) -> clause excluding exactly this assignment."""
        return [(-v if x == 1 else v) for v, x in vals]

    def _p1(self):
        n = self.n
        for a in range(n):
            others = [v for v in range(n) if v != a]
            for v1, v2, v3, v4 in itertools.combinations(others, 4):
                lits = [self.chi_lit(a, v1, v2), self.chi_lit(a, v3, v4), self.chi_lit(a, v1, v3),
                        self.chi_lit(a, v2, v4), self.chi_lit(a, v1, v4), self.chi_lit(a, v2, v3)]
                for X in itertools.product((1, -1), repeat=6):
                    c = [s * x for (v, s), x in zip(lits, X)]
                    e = (c[0] * c[1], -c[2] * c[3], c[4] * c[5])
                    if e[0] == e[1] == e[2]:
                        self.clauses.append(self._block([(v, x) for (v, s), x in zip(lits, X)]))

    def _p2(self):
        n = self.n
        for Q in itertools.combinations(range(n), 4):
            a, b, c, d = Q
            tv = [self.trip[(b, c, d)], self.trip[(a, c, d)], self.trip[(a, b, d)], self.trip[(a, b, c)]]
            allpairs = list(itertools.combinations(Q, 2))
            pv = [self.pair[p] for p in allpairs]
            for X in itertools.product((1, -1), repeat=4):
                k = {a: X[0], b: -X[1], c: X[2], d: -X[3]}
                for Y in itertools.product((1, -1), repeat=6):
                    P = [p for p, y in zip(allpairs, Y) if y * k[p[0]] * k[p[1]] == 1]
                    if not p2_ok(P, allpairs):
                        self.clauses.append(self._block(list(zip(tv, X)) + list(zip(pv, Y))))

    def solver(self):
        if self._solver is None:
            from pysat.solvers import Solver
            self._solver = Solver(name=self.solver_name, bootstrap_with=self.clauses)
        return self._solver

    def admissible(self, S):
        """Return (True, chi dict) if some chi makes (S, chi) satisfy P1 and P2, else (False, None)."""
        assum = [(v if S[p[0]][p[1]] == 1 else -v) for p, v in self.pair.items()]
        s = self.solver()
        if not s.solve(assumptions=assum):
            return False, None
        model = set(l for l in s.get_model() if l > 0)
        return True, {t: (1 if v in model else -1) for t, v in self.trip.items()}

    def satisfied_by(self, S, chid):
        val = {}
        for t, v in self.trip.items():
            val[v] = chid[t]
        for p, v in self.pair.items():
            val[v] = int(S[p[0]][p[1]])
        for cl in self.clauses:
            if not any((val[abs(l)] == 1) == (l > 0) for l in cl):
                return False
        return True


# ------------------------------------------------------------------------------- relabelling + reorientation
def odd_tensor(S):
    n = len(S)
    T = np.zeros((n, n, n), dtype=bool)
    for a, b, c in itertools.combinations(range(n), 3):
        o = S[a][b] * S[b][c] * S[a][c] == -1
        for p in itertools.permutations((a, b, c)):
            T[p] = o
    return T


def invariants(T):
    n = T.shape[0]
    pd = T.sum(axis=2)
    return [(int(T[i].sum()) // 2, tuple(sorted(int(pd[i, j]) for j in range(n) if j != i))) for i in range(n)]


def find_iso(SA, SB):
    """Permutation pi (A vertex -> B vertex) with odd_B(pi u, pi v, pi w) == odd_A(u, v, w) for all triples,
    i.e. SB relabelled by pi is switching-equivalent to SA. None if the two-graphs are not isomorphic."""
    n = len(SA)
    if len(SB) != n:
        return None
    TA, TB = odd_tensor(SA), odd_tensor(SB)
    ia, ib = invariants(TA), invariants(TB)
    if sorted(ia) != sorted(ib):
        return None
    mult = {}
    for x in ia:
        mult[x] = mult.get(x, 0) + 1
    order = sorted(range(n), key=lambda v: (mult[ia[v]], v))
    pi = [-1] * n
    used = [False] * n

    def bt(k):
        if k == n:
            return True
        x = order[k]
        for y in range(n):
            if used[y] or ib[y] != ia[x]:
                continue
            ok = True
            for p in range(k):
                u = order[p]
                for q in range(p + 1, k):
                    w = order[q]
                    if TA[u, w, x] != TB[pi[u], pi[w], y]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                pi[x] = y
                used[y] = True
                if bt(k + 1):
                    return True
                pi[x] = -1
                used[y] = False
        return False

    return list(pi) if bt(0) else None


def switching(SA, SB, pi):
    """f (+-1 per A vertex) with SB[pi i][pi j] == f_i f_j SA[i][j] for all pairs, or None."""
    n = len(SA)
    f = [1] * n
    for j in range(1, n):
        f[j] = int(SB[pi[0]][pi[j]] * SA[0][j])
    for i, j in itertools.combinations(range(n), 2):
        if SB[pi[i]][pi[j]] != f[i] * f[j] * SA[i][j]:
            return None
    return f


def classify(S, reps):
    for k, R in enumerate(reps):
        pi = find_iso(S, R)
        if pi is not None:
            return k, pi
    return -1, None


def restrict(S, keep):
    return np.array([[S[i][j] for j in keep] for i in keep], dtype=int)


def own_counts(n, deadline):
    """Exhaustive: every sigma with sigma[0][j] = +1 on n points; classes of all sigma and of admissible sigma."""
    A = Admiss(n)
    npairs = (n - 1) * (n - 2) // 2
    all_reps, adm_reps = [], []
    all_inv, adm_inv = {}, {}
    for code in range(2 ** npairs):
        if time.time() > deadline:
            return {"n": n, "complete": False, "codes_done": code}
        S = decode(code, n)
        key = tuple(sorted(invariants(odd_tensor(S))))
        ok, _ = A.admissible(S)
        if n <= 6:
            bucket = all_inv.setdefault(key, [])
            if not any(find_iso(S, all_reps[k]) is not None for k in bucket):
                bucket.append(len(all_reps))
                all_reps.append(S)
        if ok:
            bucket = adm_inv.setdefault(key, [])
            if not any(find_iso(S, adm_reps[k]) is not None for k in bucket):
                bucket.append(len(adm_reps))
                adm_reps.append(S)
    return {"n": n, "complete": True, "classes_all": len(all_reps) if n <= 6 else None,
            "classes_admissible": len(adm_reps)}


# --------------------------------------------------------------------------------------- realisation search
def sigdict(S):
    n = len(S)
    return {(i, j): int(S[i][j]) for i, j in itertools.combinations(range(n), 2)}


def mat_from_sigdict(sd, n):
    S = np.zeros((n, n), dtype=int)
    for (i, j), s in sd.items():
        S[i, j] = S[j, i] = int(s)
    return S


def map_config(U, P, r, SA, SB):
    """Relabel/reorient a configuration with signs SA so that it carries signs SB (same class). Returns
    (U', P', r') or None."""
    pi = find_iso(SA, SB)
    if pi is None:
        return None
    f = switching(SA, SB, pi)
    if f is None:
        return None
    n = len(SA)
    U2, P2, r2 = np.zeros((n, 3)), np.zeros((n, 3)), np.zeros(n)
    for i in range(n):
        U2[pi[i]] = f[i] * np.asarray(U[i], dtype=float)
        P2[pi[i]] = np.asarray(P[i], dtype=float)
        r2[pi[i]] = float(r[i])
    return U2, P2, r2


def random_seed(n, rng):
    U = rng.normal(size=(n, 3))
    U /= np.linalg.norm(U, axis=1)[:, None]
    P = rng.normal(size=(n, 3)) * 2.0
    P -= (P * U).sum(axis=1)[:, None] * U
    P -= P.mean(axis=0)
    r = np.exp(rng.normal(size=n) * 0.5)
    return cylreal.pack(U, P, r)


def lines_seed(n, sd, rng, tries):
    for t in range(tries):
        Ui = cylreal.integerize(rng.normal(size=(n, 3)))
        P = cylreal.realize_lines(sd, Ui, n)
        if P is not None:
            return cylreal.seed_from_lines(Ui, P, sd, n), t + 1
    return None, tries


def nine_plus_one_seed(n, nine_maps, rng):
    """nine_maps: list of (labels, U9, P9, r9) where labels[i] is the ten-point label of nine-point vertex i."""
    labels, U9, P9, r9 = nine_maps[rng.integers(len(nine_maps))]
    U = rng.normal(size=(n, 3))
    U /= np.linalg.norm(U, axis=1)[:, None]
    P = rng.normal(size=(n, 3)) * 2.0
    r = np.exp(rng.normal(size=n) * 0.5)
    for i, lab in enumerate(labels):
        U[lab], P[lab], r[lab] = U9[i], P9[i], r9[i]
    P -= (P * U).sum(axis=1)[:, None] * U
    return cylreal.pack(U, P, r)


def fq(q):
    out = {}
    for k, v in q.items():
        try:
            out[k] = float(v)
        except (TypeError, ValueError):
            out[k] = v
    return out


def search_class(name, S, budget_s, max_seeds, stop_after, rng, out_dir, nine_maps=None, lp_tries=40):
    n = len(S)
    sd = sigdict(S)
    strategies = ["lines", "random"] + (["nine+1"] if nine_maps else [])
    stats = {"name": name, "n": n, "budget_s": budget_s, "seeds": 0, "errors": 0, "candidates": 0,
             "by_strategy": {s: {"seeds": 0, "best": None, "candidates": 0} for s in strategies},
             "lp_attempts": 0, "lp_successes": 0, "best_max_rel_touch": None, "residuals": [],
             "first_error": None}
    t_end = time.time() + budget_s
    k = 0
    while time.time() < t_end and stats["seeds"] < max_seeds and stats["candidates"] < stop_after:
        strat = strategies[k % len(strategies)]
        k += 1
        try:
            if strat == "lines":
                x0, tries = lines_seed(n, sd, rng, lp_tries)
                stats["lp_attempts"] += tries
                if x0 is None:
                    continue
                stats["lp_successes"] += 1
            elif strat == "random":
                x0 = random_seed(n, rng)
            else:
                x0 = nine_plus_one_seed(n, nine_maps, rng)
            x = cylreal.touching_search(x0, n, sd)
            q = fq(cylreal.quality(x, n, sd))
            cand = bool(cylreal.is_candidate(q))
        except Exception as e:  # keep going; report the first error
            stats["errors"] += 1
            if stats["first_error"] is None:
                stats["first_error"] = "".join(traceback.format_exception_only(type(e), e)).strip()[:500]
            continue
        stats["seeds"] += 1
        bs = stats["by_strategy"][strat]
        bs["seeds"] += 1
        res = q.get("max_rel_touch")
        if isinstance(res, float) and np.isfinite(res):
            stats["residuals"].append(res)
            if bs["best"] is None or res < bs["best"]:
                bs["best"] = res
            if stats["best_max_rel_touch"] is None or res < stats["best_max_rel_touch"]:
                stats["best_max_rel_touch"] = res
                stats["best_quality"] = q
                U, P, r = cylreal.unpack(x, n)
                json.dump({"name": name, "quality": q, "U": np.asarray(U).tolist(), "P": np.asarray(P).tolist(),
                           "r": np.asarray(r).tolist(), "sigma_rows": np.asarray(S).tolist()},
                          open(os.path.join(out_dir, "best_%s.json" % name), "w"))
        if cand:
            stats["candidates"] += 1
            bs["candidates"] += 1
            U, P, r = cylreal.unpack(x, n)
            json.dump({"name": name, "strategy": strat, "quality": q, "x": np.asarray(x).tolist(),
                       "U": np.asarray(U).tolist(), "P": np.asarray(P).tolist(), "r": np.asarray(r).tolist(),
                       "sigma_rows": np.asarray(S).tolist()},
                      open(os.path.join(out_dir, "candidate_%s_%d.json" % (name, stats["candidates"])), "w"))
    rs = np.array(stats.pop("residuals"))
    if len(rs):
        stats["residual_quantiles"] = {str(p): float(np.quantile(rs, p)) for p in (0.0, 0.01, 0.1, 0.5)}
        stats["n_below"] = {"1e-4": int((rs < 1e-4).sum()), "1e-6": int((rs < 1e-6).sum()),
                            "1e-8": int((rs < 1e-8).sum())}
    stats["seconds"] = round(budget_s - max(0.0, t_end - time.time()), 1)
    stats["outcome"] = "CANDIDATE_FOUND" if stats["candidates"] else "NOT_FOUND"
    return stats


# ----------------------------------------------------------------------------------------------------- inputs
def load_models(path):
    """Earlier SAT models (cylsigns models.json, cylcheck check_models.json, cylsigns nine_config.json)."""
    out = []
    if not path or not os.path.exists(path):
        return out
    d = json.load(open(path))
    entries = d.items() if "sigma" not in d else [("config", d)]
    for name, v in entries:
        if not isinstance(v, dict) or not v.get("sigma"):
            continue
        sd = {tuple(int(t) for t in k.split(",")): int(s) for k, s in v["sigma"].items()}
        n = 1 + max(max(k) for k in sd)
        out.append((name, n, mat_from_sigdict(sd, n)))
    return out


def rows_str(S):
    return ["".join("0" if i == j else ("+" if S[i][j] == 1 else "-") for j in range(len(S))) for i in range(len(S))]


# ------------------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--models", action="append", default=[])
    ap.add_argument("--tests-file", default="")
    ap.add_argument("--seed", type=int, default=20261214)
    ap.add_argument("--g3-budget", type=float, default=2400.0)
    ap.add_argument("--ten-budget", type=float, default=5400.0)
    ap.add_argument("--nine-budget", type=float, default=450.0)
    ap.add_argument("--own-budget", type=float, default=1800.0)
    args = ap.parse_args()
    for d in (args.out_dir, args.data_dir, args.work):
        os.makedirs(d, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    R = {"preregistration": "cylclass/PREREGISTRATION.md", "seed": args.seed, "gates": {}, "verdict": None,
         "validated": False, "python": sys.version.split()[0]}
    out_json = os.path.join(args.out_dir, "results.json")

    def save():
        json.dump(R, open(out_json, "w"), indent=1, default=str)

    try:
        _run(args, R, save, rng)
    except Exception:
        R["error"] = traceback.format_exc()[-4000:]
        save()
        raise


def _run(args, R, save, rng):
    gates = R["gates"]
    # G1
    tests_ok = False
    if args.tests_file and os.path.exists(args.tests_file):
        tests_ok = "tests exit 0" in open(args.tests_file).read()
    gates["G1_tests"] = tests_ok

    # G0: the authors' verifier with one dump line
    try:
        info, out = run_verifier(args.work, timeout=3600)
        counts, surv = parse_output(out)
        R["verifier"] = info
        R["verifier_counts"] = counts
        gates["G0_counts"] = counts_ok(counts)
        gates["G0_dumps"] = len(surv.get(9, [])) == 25 and len(surv.get(10, [])) == 4
    except Exception as e:
        R["verifier_error"] = repr(e)[:1000]
        gates["G0_counts"] = gates["G0_dumps"] = False
        surv = {}
    log("G0", gates.get("G0_counts"), gates.get("G0_dumps"), R.get("verifier_counts"))
    save()
    nines = [decode(c, 9) for c in surv.get(9, [])]
    tens = [decode(c, 10) for c in surv.get(10, [])]

    # Gdec: independent SAT admissibility + distinctness
    adm = {}
    for n, lst in ((9, nines), (10, tens)):
        A = Admiss(n)
        flags = []
        for S in lst:
            ok, chid = A.admissible(S)
            if ok:
                ok = p1_holds(n, chi_fn(chid)) and p2_holds(S, chi_fn(chid))
            flags.append(bool(ok))
        adm[n] = flags
    distinct = all(find_iso(a, b) is None for lst in (nines, tens) for a, b in itertools.combinations(lst, 2))
    gates["Gdec_admissible"] = bool(nines and tens and all(adm[9]) and all(adm[10]))
    gates["Gdec_distinct"] = bool(nines and tens and distinct)
    log("Gdec", gates["Gdec_admissible"], gates["Gdec_distinct"], adm)
    save()

    # Gown: exhaustive reproduction on 5, 6, 7 points with our own encoding
    own = {}
    dl = time.time() + args.own_budget
    for n in (5, 6, 7):
        own[n] = own_counts(n, dl)
        log("own", own[n])
    R["own_counts"] = own
    gates["Gown"] = bool(all(own[n].get("complete") and own[n].get("classes_admissible") == OWN_EXPECTED[n]
                             for n in own) and all(own[n].get("classes_all") == TWO_GRAPHS[n] for n in (5, 6)))
    save()

    # Gx: earlier models and Black's nine fall into the lists
    xmap = []
    for path in args.models:
        for name, n, S in load_models(path):
            lst = nines if n == 9 else tens if n == 10 else None
            if lst is None:
                continue
            k, _ = classify(S, lst)
            xmap.append({"file": os.path.basename(path), "name": name, "n": n, "class": k})
    U9, P9, r9 = cylreal.normalise_config(*cylreal.load_nine(args.data_dir))
    sdB, _chiB = cylreal.pattern_from_config(U9, P9)
    SB = mat_from_sigdict(sdB, 9)
    kB, _ = classify(SB, nines)
    kBneg, _ = classify(-SB, nines)
    R["black_nine_class"] = kB
    R["black_nine_negated_class"] = kBneg
    R["models_map"] = xmap
    gates["Gx"] = bool(nines and tens and kB >= 0 and len(xmap) >= 3 and all(m["class"] >= 0 for m in xmap))
    log("Gx", gates["Gx"], kB, kBneg, xmap)
    save()

    # G2: Black's nine relabelled into its class touches with the class signs
    seeded = None
    if kB >= 0:
        m = map_config(U9, P9, r9, SB, nines[kB])
        if m is not None:
            q = fq(cylreal.quality(cylreal.pack(*m), 9, sigdict(nines[kB])))
            R["G2_quality"] = q
            gates["G2_black_maps"] = q["max_rel_touch"] < 1e-10
            seeded = m
    gates.setdefault("G2_black_maps", False)
    log("G2", gates["G2_black_maps"], R.get("G2_quality"))
    save()

    # structure: restrictions of the ten-classes
    struct = []
    for t, S in enumerate(tens):
        rest = []
        for k in range(10):
            keep = [i for i in range(10) if i != k]
            c, _ = classify(restrict(S, keep), nines)
            rest.append(c)
        struct.append({"class": t, "odd_triples": int(odd_tensor(S).sum()) // 6, "restriction_classes": rest,
                       "sigma_rows": rows_str(S), "code": surv[10][t]})
    R["ten_classes"] = struct
    R["nine_classes"] = [{"class": k, "code": surv[9][k], "odd_triples": int(odd_tensor(S).sum()) // 6,
                          "sigma_rows": rows_str(S)} for k, S in enumerate(nines)]
    save()

    # G3: from-scratch realisation of Black's class
    if kB >= 0:
        R["G3"] = search_class("nine_class%d" % kB, nines[kB], args.g3_budget, 10 ** 6, 1, rng, args.out_dir)
        gates["G3_from_scratch"] = R["G3"]["candidates"] >= 1
    gates.setdefault("G3_from_scratch", False)
    log("G3", gates["G3_from_scratch"], {k: R.get("G3", {}).get(k) for k in ("seeds", "best_max_rel_touch")})
    save()

    # the test: the four ten-point classes
    R["tens_search"] = []
    for t, S in enumerate(tens):
        maps = []
        if seeded is not None:
            for k in range(10):
                keep = [i for i in range(10) if i != k]
                if struct[t]["restriction_classes"][k] == kB:
                    sub = restrict(S, keep)
                    mm = map_config(seeded[0], seeded[1], seeded[2], nines[kB], sub)
                    if mm is not None:
                        maps.append((keep, mm[0], mm[1], mm[2]))
        st = search_class("ten_class%d" % t, S, args.ten_budget, 10 ** 6, 3, rng, args.out_dir,
                          nine_maps=maps or None)
        st["nine_plus_one_seeds_available"] = len(maps)
        R["tens_search"].append(st)
        log("ten", t, {k: st.get(k) for k in ("seeds", "lp_successes", "best_max_rel_touch", "candidates",
                                               "errors", "first_error")})
        save()

    gate_ok = all(bool(v) for v in gates.values())
    R["validated"] = gate_ok
    if not gate_ok:
        R["verdict"] = "UNVALIDATED"
    elif any(s["candidates"] for s in R["tens_search"]) and len(R["tens_search"]) == 4:
        R["verdict"] = "TEN_CANDIDATE"
    else:
        R["verdict"] = "NO_TEN_FOUND"
    log("VERDICT", R["verdict"], "validated", gate_ok)
    save()

    # secondary: which other nine-point classes are realised
    R["nines_search"] = []
    for k, S in enumerate(nines):
        if k == kB:
            continue
        st = search_class("nine_class%d" % k, S, args.nine_budget, 10 ** 6, 1, rng, args.out_dir)
        R["nines_search"].append(st)
        log("nine", k, {kk: st.get(kk) for kk in ("seeds", "best_max_rel_touch", "candidates", "errors")})
        save()
    R["finished"] = True
    save()
    log("done")


if __name__ == "__main__":
    main()
