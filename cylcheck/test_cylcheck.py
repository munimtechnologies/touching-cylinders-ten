# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
import itertools
import os
import random
import shutil
import subprocess
import tempfile
import time
import unittest

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import numpy as np  # noqa: E402

import cylcheck as cc  # noqa: E402

try:
    from pysat.formula import CNF
    from pysat.solvers import Solver
    HAVE_PYSAT = True
except Exception:  # pragma: no cover
    HAVE_PYSAT = False


def random_pattern(rng, n):
    us = [cc.rand_unit(rng) for _ in range(n)]
    chi = cc.chi_from_dirs(us)
    sigma = {pr: int(rng.choice([-1, 1])) for pr in itertools.combinations(range(n), 2)}
    return sigma, chi


def full_ok(sigma, chi, n):
    return all(cc.check(sigma, chi, n).values())


class TestKernel(unittest.TestCase):
    def test_kernel_formula_and_signs(self):
        rng = np.random.default_rng(1)
        for _ in range(40):
            us = [cc.rand_unit(rng) for _ in range(6)]
            chi = cc.chi_from_dirs(us)
            for Q in itertools.combinations(range(6), 4):
                k = cc.kvec(us, Q)
                self.assertLess(np.linalg.norm(sum(k[q] * us[q] for q in Q)), 1e-12)
                for q in Q:
                    self.assertEqual(1 if k[q] > 0 else -1, cc.kappa_sign(chi, Q, q))

    def test_plucker_holds_for_real_directions(self):
        rng = np.random.default_rng(2)
        for _ in range(30):
            us = [cc.rand_unit(rng) for _ in range(7)]
            self.assertTrue(cc.plucker_holds(cc.chi_from_dirs(us), 7))


class TestP2Shape(unittest.TestCase):
    """Corollary form with c = d = k^Q is exactly the shape in the paper's Lemma 3.5."""

    @staticmethod
    def lemma35(epsd):
        P = [p for p, v in epsd.items() if v == 1]
        if len(P) == 3:
            return True
        if len(P) == 2:
            return len(P[0] & P[1]) == 1
        if len(P) == 4:
            comp = [p for p, v in epsd.items() if v == -1]
            return len(comp[0] & comp[1]) == 1
        return False

    def test_exhaustive(self):
        Q = (0, 1, 2, 3)
        chi = {t: 1 for t in itertools.combinations(range(4), 3)}
        kap = {q: cc.kappa_sign(chi, Q, q) for q in Q}
        pairs = list(itertools.combinations(Q, 2))
        for vals in itertools.product((1, -1), repeat=6):
            epsd = {frozenset(p): v for p, v in zip(pairs, vals)}
            sigma = {p: v * kap[p[0]] * kap[p[1]] for p, v in zip(pairs, vals)}
            self.assertEqual(cc.corollary_holds(sigma, chi, Q, Q), self.lemma35(epsd), vals)


class TestReorientation(unittest.TestCase):
    def test_invariance(self):
        rng = np.random.default_rng(3)
        r = random.Random(3)
        for _ in range(60):
            sigma, chi = random_pattern(rng, 6)
            f = [r.choice((1, -1)) for _ in range(6)]
            s2, c2 = cc.reorient(sigma, chi, f)
            self.assertEqual(cc.check(sigma, chi, 6), cc.check(s2, c2, 6))
            s3, c3 = cc.gauge_normalise(sigma, chi, 6)
            self.assertTrue(all(s3[(i, 5)] == 1 for i in range(5)))
            self.assertEqual(cc.check(sigma, chi, 6), cc.check(s3, c3, 6))


class TestGeometry(unittest.TestCase):
    def test_five_cylinder_families(self):
        rng = np.random.default_rng(4)
        found, tries = 0, 0
        while found < 25 and tries < 5000:
            tries += 1
            fam = cc.family5(rng)
            if fam is None:
                continue
            found += 1
            rep = cc.family_report(fam)
            self.assertTrue(all(rep["props"].values()), rep["props"])
            self.assertLess(rep["kernel_residual"], 1e-9)
            self.assertLess(rep["identity_residual"], 1e-9)
            self.assertEqual(rep["kappa_mismatches"], 0)
            self.assertLess(fam["touch_residual"], 1e-8)
        self.assertGreaterEqual(found, 25)

    def test_six_cylinder_families(self):
        rng = np.random.default_rng(5)
        t0, found = time.time(), 0
        while found < 3 and time.time() - t0 < 120:
            for fam in cc.family6(rng):
                found += 1
                rep = cc.family_report(fam)
                self.assertTrue(all(rep["props"].values()), rep["props"])
                self.assertLess(rep["identity_residual"], 1e-9)
        if found == 0:
            self.skipTest("no six-cylinder family found in 120 s")


@unittest.skipUnless(HAVE_PYSAT, "python-sat not installed")
class TestEncoding(unittest.TestCase):
    """The CNF (with the gauge) accepts exactly the gauge-normalised patterns the checker accepts."""

    def _compare(self, n, seed, n_random=120, n_models=25):
        rng = np.random.default_rng(seed)
        r = random.Random(seed)
        d = tempfile.mkdtemp(prefix="mv2-cylcheck-test-")
        self.addCleanup(shutil.rmtree, d, True)
        path = os.path.join(d, "t.cnf")
        meta = cc.build_cnf(n, ["P1", "P2", "P3s"], path)
        f = CNF(from_file=path)
        pos_seen = neg_seen = 0
        with Solver(name="minisat22", bootstrap_with=f.clauses) as s:
            def agree(sigma, chi):
                nonlocal pos_seen, neg_seen
                sigma, chi = cc.gauge_normalise(sigma, chi, n)
                want = full_ok(sigma, chi, n)
                got = s.solve(assumptions=cc.assumptions(sigma, chi, meta))
                self.assertEqual(want, got)
                if want:
                    pos_seen += 1
                else:
                    neg_seen += 1

            for _ in range(n_random):
                agree(*random_pattern(rng, n))
            free = [v for pr, v in meta["s"].items() if pr[1] != n - 1] + list(meta["x"].values())
            for _ in range(n_models):
                ass = [v if r.random() < 0.5 else -v for v in r.sample(free, 3)]
                if not s.solve(assumptions=ass):
                    continue
                sg, ch = cc.decode({l for l in s.get_model() if l > 0}, meta)
                self.assertTrue(full_ok(sg, ch, n))
                agree(sg, ch)
                # flip one sign and compare again
                if r.random() < 0.5:
                    pr = r.choice([p for p in sg if p[1] != n - 1])
                    sg2 = dict(sg)
                    sg2[pr] = -sg2[pr]
                    agree(sg2, ch)
                else:
                    tr = r.choice(list(ch))
                    ch2 = dict(ch)
                    ch2[tr] = -ch2[tr]
                    agree(sg, ch2)
            for _ in range(10):
                fam = cc.family5(rng) if n == 5 else None
                if fam is not None:
                    agree(fam["sigma"], fam["chi"])
        self.assertGreater(pos_seen, 0)
        self.assertGreater(neg_seen, 0)

    def test_n5(self):
        self._compare(5, 11)

    def test_n6(self):
        self._compare(6, 12)

    def test_gauge_and_counts(self):
        d = tempfile.mkdtemp(prefix="mv2-cylcheck-test-")
        self.addCleanup(shutil.rmtree, d, True)
        path = os.path.join(d, "g.cnf")
        meta = cc.build_cnf(6, ["P1", "P2"], path)
        with open(path) as fh:
            head = fh.readline().split()
            body = fh.read().splitlines()
        self.assertEqual(head[:2], ["p", "cnf"])
        self.assertEqual(int(head[2]), meta["vars"])
        self.assertEqual(int(head[3]), meta["clauses"])
        self.assertEqual(len(body), meta["clauses"])
        self.assertTrue(all(ln.endswith(" 0") for ln in body))


class TestTools(unittest.TestCase):
    def test_cadical_and_drat(self):
        tools = os.environ.get("MV2_TOOLS", "/tmp/mv2tools")
        cad = os.path.join(tools, "cadical-bin")
        drat = os.path.join(tools, "drat-trim-bin")
        if not (os.path.exists(cad) and os.path.exists(drat)):
            self.skipTest("cadical/drat-trim not built")
        d = tempfile.mkdtemp(prefix="mv2-cylcheck-test-")
        self.addCleanup(shutil.rmtree, d, True)
        # small UNSAT formula (pigeonhole 3 into 2) with a checked proof
        cnf = os.path.join(d, "php.cnf")
        cl = [[1, 2], [3, 4], [5, 6], [-1, -3], [-1, -5], [-3, -5], [-2, -4], [-2, -6], [-4, -6]]
        with open(cnf, "w") as fh:
            fh.write("p cnf 6 %d\n" % len(cl) + "".join(" ".join(map(str, c)) + " 0\n" for c in cl))
        st, _, _, _ = cc.run_cadical(cad, cnf, 60)
        self.assertEqual(st, "UNSAT")
        res = cc.proof_and_check({"cadical": cad, "drat_trim": drat}, cnf, 60, d, d)
        self.assertEqual(res["proof"], "VERIFIED", res)
        # a satisfiable instance of the real encoding, model checked
        path = os.path.join(d, "s.cnf")
        meta = cc.build_cnf(6, ["P1", "P2", "P3s"], path)
        st, pos, _, _ = cc.run_cadical(cad, path, 120)
        self.assertEqual(st, "SAT")
        sg, ch = cc.decode(pos, meta)
        self.assertTrue(full_ok(sg, ch, 6))


if __name__ == "__main__":
    unittest.main()
