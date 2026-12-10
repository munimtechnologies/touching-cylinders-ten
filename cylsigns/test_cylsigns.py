# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
import itertools
import random
import unittest

import cylsigns as cs


def random_pattern(rng, n):
    sigma = {pr: rng.choice((1, -1)) for pr in itertools.combinations(range(n), 2)}
    chi = {tr: rng.choice((1, -1)) for tr in itertools.combinations(range(n), 3)}
    return sigma, chi


def cnf_accepts(enc, sigma, chi):
    from pysat.solvers import Glucose4
    with Glucose4(bootstrap_with=enc.clauses) as s:
        return s.solve(assumptions=enc.assumptions_for(sigma, chi))


class TestBasics(unittest.TestCase):
    def test_perm_sign_and_alternation(self):
        self.assertEqual(cs.perm_sign((0, 1, 2)), 1)
        self.assertEqual(cs.perm_sign((1, 0, 2)), -1)
        self.assertEqual(cs.perm_sign((2, 0, 1)), 1)
        chi = {(0, 1, 2): 1}
        self.assertEqual(cs.chi3(chi, 1, 0, 2), -1)
        self.assertEqual(cs.chi3(chi, 2, 0, 1), 1)

    def test_p2_shapes(self):
        f = frozenset
        self.assertTrue(cs.p2_shape_ok({f((0, 1)), f((0, 2)), f((2, 3))}))
        self.assertTrue(cs.p2_shape_ok({f((0, 1)), f((0, 2))}))
        self.assertFalse(cs.p2_shape_ok({f((0, 1)), f((2, 3))}))
        self.assertFalse(cs.p2_shape_ok(set()))
        self.assertFalse(cs.p2_shape_ok({f((0, 1))}))

    def test_signs_from_three_touching_cylinders(self):
        # unit cylinders along x, y, z that touch pairwise
        xs = ["0", "0", "1", "1", "0", "0", "1",
              "0", "0", "-1", "0", "1", "0", "1",
              "2", "2", "0", "0", "0", "1", "1"]
        sigma, chi, m = cs.signs_from_configuration(xs, dps=50)
        self.assertEqual(float(m["max_abs_touch_residual"]), 0.0)
        self.assertEqual(len(sigma), 3)
        self.assertEqual(chi[(0, 1, 2)], 1)
        self.assertGreater(float(m["min_abs_det_u"]), 0.5)


class TestEncodingMatchesDirect(unittest.TestCase):
    """The CNF accepts exactly the patterns the plain-Python checker accepts."""

    def check(self, n, props, direct, seeds=60):
        enc = cs.build(n, props, gauge=False)
        rng = random.Random(n * 1000 + len(props))
        seen = set()
        for _ in range(seeds):
            sigma, chi = random_pattern(rng, n)
            want = direct(sigma, chi, n)
            seen.add(want)
            self.assertEqual(cnf_accepts(enc, sigma, chi), want)
        return enc, seen

    def test_p1(self):
        _, seen = self.check(5, ["P1"], lambda s, c, n: cs.p1_holds(c, n), seeds=200)
        self.assertEqual(seen, {True, False})

    def test_p2(self):
        self.check(4, ["P2"], lambda s, c, n: cs.p2_holds(s, c, n), seeds=200)
        _, seen = self.check(5, ["P2"], lambda s, c, n: cs.p2_holds(s, c, n), seeds=100)
        self.assertIn(False, seen)

    def test_p3_paper(self):
        self.check(5, ["P3"], lambda s, c, n: cs.p3_holds(s, c, n), seeds=80)

    def test_p3prime(self):
        self.check(5, ["P3p"], lambda s, c, n: cs.p3prime_holds(s, c, n), seeds=80)

    def test_p3star_including_small_overlaps(self):
        # at n = 6 two 4-sets may share only two elements; at n = 8 none
        self.check(6, ["P3s"], lambda s, c, n: cs.p3star_holds(s, c, n), seeds=40)

    def test_p4(self):
        self.check(5, ["P4"], lambda s, c, n: cs.p4_holds(s, c, n), seeds=60)

    def test_p4_forbidden_pattern_is_rejected(self):
        rng = random.Random(7)
        enc = cs.build(5, ["P4"], gauge=False)
        for _ in range(8):
            sigma, chi = random_pattern(rng, 5)
            for tr in cs.L37_CHI_PLUS:
                chi[tr] = 1
            for tr in cs.L37_CHI_MINUS:
                chi[tr] = -1
            s = rng.choice((1, -1))
            for pr in cs.L37_SIG_S:
                sigma[pr] = s
            sigma[(0, 3)] = -s
            self.assertFalse(cs.p4_holds(sigma, chi, 5))
            self.assertFalse(cnf_accepts(enc, sigma, chi))
            # reorienting point 2 must not change the verdict
            f = [1, 1, -1, 1, 1]
            sigma2 = {pr: f[pr[0]] * f[pr[1]] * v for pr, v in sigma.items()}
            chi2 = {tr: f[tr[0]] * f[tr[1]] * f[tr[2]] * v for tr, v in chi.items()}
            self.assertFalse(cs.p4_holds(sigma2, chi2, 5))
            self.assertFalse(cnf_accepts(enc, sigma2, chi2))


class TestSolverModels(unittest.TestCase):
    def test_models_satisfy_direct_checks(self):
        for n, props in ((5, ["P1", "P2"]), (6, ["P1", "P2", "P3s"]), (6, ["P1", "P2", "P3", "P4"])):
            enc = cs.build(n, props)
            status, model, _ = cs.solve(enc, 120)
            self.assertEqual(status, "SAT", (n, props))
            sigma, chi = enc.decode(model)
            res = cs.check_pattern(sigma, chi, n, with_p4=True)
            self.assertTrue(res["P1"] and res["P2"])
            if "P3s" in props:
                self.assertTrue(res["P3star"] and res["P3prime"])
            if "P4" in props:
                self.assertTrue(res["P3_paper_equal_radii"] and res["P4_paper_equal_radii"])
            self.assertTrue(all(sigma[(0, j)] == 1 for j in range(1, n)))  # gauge

    def test_p3_paper_implies_p3prime(self):
        enc = cs.build(6, ["P1", "P2", "P3"])
        status, model, _ = cs.solve(enc, 120)
        self.assertEqual(status, "SAT")
        sigma, chi = enc.decode(model)
        self.assertTrue(cs.p3prime_holds(sigma, chi, 6))


class TestVerdict(unittest.TestCase):
    def nine(self, p3s=True):
        return {"margins": {"max_abs_touch_residual": "1e-100", "min_abs_Kl_normalised": "0.01",
                            "min_abs_det_u": "0.02"},
                "properties": {"P1": True, "P2": True, "P3star": p3s}}

    def res(self, test, n11="UNSAT", n9="SAT", test5="SAT"):
        return {"part1_n10": {"status": "SAT"}, "part1_n11": {"status": n11},
                "p3star_n9": {"status": n9}, "p3star_n10": {"status": test},
                "p3prime_n10": {"status": test5}}

    def test_rules(self):
        self.assertEqual(cs.verdict(self.res("UNSAT"), self.nine())["verdict"], "TEN_EXCLUDED_BY_P3STAR_CANDIDATE")
        self.assertEqual(cs.verdict(self.res("SAT"), self.nine())["verdict"], "P3STAR_INSUFFICIENT")
        self.assertEqual(cs.verdict(self.res("TIMEOUT"), self.nine())["verdict"], "UNDECIDED")
        self.assertEqual(cs.verdict(self.res("UNSAT", n11="SAT"), self.nine())["verdict"], "UNVALIDATED")
        self.assertEqual(cs.verdict(self.res("UNSAT", n9="UNSAT"), self.nine())["verdict"], "UNVALIDATED")
        self.assertEqual(cs.verdict(self.res("UNSAT"), self.nine(p3s=False))["verdict"], "UNVALIDATED")
        self.assertEqual(cs.verdict(self.res("UNSAT"), None)["verdict"], "UNVALIDATED")
        self.assertTrue(cs.verdict(self.res("UNSAT", test5="UNSAT"), self.nine())["p3prime_alone_excludes_ten"])


if __name__ == "__main__":
    unittest.main()
