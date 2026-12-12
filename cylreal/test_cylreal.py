# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
import itertools
import os
import tempfile
import unittest

import numpy as np

import cylreal as C


def random_config(n, rng):
    U = rng.standard_normal((n, 3))
    U /= np.linalg.norm(U, axis=1, keepdims=True)
    P = rng.standard_normal((n, 3))
    return U, P


def to_model(sigma, chi):
    return {"sigma": {"%d,%d" % k: v for k, v in sigma.items()},
            "chi": {"%d,%d,%d" % k: v for k, v in chi.items()}}


class TestPatterns(unittest.TestCase):
    def test_roundtrip(self):
        rng = np.random.default_rng(1)
        U, P = random_config(6, rng)
        sigma, chi = C.pattern_from_config([tuple(x) for x in U], [tuple(x) for x in P])
        n, s2, c2 = C.parse_pattern(to_model(sigma, chi))
        self.assertEqual(n, 6)
        self.assertEqual(s2, sigma)
        self.assertEqual(c2, chi)

    def test_exact_det_matches_float(self):
        rng = np.random.default_rng(2)
        U, _ = random_config(7, rng)
        Ui = C.integerize(U)
        for a, b, c in itertools.combinations(range(7), 3):
            self.assertEqual(C.det3(Ui[a], Ui[b], Ui[c]) > 0, float(np.dot(U[a], np.cross(U[b], U[c]))) > 0)


class TestRungs(unittest.TestCase):
    def test_realize_chi(self):
        rng = np.random.default_rng(3)
        U, P = random_config(7, rng)
        _, chi = C.pattern_from_config([tuple(x) for x in U], [tuple(x) for x in P])
        Ui, k = C.realize_chi(chi, 7, rng, tries=20)
        self.assertIsNotNone(Ui)
        self.assertTrue(C.exact_chi_ok(Ui, chi))
        bad = dict(chi)
        key = sorted(bad)[0]
        bad[key] = -bad[key]
        self.assertFalse(C.exact_chi_ok(Ui, bad))

    def test_realize_lines_on_true_directions(self):
        rng = np.random.default_rng(4)
        U, P = random_config(8, rng)
        Ui = C.integerize(U)
        sigma, chi = C.pattern_from_config(Ui, [tuple(x) for x in P])
        Pl = C.realize_lines(sigma, Ui, 8)
        self.assertIsNotNone(Pl)
        self.assertTrue(C.exact_lines_ok(Ui, Pl, sigma))
        flipped = dict(sigma)
        k = sorted(flipped)[0]
        flipped[k] = -flipped[k]
        self.assertFalse(C.exact_lines_ok(Ui, Pl, flipped))

    def test_residual_zero_on_three_touching(self):
        rng = np.random.default_rng(5)
        for _ in range(200):
            U, P = random_config(3, rng)
            d = {}
            for i, j in itertools.combinations(range(3), 2):
                cr = np.cross(U[i], U[j])
                d[(i, j)] = float(np.dot(P[i] - P[j], cr / np.linalg.norm(cr)))
            a01, a02, a12 = abs(d[(0, 1)]), abs(d[(0, 2)]), abs(d[(1, 2)])
            r = np.array([(a01 + a02 - a12) / 2, (a01 + a12 - a02) / 2, (a02 + a12 - a01) / 2])
            if r.min() > 0.05:
                break
        sigma = {k: (1 if v > 0 else -1) for k, v in d.items()}
        fun, m = C.make_residual(3, sigma)
        res = fun(C.pack(U, P, r))
        self.assertLess(float(np.max(np.abs(res[:m]))), 1e-12)


class TestSearch(unittest.TestCase):
    def test_search_finds_four(self):
        rng = np.random.default_rng(6)
        U, P = random_config(4, rng)
        sigma, chi = C.pattern_from_config([tuple(x) for x in U], [tuple(x) for x in P])
        with tempfile.TemporaryDirectory(prefix="cylreal-test-") as d:
            st = C.search_pattern("t4", 4, sigma, chi, rng, 120, 10, d, log=lambda m: None)
            self.assertGreaterEqual(st["candidates"], 1, st)
            self.assertEqual(st["outcome"], "CANDIDATE_FOUND")
            self.assertTrue(os.path.exists(os.path.join(d, "certificate_t4.json")))

    def test_candidate_rule(self):
        q = {"max_rel_touch": 1e-12, "min_sin": 0.1, "min_abs_det": 0.1, "r_ratio": 0.1}
        self.assertTrue(C.is_candidate(q))
        self.assertFalse(C.is_candidate(dict(q, min_abs_det=1e-5)))
        self.assertFalse(C.is_candidate(dict(q, max_rel_touch=1e-6)))


class TestNine(unittest.TestCase):
    def test_real_nine_touches(self):
        try:
            U, P, r = C.load_nine(os.environ.get("MV2_DATA_DIR", ""))
        except Exception as exc:  # network may be off in a sealed test
            self.skipTest("nine configuration not reachable: %r" % exc)
        sigma, chi = C.pattern_from_config([tuple(x) for x in U], [tuple(x) for x in P])
        U2, P2, r2 = C.normalise_config(U, P, r)
        q = C.quality(C.pack(U2, P2, r2), 9, sigma, chi)
        self.assertLess(q["max_rel_touch"], 1e-10, q)
        self.assertTrue(q["chi_kept"])
        self.assertGreater(q["min_abs_det"], 1e-3)


if __name__ == "__main__":
    unittest.main()
