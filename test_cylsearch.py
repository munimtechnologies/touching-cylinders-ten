# Copyright 2026 Munim, Inc. Licensed under the Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
import math
import unittest

import numpy as np

import cylsearch as cs


def pack(p, u, r=None):
    parts = [np.asarray(p, float).ravel(), np.asarray(u, float).ravel()]
    if r is not None:
        parts.append(np.log(np.asarray(r, float)))
    return np.concatenate(parts)


# three unit cylinders along x, y and z that touch pairwise
P3 = [[0, 0, 1], [0, 0, -1], [2, 2, 0]]
U3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]


class TestGeometry(unittest.TestCase):
    def test_distance_of_skew_lines(self):
        ii, jj = cs.pair_index(2)
        d, s = cs.axis_distances(np.array([[0, 0, 0], [5, 7, 2]], float),
                                 np.array([[1, 0, 0], [0, 1, 0]], float), ii, jj)
        self.assertAlmostEqual(d[0], 2.0, places=12)
        self.assertAlmostEqual(s[0], 1.0, places=12)

    def test_three_touching_unit_cylinders_equal(self):
        ii, jj = cs.pair_index(3)
        res = cs.residuals(pack(P3, U3), 3, True, ii, jj)
        self.assertLess(np.max(np.abs(res)), 1e-12)

    def test_three_touching_free_radii(self):
        ii, jj = cs.pair_index(3)
        res = cs.residuals(pack(P3, U3, [1, 1, 1]), 3, False, ii, jj)
        self.assertLess(np.max(np.abs(res)), 1e-12)
        res = cs.residuals(pack(P3, U3, [1.5, 0.5, 1]), 3, False, ii, jj)
        # pair (0,1): distance 2 = 1.5 + 0.5 still touches; the others do not
        self.assertLess(abs(res[0]), 1e-12)
        self.assertGreater(abs(res[1]), 0.1)

    def test_direction_length_does_not_matter(self):
        ii, jj = cs.pair_index(3)
        u = np.array(U3, float) * np.array([[0.3], [1.7], [1.1]])
        res = cs.residuals(pack(P3, u), 3, True, ii, jj)
        self.assertLess(np.max(np.abs(res)), 1e-12)

    def test_describe_flags_parallel_axes(self):
        ii, jj = cs.pair_index(3)
        u = [[1, 0, 0], [1, 1e-6, 0], [0, 0, 1]]
        info = cs.describe(pack(P3, u), 3, True, ii, jj)
        self.assertFalse(info["nondegenerate"])
        info = cs.describe(pack(P3, U3), 3, True, ii, jj)
        self.assertTrue(info["nondegenerate"])
        self.assertLess(info["max_abs_residual"], 1e-12)

    def test_describe_flags_radius_ratio(self):
        ii, jj = cs.pair_index(3)
        info = cs.describe(pack(P3, U3, [50.0, 0.011, 1.0]), 3, False, ii, jj)
        self.assertFalse(info["nondegenerate"])


class TestSolver(unittest.TestCase):
    def test_thread_limits_are_set(self):
        import os
        self.assertEqual(os.environ.get("OPENBLAS_NUM_THREADS"), "1")
        self.assertEqual(os.environ.get("OMP_NUM_THREADS"), "1")

    def test_starts_are_reproducible(self):
        a = cs.solve_one(("n7_equal", 3))
        b = cs.solve_one(("n7_equal", 3))
        self.assertNotIn("error", a)
        self.assertEqual(a["max_abs_residual"], b["max_abs_residual"])

    def test_finds_five_equal_cylinders(self):
        # five equal cylinders: 14 unknowns, 10 equations, so solutions are plentiful
        cs.CASES["t5"] = (5, True, 40, 120, "unit test")
        cs.CASE_ID["t5"] = 9
        try:
            rows = [cs.solve_one(("t5", k)) for k in range(40)]
        finally:
            del cs.CASES["t5"]
            del cs.CASE_ID["t5"]
        good = [r for r in rows if "error" not in r and r["nondegenerate"]
                and r["max_abs_residual"] < cs.TOL_SOLUTION]
        self.assertGreaterEqual(len(good), 1)
        # check one solution independently of the solver's own bookkeeping
        x = np.array(good[0]["x"])
        p = x[:15].reshape(5, 3)
        u = x[15:30].reshape(5, 3)
        u = u / np.linalg.norm(u, axis=1)[:, None]
        for i in range(5):
            for j in range(i + 1, 5):
                c = np.cross(u[i], u[j])
                d = abs(np.dot(p[i] - p[j], c)) / np.linalg.norm(c)
                self.assertAlmostEqual(d, 2.0, places=8)


class TestVerdict(unittest.TestCase):
    def s(self, done, found):
        return {"starts_done": done, "solutions_found": found}

    def test_none_found_needs_all_gates(self):
        v = cs.verdict({"n7_equal": self.s(2000, 30), "n9_free": self.s(6000, 50),
                        "n8_equal": self.s(20000, 0), "n10_free": self.s(60000, 0)})
        self.assertEqual(v["verdict"], "NONE_FOUND")
        self.assertTrue(v["validated"])

    def test_unvalidated_when_a_control_fails(self):
        v = cs.verdict({"n7_equal": self.s(2000, 0), "n9_free": self.s(6000, 50),
                        "n8_equal": self.s(20000, 0), "n10_free": self.s(60000, 0)})
        self.assertEqual(v["verdict"], "SEARCH_UNVALIDATED")
        v = cs.verdict({"n7_equal": self.s(2000, 5), "n9_free": self.s(6000, 50),
                        "n8_equal": self.s(20000, 0), "n10_free": self.s(900, 0)})
        self.assertEqual(v["verdict"], "SEARCH_UNVALIDATED")
        # the v1 outcome: too few starts everywhere, nothing found
        v = cs.verdict({"n7_equal": self.s(1, 0), "n9_free": self.s(1, 0),
                        "n8_equal": self.s(33, 0), "n10_free": self.s(0, 0)})
        self.assertEqual(v["verdict"], "SEARCH_UNVALIDATED")

    def test_candidate(self):
        v = cs.verdict({"n7_equal": self.s(2000, 5), "n9_free": self.s(6000, 50),
                        "n8_equal": self.s(20000, 0), "n10_free": self.s(60000, 1)})
        self.assertEqual(v["verdict"], "CANDIDATE_FOUND")
        v = cs.verdict({"n7_equal": self.s(2000, 5), "n9_free": self.s(6000, 50),
                        "n8_equal": self.s(20000, 2), "n10_free": self.s(60000, 1)})
        self.assertEqual(v["verdict"], "CANDIDATE_UNTRUSTED")


if __name__ == "__main__":
    unittest.main()
