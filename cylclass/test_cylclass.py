# SPDX-License-Identifier: Apache-2.0
# Unit tests for cylclass.py -- MV2, Munim, Inc. Written with AI agents.
import itertools
import os
import tempfile
import time
import unittest

import numpy as np

import cylclass as cc
import cylreal

_NINE = {}


def black_nine():
    if not _NINE:
        with tempfile.TemporaryDirectory(prefix="mv2-cylclass-test-") as d:
            U, P, r = cylreal.normalise_config(*cylreal.load_nine(d))
        sd, chi = cylreal.pattern_from_config(U, P)
        _NINE.update(U=np.asarray(U, float), P=np.asarray(P, float), r=np.asarray(r, float),
                     S=cc.mat_from_sigdict(sd, 9), chi={tuple(sorted(k)): int(v) * cc.perm_parity(k)
                                                        for k, v in chi.items()})
    return _NINE


def random_relabel(S, rng):
    n = len(S)
    pi = rng.permutation(n)
    f = rng.choice([-1, 1], size=n)
    T = np.zeros_like(S)
    for i, j in itertools.combinations(range(n), 2):
        T[pi[i], pi[j]] = T[pi[j], pi[i]] = f[i] * f[j] * S[i, j]
    return T


class TestVerifierPlumbing(unittest.TestCase):
    def test_patch(self):
        src = 'a\n    std::cout << (m < 10 ? " " : "") << m << " points: "\n    << x;\nlevel = nextLevel;'
        out = cc.patch_source(src)
        lines = out.split("\n")
        self.assertEqual(lines[1], cc.DUMP_LINE)
        self.assertIn(cc.PRINT_MARK, lines[2])
        with self.assertRaises(ValueError):
            cc.patch_source("nothing here")

    def test_parse_and_counts(self):
        txt = "Part 1. blah\n 3 points:  2 survive\n" + "".join(
            "%2d points: %2d survive\n" % mk for mk in cc.PART1[1:6]) + "SURV 9 5\nSURV 9 7\n 9 points: 25 survive\n" \
            "SURV 10 3\n10 points:  4 survive\n11 points:  0 survive\n\nPart 1 is proved.\n\nPart 2. " + "".join(
            "%2d points: %2d survive\n" % mk for mk in cc.PART2)
        counts, surv = cc.parse_output(txt)
        self.assertTrue(cc.counts_ok(counts))
        self.assertEqual(surv, {9: [5, 7], 10: [3]})
        self.assertFalse(cc.counts_ok(counts[:-1]))

    def test_decode(self):
        S = cc.decode(0, 4)
        self.assertTrue((S[np.triu_indices(4, 1)] == 1).all())
        S = cc.decode(1, 4)        # bit 0 = pair (1,2)
        self.assertEqual(S[1, 2], -1)
        self.assertEqual(S[2, 1], -1)
        S = cc.decode(1 << 2, 4)   # pairs (1,2),(1,3),(2,3): bit 2 = (2,3)
        self.assertEqual(S[2, 3], -1)
        self.assertEqual(int((S == -1).sum()), 2)
        self.assertEqual(S[0, 3], 1)


class TestSigns(unittest.TestCase):
    def test_parity(self):
        self.assertEqual(cc.perm_parity((0, 1, 2)), 1)
        self.assertEqual(cc.perm_parity((1, 0, 2)), -1)
        self.assertEqual(cc.perm_parity((2, 0, 1)), 1)

    def test_p1_random_lines(self):
        rng = np.random.default_rng(1)
        for _ in range(5):
            U = rng.normal(size=(7, 3))
            P = rng.normal(size=(7, 3))
            sd, chi = cylreal.pattern_from_config(U, P)
            chid = {tuple(sorted(k)): int(v) * cc.perm_parity(k) for k, v in chi.items()}
            self.assertTrue(cc.p1_holds(7, cc.chi_fn(chid)))

    def test_black_nine_admissible(self):
        B = black_nine()
        chi = cc.chi_fn(B["chi"])
        self.assertTrue(cc.p1_holds(9, chi))
        self.assertTrue(cc.p2_holds(B["S"], chi))
        A = cc.Admiss(9)
        self.assertTrue(A.satisfied_by(B["S"], B["chi"]))
        self.assertTrue(A.satisfied_by(-B["S"], B["chi"]))   # P2 is invariant under sigma -> -sigma
        ok, chid = A.admissible(B["S"])
        self.assertTrue(ok)
        self.assertTrue(cc.p1_holds(9, cc.chi_fn(chid)) and cc.p2_holds(B["S"], cc.chi_fn(chid)))

    def test_own_counts_small(self):
        dl = time.time() + 600
        r5 = cc.own_counts(5, dl)
        self.assertEqual((r5["classes_all"], r5["classes_admissible"]), (7, 5))
        r6 = cc.own_counts(6, dl)
        self.assertEqual((r6["classes_all"], r6["classes_admissible"]), (16, 10))


class TestIso(unittest.TestCase):
    def test_iso_and_switching(self):
        rng = np.random.default_rng(2)
        for n in (7, 9, 10):
            S = rng.choice([-1, 1], size=(n, n))
            S = np.triu(S, 1)
            S = S + S.T
            T = random_relabel(S, rng)
            pi = cc.find_iso(S, T)
            self.assertIsNotNone(pi)
            self.assertIsNotNone(cc.switching(S, T, pi))

    def test_non_iso(self):
        S = np.ones((7, 7), dtype=int)
        np.fill_diagonal(S, 0)
        T = S.copy()
        T[0, 1] = T[1, 0] = -1
        self.assertIsNone(cc.find_iso(S, T))
        self.assertEqual(cc.classify(T, [S, T])[0], 1)

    def test_load_models(self):
        with tempfile.TemporaryDirectory(prefix="mv2-cylclass-test-") as d:
            p = os.path.join(d, "m.json")
            with open(p, "w") as f:
                f.write('{"a": {"sigma": {"0,1": 1, "0,2": -1, "1,2": 1}, "chi": {}}, "b": {}}')
            m = cc.load_models(p)
        self.assertEqual(len(m), 1)
        self.assertEqual(m[0][1], 3)
        self.assertEqual(m[0][2][0, 2], -1)


class TestRealisation(unittest.TestCase):
    def test_map_config_keeps_touching(self):
        B = black_nine()
        rng = np.random.default_rng(3)
        T = random_relabel(B["S"], rng)
        m = cc.map_config(B["U"], B["P"], B["r"], B["S"], T)
        self.assertIsNotNone(m)
        q = cc.fq(cylreal.quality(cylreal.pack(*m), 9, cc.sigdict(T)))
        self.assertLess(q["max_rel_touch"], 1e-10)
        sd2, _ = cylreal.pattern_from_config(m[0], m[1])
        self.assertTrue((cc.mat_from_sigdict(sd2, 9) == T).all())

    def test_perturbed_converges(self):
        B = black_nine()
        rng = np.random.default_rng(4)
        x0 = cylreal.pack(B["U"] + 1e-4 * rng.normal(size=(9, 3)), B["P"], B["r"])
        x = cylreal.touching_search(x0, 9, cc.sigdict(B["S"]))
        q = cc.fq(cylreal.quality(x, 9, cc.sigdict(B["S"])))
        self.assertTrue(cylreal.is_candidate(q), q)

    def test_search_smoke(self):
        B = black_nine()
        rng = np.random.default_rng(5)
        with tempfile.TemporaryDirectory(prefix="mv2-cylclass-test-") as d:
            st = cc.search_class("smoke", B["S"], 20.0, 2, 1, rng, d)
        self.assertEqual(st["errors"], 0, st.get("first_error"))
        self.assertGreaterEqual(st["seeds"] + st["lp_attempts"], 1)


if __name__ == "__main__":
    unittest.main()
