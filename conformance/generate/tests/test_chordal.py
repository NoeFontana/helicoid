"""`so3_chordal_mean` (docs/decisions/0122 decision 6): the reference on hand cases, its
cross-check against planted errors, and what each stratum draws."""

import unittest
from mpmath import mp, mpf

from gen import check_chordal, chordal, precision, so3
from gen.check_linalg import CrossCheckError
from gen.dense import det3
from gen.polar import unique
from gen.precision import is_binary32

precision.setup()
BY_NAME = {s.name: s for s in chordal.STRATA}


def record(quats, weights) -> dict:
    return {"q": [float(c) for q in quats for c in q], "w": [float(w) for w in weights]}


def angle(a: list, b: list):
    """The rotation angle between two quaternions, sign-free."""
    a, b = so3.normalize([mpf(c) for c in a]), so3.normalize([mpf(c) for c in b])
    return 2 * mp.acos(min(1, abs(sum(x * y for x, y in zip(a, b, strict=True)))))


class ReferenceTest(unittest.TestCase):
    def test_one_sample_is_its_own_mean_with_lambda_one(self):
        q = [0.5, -0.5, 0.5, 0.5]
        out = chordal.chordal_mean(record([q], [3]))
        self.assertEqual(out["lambda"], [1, 1, 1])
        self.assertLess(so3.norm([a - b for a, b in zip(out["q"], q, strict=True)]), mpf(10) ** -110)

    def test_three_half_turns_are_not_unique_and_read_d(self):
        """M = -I: sigma = (1, 1, 1), d = -1, lambda = (-1, 1, 1) / 3 and no reference rotation;
        without d it would read (1, 1, 1) / 3, the best-posed mean there is (0122 *Context*)."""
        out = chordal.chordal_mean(record([chordal.I, chordal.J, chordal.K], [1, 1, 1]))
        third = mpf(1) / 3
        self.assertEqual(out["q"], [0, 0, 0, 0])
        self.assertEqual(out["lambda"][0], -out["lambda"][1])
        for got, want in zip(out["lambda"], [-third, third, third], strict=True):
            self.assertLess(abs(got - want), mpf(10) ** -110)

    def test_two_rotations_average_to_the_midpoint(self):
        """Rz(0) and Rz(a), equal weights: the mean is Rz(a/2), sigma = (2, 2cos(a/2), 2cos(a/2))."""
        a = mpf("0.75")
        q1 = [mp.cos(a / 2), 0, 0, mp.sin(a / 2)]
        rec = record([[1, 0, 0, 0], q1], [1, 1])
        out = chordal.chordal_mean(rec)
        stored = mp.atan2(mpf(rec["q"][7]), mpf(rec["q"][4]))  # the stored half angle
        want = [mp.cos(stored / 2), 0, 0, mp.sin(stored / 2)]
        self.assertLess(so3.norm([x - y for x, y in zip(out["q"], want, strict=True)]), 1e-100)
        c = mp.cos(stored)
        for got, w in zip(out["lambda"], [c, c, 1], strict=True):
            self.assertLess(abs(got - w), mpf(10) ** -100)

    def test_the_weights_are_read_and_their_scale_is_not(self):
        quats = [[1, 0, 0, 0], [0.6, 0.8, 0, 0]]
        a = chordal.chordal_mean(record(quats, [1, 3]))
        b = chordal.chordal_mean(record(quats, [0.25, 0.75]))
        c = chordal.chordal_mean(record(quats, [3, 1]))
        self.assertEqual((a["q"], a["lambda"]), (b["q"], b["lambda"]))
        self.assertGreater(angle(a["q"], c["q"]), mpf("0.1"))

    def test_the_sum_is_of_the_normalized_stored_quaternions(self):
        M, W = chordal.exact_sum(record([[2, 0, 0, 0], [0, 0, 0, 3]], [1, 1]))
        self.assertEqual(W, 2)
        self.assertEqual(M, [[0, 0, 0], [0, 0, 0], [0, 0, 2]])

    def test_the_hurwitz_units_are_the_24_and_exact(self):
        units = [tuple(chordal.hurwitz(i)) for i in range(24)]
        self.assertEqual(len(set(units)), 24)
        for u in units:
            self.assertEqual(sum(mpf(c) ** 2 for c in u), 1)
            self.assertTrue(all(abs(mpf(c)) in (0, mpf(1) / 2, 1) for c in u))


class CheckTest(unittest.TestCase):
    def test_every_entry_is_checked_and_a_planted_error_is_caught(self):
        cases = [
            BY_NAME["spread:1e-1"].records()[0],
            BY_NAME["gap:1e-6"].records()[0],
            BY_NAME["det:neg"].records()[-1],
            BY_NAME["w:graded@f32"].records()[0],
        ]
        for rec in cases:
            good = chordal.chordal_mean(rec)
            check_chordal.so3_chordal_mean(rec, good)
            for key, values in good.items():
                for i in range(len(values)):
                    for size, ok in ((mpf(10) ** -95, False), (mpf(10) ** -110, True)):
                        bad = dict(good)
                        bad[key] = [v + (size if k == i else 0) for k, v in enumerate(values)]
                        if ok:
                            check_chordal.so3_chordal_mean(rec, bad)
                        else:
                            with self.assertRaises(CrossCheckError, msg=(key, i)):
                                check_chordal.so3_chordal_mean(rec, bad)

    def test_a_non_unique_mean_must_store_no_rotation(self):
        rec = record([chordal.I, chordal.J, chordal.K], [1, 1, 1])
        good = chordal.chordal_mean(rec)
        check_chordal.so3_chordal_mean(rec, good)
        with self.assertRaises(CrossCheckError):
            check_chordal.so3_chordal_mean(rec, {**good, "q": [mpf(0), mpf(1), mpf(0), mpf(0)]})
        # The conditioning without d: (|sigma3|, sigma2, sigma1) / W.
        lam = [-good["lambda"][0], *good["lambda"][1:]]
        with self.assertRaises(CrossCheckError):
            check_chordal.so3_chordal_mean(rec, {**good, "lambda": lam})


class StrataTest(unittest.TestCase):
    def test_the_catalogue_is_0122s_list_then_its_twins(self):
        names = [s.name for s in chordal.STRATA]
        own = [
            *(f"spread:{t}" for t in ("0", "1e-8", "1e-4", "1e-1", "1")),
            *(f"n:{n}" for n in (1, 2, 8, 64)),
            "gap:1e-6", "gap:0", "det:neg", "w:graded", "qsign",
        ]
        self.assertEqual(names, own + [f"{n}@f32" for n in own])
        self.assertTrue(all(s.count == 12 for s in chordal.STRATA))
        self.assertTrue(all(s.stream_of == s.name[:-4] for s in chordal.STRATA if s.f32))

    def test_every_f32_input_is_a_binary32_and_rounds_its_namesakes_draw(self):
        for s in chordal.STRATA:
            if not s.f32:
                continue
            twin = BY_NAME[s.name[:-4]].records()
            for a, b in zip(twin, s.records(), strict=True):
                self.assertTrue(all(is_binary32(x) for v in b.values() for x in v), s.name)
                self.assertEqual(len(a["q"]), len(b["q"]))
                for x, y in zip(a["q"], b["q"], strict=True):
                    self.assertLessEqual(abs(x - y), 2.0**-24 * max(abs(x), 2.0**-126), s.name)

    def test_a_cluster_is_within_its_spread_and_has_its_size(self):
        for name, n, spread in (
            ("spread:0", 16, 0), ("spread:1e-4", 16, 1e-4), ("spread:1", 16, 1),
            ("n:1", 1, 1e-2), ("n:64", 64, 1e-2), ("w:graded", 16, 1e-1),
        ):
            for rec in BY_NAME[name].records()[:3]:
                q = rec["q"]
                self.assertEqual(len(q), 4 * n)
                quats = [q[4 * i : 4 * i + 4] for i in range(n)]
                out = chordal.chordal_mean(rec)
                for p in quats:
                    # Within the spread of the centre, so within twice it of the mean.
                    self.assertLess(angle(p, out["q"]), 2 * spread + 1e-14, name)
                if spread == 0:
                    self.assertEqual(len({tuple(p) for p in quats}), 1)

    def test_the_weights_are_one_but_graded_ones(self):
        for s in chordal.STRATA:
            for rec in s.records()[:2]:
                graded = s.name.startswith("w:graded")
                self.assertEqual(rec["w"][0], 1.0)
                self.assertEqual(all(w == 1.0 for w in rec["w"]), not graded, s.name)
        weights = [w for rec in BY_NAME["w:graded"].records() for w in rec["w"]]
        self.assertTrue(min(weights) < 1e-11 and min(weights) >= 1e-12, min(weights))

    def test_qsign_negates_every_odd_sample(self):
        a, b = BY_NAME["n:8"], BY_NAME["qsign"]
        for rec in b.records()[:3]:
            q = rec["q"]
            for i in range(16):
                p, r = q[4 * i : 4 * i + 4], q[4 * (i + 1) % 64 : 4 * (i + 1) % 64 + 4]
                self.assertLess(angle(p, r), 0.03)
                dot = sum(x * y for x, y in zip(p, q[:4], strict=True))
                self.assertEqual(dot < 0, i % 2 == 1)
        self.assertNotEqual(a.records()[0]["q"][:4], b.records()[0]["q"][:4])

    def test_gap_plants_lambda1_plus_lambda2(self):
        for name, tol in (("gap:1e-6", 1e-9), ("gap:1e-6@f32", 0.1)):
            for rec in BY_NAME[name].records():
                lam = chordal.chordal_mean(rec)["lambda"]
                self.assertLess(abs((lam[0] + lam[1]) / mpf("1e-6") - 1), tol, name)
                self.assertGreater(lam[0], 0)

    def test_gap0_and_the_half_turns_are_exactly_not_unique(self):
        for name in ("gap:0", "gap:0@f32"):
            kinds = set()
            for rec in BY_NAME[name].records():
                M, _ = chordal.exact_sum(rec)
                self.assertFalse(unique(M), name)
                kinds.add(len(rec["w"]))
            self.assertEqual(kinds, {2, 3, 4})
        for name in ("det:neg", "det:neg@f32"):
            records = BY_NAME[name].records()
            for i, rec in enumerate(records):
                M, _ = chordal.exact_sum(rec)
                self.assertLess(det3(M), 0, name)
                self.assertEqual(unique(M), i >= chordal.N_HALF_TURNS, name)
                if i < chordal.N_HALF_TURNS:
                    gram = [[sum(M[k][a] * M[k][b] for k in range(3)) for b in range(3)] for a in range(3)]
                    self.assertEqual(gram, [[int(a == b) for b in range(3)] for a in range(3)])


if __name__ == "__main__":
    unittest.main()
