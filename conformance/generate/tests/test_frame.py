"""`so3_from_x_z` and `so3_from_x_z_jac` (docs/decisions/0123 decision 6): the reference on hand
cases, its cross-checks against planted errors, and what each stratum draws."""

import math
import unittest
from fractions import Fraction

from mpmath import mp, mpf

from gen import check_frame, frame, precision, so3
from gen.check_linalg import CrossCheckError
from gen.fmt import Mat
from gen.precision import is_binary32

precision.setup()
BY_NAME = {s.name: s for s in frame.STRATA}


def close(a, b, tol=mpf(10) ** -100) -> bool:
    return all(abs(x - y) <= tol for x, y in zip(a, b, strict=True))


class ReferenceTest(unittest.TestCase):
    def test_the_axes_are_the_identity_frame(self):
        out = frame.from_x_z({"x": [2.0, 0.0, 0.0], "z": [0.0, 0.0, 0.5]})
        self.assertEqual((out["sin"], out["valid"]), (1, 1))
        self.assertTrue(close(out["q"], [1, 0, 0, 0]))

    def test_the_hint_keeps_only_its_part_off_x_and_the_frame_is_right_handed(self):
        """x = 3 e_y, z = e_y + e_z: x^ = e_y, z^ = e_z, y^ = z^ x x^ = e_z x e_y = -e_x."""
        out = frame.from_x_z({"x": [0.0, 3.0, 0.0], "z": [0.0, 1.0, 1.0]})
        R = so3.rot(out["q"])
        cols = [[R[i][j] for i in range(3)] for j in range(3)]
        self.assertTrue(close(cols[0], [0, 1, 0]) and close(cols[1], [-1, 0, 0]))
        self.assertTrue(close(cols[2], [0, 0, 1]))
        self.assertLess(abs(out["sin"] - 1 / mp.sqrt(2)), mpf(10) ** -110)

    def test_the_jacobians_are_so17s_at_a_hand_point(self):
        """x = e_x, z = (1, 0, 1): psi = pi/4, cot = 1, |x| = 1, |z| sin psi = 1."""
        out = frame.from_x_z_jac({"x": [1.0, 0.0, 0.0], "z": [1.0, 0.0, 1.0]})
        rows = lambda m: [[m.data[3 * j + i] for j in range(3)] for i in range(3)]
        # y^ = e_y, z^ = e_z, R = I: left and right agree.
        want_x = [[0, 1, 0], [0, 0, -1], [0, 1, 0]]
        want_z = [[0, -1, 0], [0, 0, 0], [0, 0, 0]]
        for key, want in (("Jx_r", want_x), ("Jx_l", want_x), ("Jz_r", want_z), ("Jz_l", want_z)):
            got = rows(out[key])
            self.assertTrue(all(close(g, w) for g, w in zip(got, want)), (key, got))

    def test_degenerate_and_nonfinite_inputs_store_no_frame(self):
        for x, z in (
            ([1.0, 2.0, 3.0], [-3.0, -6.0, -9.0]),
            ([0.0, -0.0, 0.0], [1.0, 2.0, 3.0]),
            ([1.0, 2.0, 3.0], [0.0, 0.0, 0.0]),
            ([1.0, math.nan, 3.0], [1.0, 0.0, 0.0]),
            ([1.0, 0.0, 0.0], [math.inf, 0.0, 0.0]),
        ):
            out = frame.from_x_z({"x": x, "z": z})
            self.assertEqual((out["q"], out["sin"], out["valid"]), ([0] * 4, 0, 0))
            jac = frame.from_x_z_jac({"x": x, "z": z})
            self.assertTrue(all(c == 0 for k in frame.FIELDS for c in jac[k].data))


class CheckTest(unittest.TestCase):
    def cases(self):
        yield BY_NAME["psi:1e-1"].records()[0]
        yield BY_NAME["psi:pi-1e-4"].records()[1]
        yield BY_NAME["scale:x:1e-30@f32"].records()[0]

    def test_every_output_is_checked_and_a_planted_error_is_caught(self):
        for rec in self.cases():
            for evaluate, check in (
                (frame.from_x_z, check_frame.so3_from_x_z),
                (frame.from_x_z_jac, check_frame.so3_from_x_z_jac),
            ):
                good = evaluate(rec)
                check(rec, good)
                for key, value in good.items():
                    if key == "valid":
                        with self.assertRaises(CrossCheckError, msg=key):
                            check(rec, {**good, key: mpf(0)})
                        continue
                    data = value.data if isinstance(value, Mat) else value
                    data = data if isinstance(data, list) else [data]
                    for i in range(len(data)):
                        size = max([abs(d) for d in data] + [mpf(1)])
                        step = mpf(10) ** -50 * size
                        bad = [d + (step if k == i else 0) for k, d in enumerate(data)]
                        bad = Mat(value.shape, bad) if isinstance(value, Mat) else bad
                        bad = bad if isinstance(value, (list, Mat)) else bad[0]
                        with self.assertRaises(CrossCheckError, msg=(key, i)):
                            check(rec, {**good, key: bad})

    def test_a_degenerate_record_must_be_zero(self):
        rec = BY_NAME["exact:parallel"].records()[0]
        good = frame.from_x_z(rec)
        check_frame.so3_from_x_z(rec, good)
        with self.assertRaises(CrossCheckError):
            check_frame.so3_from_x_z(rec, {**good, "valid": mpf(1)})
        with self.assertRaises(CrossCheckError):
            check_frame.so3_from_x_z(rec, {**good, "q": [mpf(1), 0, 0, 0]})


class StrataTest(unittest.TestCase):
    def test_the_catalogue_is_0123s_list(self):
        names = [s.name for s in frame.STRATA]
        own = [
            *(f"psi:{p}" for p in ("1e-12", "1e-8", "1e-4", "1e-1", "pi/2", "pi-1e-4", "pi-1e-8")),
            "scale:x:1e-150", "scale:x:1e150", "scale:z:1e-150", "scale:z:1e150", "scale:both:1e150",
            "exact:parallel", "exact:zero-x", "exact:zero-z", "nonfinite",
        ]
        f32 = [
            *(f"psi:{p}@f32" for p in ("1e-6", "1e-4", "1e-1", "pi/2", "pi-1e-4")),
            "scale:x:1e-30@f32", "scale:x:1e30@f32", "scale:z:1e-30@f32", "scale:z:1e30@f32",
            "scale:both:1e30@f32",
            *(f"{n}@f32" for n in ("exact:parallel", "exact:zero-x", "exact:zero-z", "nonfinite")),
        ]
        self.assertEqual(names, own + f32)
        self.assertTrue(all(s.count == 12 for s in frame.STRATA))

    def test_every_f32_input_is_a_binary32(self):
        for s in frame.STRATA:
            if s.f32:
                for rec in s.records():
                    for c in rec["x"] + rec["z"]:
                        self.assertTrue(is_binary32(c) or math.isnan(c), (s.name, c))

    def test_psi_strata_hold_their_angle(self):
        for name, psi, tol in (
            ("psi:1e-12", mpf("1e-12"), 1e-3),
            ("psi:pi-1e-8", mpf("1e-8"), 1e-6),
            ("psi:1e-6@f32", mpf("1e-6"), 0.3),
            ("psi:pi/2", mpf(1), 1e-14),
        ):
            for rec in BY_NAME[name].records():
                s = frame.from_x_z(rec)["sin"]
                self.assertLess(abs(s / psi - 1), tol, (name, s))

    def test_scale_strata_scale_their_input(self):
        n = lambda v: math.sqrt(sum(c * c for c in v))
        for name, which, k in (
            ("scale:x:1e-150", "x", 1e-150), ("scale:z:1e150", "z", 1e150),
            ("scale:both:1e30@f32", "x", 1e30), ("scale:both:1e30@f32", "z", 1e30),
        ):
            for rec in BY_NAME[name].records():
                self.assertTrue(0.49 * k <= n(rec[which]) <= 2.01 * k, (name, rec))
                self.assertEqual(frame.from_x_z(rec)["valid"], 1)

    def test_the_exact_strata_are_degenerate_in_rationals(self):
        for name in ("exact:parallel", "exact:zero-x", "exact:zero-z", "nonfinite"):
            for twin in ("", "@f32"):
                recs = BY_NAME[name + twin].records()
                self.assertTrue(all(not frame.valid(r) for r in recs), name)
        ratios = set()
        for rec in BY_NAME["exact:parallel"].records():
            k = next(i for i, c in enumerate(rec["x"]) if c != 0)
            r = Fraction(rec["z"][k]) / Fraction(rec["x"][k])
            ratios.add(r.numerator not in (1, -1))
            self.assertTrue(all(Fraction(a) == r * Fraction(b) for a, b in zip(rec["z"], rec["x"])))
        self.assertEqual(ratios, {False, True})  # powers of two and general exact ratios
        kinds = {
            (slot, str(v))
            for rec in BY_NAME["nonfinite"].records()
            for slot, v in enumerate(rec["x"] + rec["z"])
            if not math.isfinite(v)
        }
        self.assertEqual({k[1] for k in kinds}, {"nan", "inf", "-inf"})
        self.assertEqual({k[0] for k in kinds}, set(range(6)))


if __name__ == "__main__":
    unittest.main()
