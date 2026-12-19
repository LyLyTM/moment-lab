import math
import unittest
from itertools import combinations, product

from moment_lab.core import (
    GF25, PrimeField, centered_moments, class_counts, construct_lemma41,
    coverage, d_k_q25, elementary_symmetric, invariant_m2, invariant_m3,
    missing_targets, moment_counts, power_sums, rs_distance,
    sigma_from_power_sums,
)


class TestTheoremRanges(unittest.TestCase):
    def test_m2_q13_all_k_in_range(self):
        # Paper's own q=13 enumeration case: k=4,5,6 give all 169 pairs.
        for k in (4, 5, 6):
            r = coverage(PrimeField(13), k, 2)
            self.assertEqual(r["covered"], 169)
            self.assertGreater(r["min_count"], 0)

    def test_m2_q17_q19_range(self):
        for q in (17, 19):
            for k in range(4, q - 3):
                if math.comb(q, k) > 300000:
                    continue
                self.assertEqual(coverage(PrimeField(q), k, 2)["missing"], 0)

    def test_m3_q19_range(self):
        for k in range(6, 14):
            self.assertEqual(coverage(PrimeField(19), k, 3)["missing"], 0)

    def test_m3_q23_k6(self):
        r = coverage(PrimeField(23), 6, 3)
        self.assertEqual(r["missing"], 0)
        self.assertEqual(r["min_count"], 4)


class TestSharpness(unittest.TestCase):
    def test_q11_k4_zero_target_missing(self):
        # Remark 3.3: N_4(F_11, (0,0), 2) = 0.
        c = moment_counts(PrimeField(11), 4, 2)
        self.assertEqual(c.get((0, 0), 0), 0)
        self.assertEqual(len(missing_targets(PrimeField(11), 4, 2)), 11)

    def test_q17_k3_and_k14(self):
        # Remark 3.3: -3 nonsquare in F_17.
        self.assertEqual(pow(-3 % 17, 8, 17), 16)
        c = moment_counts(PrimeField(17), 3, 2)
        self.assertEqual(c.get((0, 0), 0), 0)
        c14 = moment_counts(PrimeField(17), 14, 2)
        self.assertEqual(c14.get((0, 0), 0), 0)

    def test_q17_k6_m3_zero_missing(self):
        # Remark 4.4: N_6(F_17, (0,0,0), 3) = 0, only 17 targets missing.
        miss = missing_targets(PrimeField(17), 6, 3)
        self.assertEqual(len(miss), 17)
        self.assertIn((0, 0, 0), miss)

    def test_q19_k5_m3_zero_missing(self):
        # Remark 4.4: N_5(F_19, (0,0,0), 3) = N_14(...) = 0.
        for k in (5, 14):
            c = moment_counts(PrimeField(19), k, 3)
            self.assertEqual(c.get((0, 0, 0), 0), 0)

    def test_missing_m2_is_exactly_d_zero_class(self):
        for q, k in [(11, 4), (17, 3), (23, 3)]:
            miss = missing_targets(PrimeField(q), k, 2)
            self.assertEqual(len(miss), q)
            self.assertTrue(all(invariant_m2(q, k, b) == 0 for b in miss))

    def test_missing_m3_q17_k6_is_centered_zero(self):
        miss = missing_targets(PrimeField(17), 6, 3)
        self.assertTrue(all(centered_moments(17, 6, b) == (0, 0)
                            for b in miss))


class TestAffineInvariants(unittest.TestCase):
    def test_m2_count_depends_only_on_eta_d(self):
        for q, k in [(13, 4), (17, 5), (23, 6), (11, 4)]:
            groups = class_counts(q, k, 2)
            self.assertTrue(all(len(v) == 1 for v in groups.values()))

    def test_m3_count_depends_only_on_invariant(self):
        for q, k in [(19, 6), (23, 6), (17, 6), (19, 5)]:
            groups = class_counts(q, k, 3)
            self.assertTrue(all(len(v) == 1 for v in groups.values()),
                            (q, k, groups))

    def test_complement_symmetry(self):
        # N_{q-k}(F_q, -b, m) = N_k(F_q, b, m) for m < q-1.
        q, k, m = 17, 5, 3
        c = moment_counts(PrimeField(q), k, m)
        cc = moment_counts(PrimeField(q), q - k, m)
        for b in product(range(q), repeat=m):
            self.assertEqual(c.get(b, 0),
                             cc.get(tuple((-x) % q for x in b), 0))


class TestNewton(unittest.TestCase):
    def test_sigma_from_power_sums(self):
        p = 23
        for subset in combinations(range(p), 6):
            ps = power_sums(PrimeField(p), subset, 3)
            sig = elementary_symmetric(p, subset)
            self.assertEqual(sigma_from_power_sums(p, ps), sig[:3])
            break
        rng_subsets = [tuple(range(i, i + 6)) for i in range(0, 17, 4)]
        for subset in rng_subsets:
            ps = power_sums(PrimeField(p), subset, 3)
            sig = elementary_symmetric(p, subset)
            self.assertEqual(sigma_from_power_sums(p, ps), sig[:3])


class TestConstruction(unittest.TestCase):
    def test_lemma41_form_q23_all_targets(self):
        # Lemma 4.1 needs q >= 179 in the proof; the form already
        # succeeds for every target at q = 23.
        for b in product(range(23), repeat=3):
            s = construct_lemma41(23, b)
            self.assertIsNotNone(s, b)
            self.assertEqual(power_sums(PrimeField(23), s, 3), b)

    def test_lemma41_form_fails_somewhere_q19(self):
        fails = [b for b in product(range(19), repeat=3)
                 if construct_lemma41(19, b) is None]
        self.assertGreater(len(fails), 0)


class TestQ25(unittest.TestCase):
    def test_dk_table_matches_paper(self):
        self.assertEqual([d_k_q25(k) for k in range(6, 13)],
                         [230, 390, 635, 995, 1515, 2255, 3290])
        margins = [math.comb(25, k) - 624 * d_k_q25(k) for k in range(6, 13)]
        self.assertEqual(margins, [33580, 237340, 685335, 1422095,
                                   2323400, 3050280, 3147340])

    def test_gf25_m2_coverage_k4(self):
        r = coverage(GF25(), 4, 2)
        self.assertEqual(r["missing"], 0)


class TestDeepHoles(unittest.TestCase):
    def test_standard_word_is_deep_hole(self):
        # x^k word vs RS_k over F_13: distance q-k (covering radius).
        for k in (4, 5, 6):
            word = [pow(x, k, 13) for x in range(13)]
            self.assertEqual(rs_distance(13, k, word), 13 - k)

    def test_codeword_distance_zero(self):
        word = [(3 + 2 * x + x * x) % 13 for x in range(13)]
        self.assertEqual(rs_distance(13, 4, word), 0)


if __name__ == "__main__":
    unittest.main()
