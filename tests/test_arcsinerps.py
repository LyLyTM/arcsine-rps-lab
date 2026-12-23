import math
import unittest
from collections import Counter
from fractions import Fraction
from itertools import product

from arcsinerps.core import (
    arcsine_cdf,
    dp_marginal_bridge_series,
    dp_pair_series,
    enumerate_joint,
    excursion_count,
    fit_limit,
    ks_distance,
    last_zero_vs_lead_series,
    marginal_formula_even,
    marginals,
    moments,
    monte_carlo,
    pair_outcome,
    u2,
    variant_stats,
    walk_stats,
)


class TestStats(unittest.TestCase):
    def test_hand_examples(self):
        # all heads: A=n, B=n, C=0, D=0, Z=0
        self.assertEqual(walk_stats([1, 1, 1]), (3, 3, 0, 0, 0))
        # all tails: A=0, B=0 (never leads), C=n, D=n, Z=0
        self.assertEqual(walk_stats([-1, -1, -1]), (0, 0, 3, 3, 0))
        # S = 1,0,1,0: A=2, B=1 (first max), C=0, D=0, Z=4
        self.assertEqual(walk_stats([1, -1, 1, -1]), (2, 1, 0, 0, 4))
        # S = -1,0,-1,0: A=0, B=0, C=2, D=1, Z=4
        self.assertEqual(walk_stats([-1, 1, -1, 1]), (0, 0, 2, 1, 4))

    def test_variant_definitions(self):
        steps = [1, -1, 1, -1]
        self.assertEqual(variant_stats(steps, "strict", "first"), (2, 1, 0, 0))
        self.assertEqual(variant_stats(steps, "strict", "last"), (2, 3, 0, 4))
        self.assertEqual(variant_stats(steps, "nonstrict", "first"), (4, 1, 2, 0))


class TestEnumeration(unittest.TestCase):
    def test_marginals_coincide(self):
        for n in range(1, 11):
            margs = marginals(enumerate_joint(n), n)
            for i in range(1, 4):
                self.assertEqual(margs[i], margs[0], f"n={n} stat {i}")

    def test_diagonals_exactly_fair(self):
        for n in range(1, 11):
            counter = enumerate_joint(n)
            for i, j in ((0, 2), (1, 3)):
                win, tie, lose = pair_outcome(counter, i, j)
                self.assertEqual(win, lose, f"n={n} pair {i}{j}")
                self.assertEqual(win + tie + lose, 1)

    def test_cycle_and_margin_floor(self):
        for n in range(3, 11):
            counter = enumerate_joint(n)
            for i, j in ((0, 1), (1, 2), (2, 3), (3, 0)):
                win, tie, lose = pair_outcome(counter, i, j)
                self.assertGreater(win, lose, f"n={n} pair {i}{j}")
                self.assertGreaterEqual(win - lose, Fraction(1, 16))

    def test_margin_exactly_one_sixteenth_at_n4(self):
        counter = enumerate_joint(4)
        for i, j in ((0, 1), (1, 2)):
            win, tie, lose = pair_outcome(counter, i, j)
            self.assertEqual(win - lose, Fraction(1, 16))

    def test_no_cycle_below_n3(self):
        for n in (1, 2):
            counter = enumerate_joint(n)
            win, tie, lose = pair_outcome(counter, 0, 1)
            self.assertEqual(win, lose)

    def test_last_zero_support_and_endpoints(self):
        n = 10
        margs = marginals(enumerate_joint(n), n)
        z_dist = margs[4]
        self.assertTrue(all(k % 2 == 0 for k in z_dist))
        self.assertEqual(z_dist[0], z_dist[n])
        self.assertEqual(Fraction(z_dist[0], 2 ** n), u2(n // 2))

    def test_mean_lead_formula(self):
        # E[A] = (n - E[#zero times k>=1]) / 2 since A + C = n - #zeros
        n = 9
        counter = enumerate_joint(n)
        means, variances, corr = moments(counter)
        zero_times = Fraction(0)
        for steps in product((1, -1), repeat=n):
            s = 0
            zeros = 0
            for step in steps:
                s += step
                if s == 0:
                    zeros += 1
            zero_times += Fraction(zeros, 2 ** n)
        self.assertEqual(means[0], (n - zero_times) / 2)
        self.assertLess(means[0], Fraction(n, 2))
        self.assertEqual(means[4], Fraction(n - 1, 2))  # E[Z] = floor(n/2)

    def test_correlation_signs(self):
        counter = enumerate_joint(10)
        means, variances, corr = moments(counter)
        self.assertGreater(corr[0][1], 0.5)    # A-B positively correlated
        self.assertLess(corr[0][2], -0.85)     # A-C almost perfectly opposed
        self.assertLess(corr[1][3], -0.5)      # B-D opposed
        self.assertAlmostEqual(corr[0][1], corr[2][3], places=12)


class TestFormulaAndDP(unittest.TestCase):
    def test_marginal_formula_even(self):
        for n in (2, 4, 6, 8, 10):
            formula = marginal_formula_even(n)
            self.assertEqual(sum(formula), 1)
            margs = marginals(enumerate_joint(n), n)
            for j in range(n + 1):
                self.assertEqual(formula[j], Fraction(margs[0].get(j, 0), 2 ** n))

    def test_marginal_pairing(self):
        dist = marginal_formula_even(20)
        for k in range(1, 10):
            self.assertEqual(dist[2 * k], dist[2 * k + 1])
        self.assertEqual(dist[0], 2 * dist[1])

    def test_dp_pair_matches_enumeration(self):
        ab = dp_pair_series(12, "AB")
        bc = dp_pair_series(12, "BC")
        for n in range(1, 13):
            counter = enumerate_joint(n)
            self.assertEqual(ab[n - 1], pair_outcome(counter, 0, 1), f"AB n={n}")
            self.assertEqual(bc[n - 1], pair_outcome(counter, 1, 2), f"BC n={n}")

    def test_dp_margin_floor_to_40(self):
        for kind in ("AB", "BC"):
            series = dp_pair_series(40, kind)
            for n in range(3, 41):
                win, tie, lose = series[n - 1]
                self.assertGreaterEqual(win - lose, Fraction(1, 16), f"{kind} n={n}")

    def test_dp_marginal_matches_enumeration(self):
        dists, bridges = dp_marginal_bridge_series(12)
        for n in range(1, 13):
            margs = marginals(enumerate_joint(n), n)
            for j in range(n + 1):
                self.assertEqual(dists[n - 1][j], margs[0].get(j, 0))

    def test_excursion_count(self):
        self.assertEqual([excursion_count(l) for l in range(7)], [1, 2, 2, 4, 6, 12, 20])

    def test_last_zero_dp_matches_enumeration(self):
        series = last_zero_vs_lead_series(12)
        for n in range(1, 13):
            counter = enumerate_joint(n)
            self.assertEqual(series[n - 1], pair_outcome(counter, 4, 0), f"n={n}")

    def test_last_zero_approaches_limit_from_below(self):
        series = last_zero_vs_lead_series(100)
        win100 = float(series[99][0])
        self.assertGreater(win100, float(series[15][0]))
        self.assertLess(win100, 1 - 1 / math.pi)

    def test_biased_coin_float_dp(self):
        fair = dp_pair_series(20, "AB", p=0.5)[19]
        exact = dp_pair_series(20, "AB")[19]
        for got, want in zip(fair, exact):
            self.assertAlmostEqual(got, float(want), places=12)
        # heads-biased: B crushes C, but A still only edges B
        bc = dp_pair_series(40, "BC", p=0.6)[39]
        self.assertGreater(bc[0], 0.85)
        ab = dp_pair_series(48, "AB", p=0.75)[47]
        self.assertLess(abs(ab[0] - ab[2]), 0.01)  # margin collapses


class TestVariantsAndLimits(unittest.TestCase):
    def test_last_peak_destroys_identity(self):
        n = 8
        rows = [variant_stats(p, "strict", "last") for p in product((1, -1), repeat=n)]
        margs = [Counter(r[i] for r in rows) for i in range(4)]
        self.assertNotEqual(margs[1], margs[0])

    def test_nonstrict_last_is_dual_identity(self):
        n = 8
        rows = [variant_stats(p, "nonstrict", "last") for p in product((1, -1), repeat=n)]
        margs = [Counter(r[i] for r in rows) for i in range(4)]
        for i in range(1, 4):
            self.assertEqual(margs[i], margs[0])

    def test_arcsine_cdf_and_ks_decay(self):
        self.assertEqual(arcsine_cdf(0), 0.0)
        self.assertEqual(arcsine_cdf(1), 1.0)
        self.assertAlmostEqual(arcsine_cdf(0.5), 0.5, places=12)
        dists, _ = dp_marginal_bridge_series(100)
        ks25 = ks_distance(dists[24], 25)
        ks100 = ks_distance(dists[99], 100)
        self.assertLess(ks100, ks25)
        # KS * sqrt(n) is nearly constant (atom at 0 dominates)
        self.assertAlmostEqual(ks25 * 5, ks100 * 10, delta=0.05)

    def test_fit_limit_recovers_synthetic(self):
        ns = list(range(10, 200))
        values = [0.55 - 0.7 / math.sqrt(n) for n in ns]
        limit, slope = fit_limit(ns, values)
        self.assertAlmostEqual(limit, 0.55, places=9)
        self.assertAlmostEqual(slope, -0.7, places=9)

    def test_monte_carlo_reproducible_and_sane(self):
        first = monte_carlo(200, 2000, seed=42)
        second = monte_carlo(200, 2000, seed=42)
        self.assertEqual(first, second)
        self.assertGreater(first["BC"][0], 0.45)
        self.assertLess(first["BC"][0], 0.65)
        self.assertGreater(first["ZA"][0], first["ZB"][0])


if __name__ == "__main__":
    unittest.main()
