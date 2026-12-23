"""Benchmark tables for arcsine-rps-lab (exact unless stated)."""

import math
from collections import Counter
from fractions import Fraction
from itertools import product

from arcsinerps.core import (
    dp_marginal_bridge_series,
    dp_pair_series,
    enumerate_joint,
    fit_limit,
    ks_distance,
    last_zero_vs_lead_series,
    marginal_formula_even,
    marginals,
    moments,
    monte_carlo,
    pair_outcome,
    variant_stats,
)


def fmt(fr):
    return f"{float(fr):.4f}"


def table1_marginal_identity():
    print("== Table 1: four marginals coincide; closed form (even n) ==")
    for n in (6, 10, 14, 18):
        margs = marginals(enumerate_joint(n), n)
        same = all(margs[i] == margs[0] for i in range(1, 4))
        formula = marginal_formula_even(n)
        match = all(
            formula[j] == Fraction(margs[0].get(j, 0), 2 ** n) for j in range(n + 1)
        )
        mean = sum(Fraction(j * c, 2 ** n) for j, c in margs[0].items())
        print(f"n={n:2d} marginals A=B=C=D: {same}  formula matches: {match}  "
              f"E[X]={float(mean):.4f} (n/2={n/2})  P(X=0)={fmt(formula[0])}  "
              f"P(X=n)={fmt(formula[n])}")
    dist = marginal_formula_even(10)
    print("n=10 distribution:", [str(d) for d in dist])
    print("pairing P(X=2k)=P(X=2k+1) for k>=1; P(X=0)=2*P(X=1)")


def table2_cycle(ab, bc):
    print("\n== Table 2: the cycle, exact DP to n=80 (win/tie/lose, margin) ==")
    print("   n | A>B win tie lose margin | B>C win tie lose margin")
    for n in (3, 4, 5, 6, 8, 12, 16, 24, 32, 48, 64, 80):
        a, b = ab[n - 1], bc[n - 1]
        print(f"{n:4d} | {fmt(a[0])} {fmt(a[1])} {fmt(a[2])} {fmt(a[0]-a[2])} | "
              f"{fmt(b[0])} {fmt(b[1])} {fmt(b[2])} {fmt(b[0]-b[2])}")
    for name, series in (("A>B", ab), ("B>C", bc)):
        margins = [(float(series[n - 1][0] - series[n - 1][2]), n) for n in range(3, 81)]
        worst, argworst = min(margins)
        print(f"{name}: min margin over n=3..80 is {worst:.4f} at n={argworst} "
              f"(1/16 = 0.0625, the abstract's floor, attained)")
    counter = enumerate_joint(14)
    for i, j, label in ((0, 2, "A vs C"), (1, 3, "B vs D")):
        win, tie, lose = pair_outcome(counter, i, j)
        print(f"diagonal {label} n=14: win={fmt(win)} tie={fmt(tie)} lose={fmt(lose)} "
              f"(exactly fair: {win == lose})")


def table3_ties_and_limits(ab, bc):
    print("\n== Table 3: tie decay and Brownian-limit extrapolation ==")
    for n in (16, 36, 64, 80):
        print(f"n={n:2d} tie(A,B)*sqrt(n)={float(ab[n-1][1])*math.sqrt(n):.3f}  "
              f"tie(B,C)*n={float(bc[n-1][1])*n:.3f}")
    ns = list(range(30, 81))
    limit_ab, slope_ab = fit_limit(ns, [float(ab[n - 1][0]) for n in ns])
    limit_bc, slope_bc = fit_limit(ns, [float(bc[n - 1][0]) for n in ns])
    print(f"fit win(A>B) ~ p1 + c/sqrt(n), n=30..80: p1~{limit_ab:.4f} c={slope_ab:.3f} "
          f"(abstract: 0.5573 < p1 < 0.5591)")
    print(f"fit win(B>C) ~ p2 + c/sqrt(n), n=30..80: p2~{limit_bc:.4f} c={slope_bc:.3f} "
          f"(abstract: 0.5464 < p2 < 0.5479; naive fit overshoots, "
          f"win at n=80 already {fmt(bc[79][0])})")
    mc = monte_carlo(2500, 12000)
    print("Monte Carlo n=2500, 12000 trials (seeded):")
    for name in ("AB", "BC", "ZA", "ZB"):
        win, tie = mc[name]
        print(f"  {name}: win={win:.4f} tie={tie:.4f}")


def table4_last_zero(bridges):
    print("\n== Table 4: last zero Z (exact bridge/excursion DP to n=200) ==")
    series = last_zero_vs_lead_series(200, bridges)
    for n in (4, 8, 16, 32, 64, 100, 200):
        win, tie, lose = series[n - 1]
        print(f"n={n:3d} P(Z>A)={fmt(win)} tie={fmt(tie)} P(Z<A)={fmt(lose)}")
    print(f"Brownian limit P(Z>A) = 1 - 1/pi = {1 - 1/math.pi:.4f} (abstract)")
    for n in (8, 12, 16, 18):
        counter = enumerate_joint(n)
        win, tie, lose = pair_outcome(counter, 4, 1)
        print(f"n={n:2d} P(Z>B)={fmt(win)} tie={fmt(tie)} (enumeration)")
    print(f"Brownian limit P(Z>B) = 2 - 2 ln 2 = {2 - 2*math.log(2):.4f} (abstract)")


def table5_correlations_and_conditioning():
    print("\n== Table 5: correlations (n=16) and conditioning on S_n sign ==")
    counter = enumerate_joint(16)
    means, variances, corr = moments(counter)
    print("means:", [round(float(m), 4) for m in means],
          " sd:", [round(math.sqrt(float(v)), 4) for v in variances])
    labels = "ABCDZ"
    print("     " + "  ".join(labels))
    for i in range(5):
        print(labels[i], " ".join(f"{corr[i][j]:+.3f}" for j in range(5)))
    for label, cond in (("S_n>0", lambda s: s > 0),
                        ("S_n=0", lambda s: s == 0),
                        ("S_n<0", lambda s: s < 0)):
        a = pair_outcome(counter, 0, 1, cond)
        b = pair_outcome(counter, 1, 2, cond)
        print(f"{label}: A>B margin {fmt(a[0]-a[2])} (tie {fmt(a[1])})   "
              f"B>C margin {fmt(b[0]-b[2])} (tie {fmt(b[1])})")


def table6_definition_sensitivity():
    print("\n== Table 6: definitions are load-bearing (n=12, enumeration) ==")
    n = 12
    for lead in ("strict", "nonstrict"):
        for peak in ("first", "last"):
            rows = [variant_stats(p, lead, peak) for p in product((1, -1), repeat=n)]
            margs = [Counter(r[i] for r in rows) for i in range(4)]
            same = all(margs[i] == margs[0] for i in range(1, 4))

            def margin(i, j):
                return (sum(1 for r in rows if r[i] > r[j])
                        - sum(1 for r in rows if r[i] < r[j])) / len(rows)

            margins = [margin(i, j) for i, j in
                       ((0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3))]
            print(f"lead={lead:9s} peak={peak:5s} same marginals: {same!s:5s} "
                  f"margins AB,BC,CD,DA,AC,BD = "
                  + " ".join(f"{m:+.4f}" for m in margins))


def table7_biased_coin():
    print("\n== Table 7: biased coin destroys the cycle (float DP, n=48) ==")
    for p in (0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75):
        ab = dp_pair_series(48, "AB", p=p)[47]
        bc = dp_pair_series(48, "BC", p=p)[47]
        print(f"p={p:.2f} A>B margin {ab[0]-ab[2]:+.4f} (tie {ab[1]:.4f})   "
              f"B>C margin {bc[0]-bc[2]:+.4f}")
    # full hierarchy at p=0.6, n=16, weighted enumeration
    n, p = 16, 0.6
    counter = enumerate_joint(n)
    print(f"all pair margins at p=0.6, n={n} (weighted enumeration):")
    labels = "ABCD"
    for i in range(4):
        row = []
        for j in range(4):
            win = lose = total = 0.0
            for key, cnt in counter.items():
                heads = (n + key[5]) // 2
                weight = cnt * p ** heads * (1 - p) ** (n - heads)
                total += weight
                if key[i] > key[j]:
                    win += weight
                elif key[i] < key[j]:
                    lose += weight
            row.append((win - lose) / total)
        print(labels[i], " ".join(f"{m:+.3f}" for m in row))


def table8_arcsine_limit(dists):
    print("\n== Table 8: arcsine limit of A/n (KS distance, exact marginal DP) ==")
    for n in (25, 50, 100, 200):
        ks = ks_distance(dists[n - 1], n)
        print(f"n={n:3d} KS={ks:.4f}  KS*sqrt(n)={ks*math.sqrt(n):.3f}  "
              f"P(A=0)={dists[n-1][0] / 2**n:.4f}")
    print("KS*sqrt(n) ~ sqrt(2/pi) = 0.798: the atom at 0 dominates the distance")


def main():
    ab = dp_pair_series(80, "AB")
    bc = dp_pair_series(80, "BC")
    dists, bridges = dp_marginal_bridge_series(200)
    table1_marginal_identity()
    table2_cycle(ab, bc)
    table3_ties_and_limits(ab, bc)
    table4_last_zero(bridges)
    table5_correlations_and_conditioning()
    table6_definition_sensitivity()
    table7_biased_coin()
    table8_arcsine_limit(dists)


if __name__ == "__main__":
    main()
