"""Exact small-scale laboratory for the arcsine rock-paper-scissors cycle.

Rebuilt explicitly from the abstract of arXiv:2612.36888
(The arcsine laws play rock-paper-scissors, Jose Storopoli, submitted
22 Dec 2026).  Only the abstract was read: the author's computer-assisted
proof for every n >= 3, the contour-integral bound beyond n = 2500 and
the double-integral limits p1, p2 are NOT reproduced here.  This lab
reconstructs the four statistics explicitly, verifies the phenomenon
exactly at small and moderate n, and measures how the finite-n
probabilities approach the Brownian limits quoted in the abstract.

Model
-----
Toss a fair coin n times; S_k = (#heads - #tails) after k tosses,
S_0 = 0.  The four statistics are

    A = #{k in 1..n : S_k > 0}        (time heads lead)
    B = first k in 0..n maximising S_k (time the heads lead peaks)
    C = #{k in 1..n : S_k < 0}        (time tails lead)
    D = first k in 0..n minimising S_k (time the tails lead peaks)

plus Z = last k in 0..n with S_k = 0 (last zero).  The strict lead
count and the *first* peak time over 0..n (so B = 0 when heads never
lead) are the definitions under which all four marginals coincide
exactly; the lab checks that the obvious variants (last peak time,
non-strict lead) destroy the identity.

Exact methods
-------------
* enumeration of all 2^n paths (oracle, n <= ~20);
* incremental DP over (S, running max, lead count, first peak time)
  giving exact win/tie/lose counts for A-vs-B and B-vs-C at every
  n up to N in one pass (integer counts; float weights for a biased
  coin);
* DP over (S, A) for the common marginal distribution, checked
  against the closed form for even n;
* a bridge/excursion decomposition at the last zero giving exact
  Z-vs-A counts for n up to a few hundred;
* seeded Monte Carlo for the Brownian-limit regime.

Standard library only.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import math
import random

NAMES = ("A", "B", "C", "D", "Z")


def walk_stats(steps):
    """Return (A, B, C, D, Z) for a sequence of +1/-1 steps."""
    s = 0
    a = c = 0
    mx = mn = 0
    b = d = z = 0
    for k, step in enumerate(steps, start=1):
        s += step
        if s > 0:
            a += 1
        elif s < 0:
            c += 1
        else:
            z = k
        if s > mx:
            mx = s
            b = k
        if s < mn:
            mn = s
            d = k
    return (a, b, c, d, z)


def variant_stats(steps, lead="strict", peak="first"):
    """(A, B, C, D) under alternative definitions, for sensitivity checks.

    lead: "strict" counts S_k > 0 / S_k < 0; "nonstrict" counts
    S_k >= 0 / S_k <= 0 (zero times counted for both sides).
    peak: "first" or "last" time the extremum is attained, over 0..n.
    """
    s = 0
    path = [0]
    for step in steps:
        s += step
        path.append(s)
    n = len(steps)
    if lead == "strict":
        a = sum(1 for k in range(1, n + 1) if path[k] > 0)
        c = sum(1 for k in range(1, n + 1) if path[k] < 0)
    elif lead == "nonstrict":
        a = sum(1 for k in range(1, n + 1) if path[k] >= 0)
        c = sum(1 for k in range(1, n + 1) if path[k] <= 0)
    else:
        raise ValueError(lead)
    mx = max(path)
    mn = min(path)
    if peak == "first":
        b = min(k for k in range(n + 1) if path[k] == mx)
        d = min(k for k in range(n + 1) if path[k] == mn)
    elif peak == "last":
        b = max(k for k in range(n + 1) if path[k] == mx)
        d = max(k for k in range(n + 1) if path[k] == mn)
    else:
        raise ValueError(peak)
    return (a, b, c, d)


def enumerate_joint(n):
    """Counter over (A, B, C, D, Z, S_n) for all 2^n paths."""
    counter = Counter()
    for steps in product((1, -1), repeat=n):
        counter[walk_stats(steps) + (sum(steps),)] += 1
    return counter


def marginals(counter, n):
    """List of 5 dicts value -> count, for A, B, C, D, Z."""
    out = [Counter() for _ in range(5)]
    for key, cnt in counter.items():
        for i in range(5):
            out[i][key[i]] += cnt
    return [dict(sorted(m.items())) for m in out]


def pair_outcome(counter, i, j, condition=None):
    """Exact (P(X_i > X_j), P(=), P(<)) as Fractions.

    condition, if given, is a predicate on the final sum S_n.
    """
    win = tie = lose = total = 0
    for key, cnt in counter.items():
        if condition is not None and not condition(key[5]):
            continue
        total += cnt
        if key[i] > key[j]:
            win += cnt
        elif key[i] < key[j]:
            lose += cnt
        else:
            tie += cnt
    return (Fraction(win, total), Fraction(tie, total), Fraction(lose, total))


def moments(counter):
    """Means, variances (Fractions) and correlation matrix (floats)."""
    total = sum(counter.values())
    means = []
    variances = []
    for i in range(5):
        mean = Fraction(sum(key[i] * cnt for key, cnt in counter.items()), total)
        var = Fraction(
            sum(key[i] * key[i] * cnt for key, cnt in counter.items()), total
        ) - mean * mean
        means.append(mean)
        variances.append(var)
    corr = [[0.0] * 5 for _ in range(5)]
    for i in range(5):
        for j in range(5):
            cov = Fraction(
                sum(key[i] * key[j] * cnt for key, cnt in counter.items()), total
            ) - means[i] * means[j]
            corr[i][j] = float(cov) / math.sqrt(float(variances[i] * variances[j]))
    return means, variances, corr


def u2(m):
    """u_{2m} = C(2m, m) / 4^m as a Fraction (return probability)."""
    return Fraction(math.comb(2 * m, m), 4 ** m)


def marginal_formula_even(n):
    """Closed form of the common marginal for even n = 2N.

    P(X = 0) = u_{2N};  P(X = j) = (1/2) u_{2 floor(j/2)}
    u_{2(N - floor(j/2))} for 1 <= j <= 2N.  (Fitted from, and checked
    against, exact enumeration/DP in the tests; the pairing
    P(X = 2k) = P(X = 2k + 1) for k >= 1 is visible in the formula.)
    """
    if n % 2:
        raise ValueError("even n only")
    big_n = n // 2
    dist = [Fraction(0)] * (n + 1)
    dist[0] = u2(big_n)
    for j in range(1, n + 1):
        k = j // 2
        dist[j] = Fraction(1, 2) * u2(k) * u2(big_n - k)
    return dist


def dp_pair_series(max_n, kind, p=None):
    """Win/tie/lose for one matchup at every n = 1..max_n, in one DP pass.

    kind "AB": A vs B; kind "BC": B vs C.  By the heads/tails symmetry
    C-vs-D has the same outcome as A-vs-B and D-vs-A the same as B-vs-C.

    With p=None the coin is fair and the result is a list of exact
    Fraction triples (integer path counts).  With a float p (probability
    of heads) the result is float triples for a biased coin.

    State: (S, running max M, lead count X, first peak time B).  The
    lead count and the peak time must both be carried: when a new
    maximum is set at time k, B jumps to k while X keeps its history.
    """
    if kind not in ("AB", "BC"):
        raise ValueError(kind)
    exact = p is None
    cur = {(0, 0, 0, 0): 1 if exact else 1.0}
    series = []
    for k in range(1, max_n + 1):
        nxt = defaultdict(int if exact else float)
        for (s, mx, x, b), weight in cur.items():
            # heads step (note: a tails step can also land at S > 0 and
            # increment A, and a heads step can land at S < 0 and
            # increment C; the lead increment depends only on s2's sign)
            s2 = s + 1
            if kind == "AB":
                x2 = x + (1 if s2 > 0 else 0)
            else:
                x2 = x + (1 if s2 < 0 else 0)
            if s2 > mx:
                nxt[(s2, s2, x2, k)] += weight if exact else weight * p
            else:
                nxt[(s2, mx, x2, b)] += weight if exact else weight * p
            # tails step
            s2 = s - 1
            if kind == "AB":
                x2 = x + (1 if s2 > 0 else 0)
            else:
                x2 = x + (1 if s2 < 0 else 0)
            nxt[(s2, mx, x2, b)] += weight if exact else weight * (1.0 - p)
        cur = nxt
        win = tie = lose = 0
        for (s, mx, x, b), weight in cur.items():
            diff = x - b if kind == "AB" else b - x
            if diff > 0:
                win += weight
            elif diff < 0:
                lose += weight
            else:
                tie += weight
        if exact:
            total = 2 ** k
            series.append(
                (Fraction(win, total), Fraction(tie, total), Fraction(lose, total))
            )
        else:
            series.append((win, tie, lose))
    return series


def dp_marginal_bridge_series(max_n):
    """DP over (S, A): marginal counts of A and bridge rows, every n.

    Returns (dists, bridges) where dists[k] is the list of path counts
    for A = 0..k at time k, and bridges[k] is the list of counts of
    paths of length k ending at S_k = 0 with each value of A (the
    input to the last-zero decomposition).
    """
    cur = {(0, 0): 1}
    dists = []
    bridges = []
    for k in range(1, max_n + 1):
        nxt = defaultdict(int)
        for (s, a), cnt in cur.items():
            nxt[(s + 1, a + (1 if s + 1 > 0 else 0))] += cnt
            nxt[(s - 1, a + (1 if s - 1 > 0 else 0))] += cnt
        cur = nxt
        dist = [0] * (k + 1)
        bridge = [0] * (k + 1)
        for (s, a), cnt in cur.items():
            dist[a] += cnt
            if s == 0:
                bridge[a] += cnt
        dists.append(dist)
        bridges.append(bridge)
    return dists, bridges


def excursion_count(length):
    """Paths of given length from 0 that never return to 0 (k >= 1).

    Equals 2^length * u_{2 floor(length/2)}; half are positive
    excursions, half negative (for length >= 1).
    """
    if length == 0:
        return 1
    return int(2 ** length * u2(length // 2))


def last_zero_vs_lead_series(max_n, bridges=None):
    """Exact (P(Z > A), P(Z = A), P(Z < A)) for every n = 1..max_n.

    Decomposition at the last zero z: a bridge of length z ending at
    0 (lead count a), then an excursion of length n - z that never
    returns to 0; a positive excursion adds n - z to A, a negative
    one adds 0.
    """
    if bridges is None:
        _, bridges = dp_marginal_bridge_series(max_n)
    series = []
    for n in range(1, max_n + 1):
        win = tie = lose = 0
        for z in range(0, n + 1):
            length = n - z
            if z == 0:
                bridge = [1]  # empty bridge, a = 0
            else:
                bridge = bridges[z - 1]
            if length == 0:
                branches = [(0, 1)]  # (added lead, count)
            else:
                half = excursion_count(length) // 2
                branches = [(length, half), (0, half)]
            for a, cnt in enumerate(bridge):
                if not cnt:
                    continue
                for added, branch_cnt in branches:
                    total_a = a + added
                    weight = cnt * branch_cnt
                    if z > total_a:
                        win += weight
                    elif z < total_a:
                        lose += weight
                    else:
                        tie += weight
        total = 2 ** n
        series.append(
            (Fraction(win, total), Fraction(tie, total), Fraction(lose, total))
        )
    return series


def arcsine_cdf(x):
    """CDF of the arcsine law on [0, 1]: (2/pi) asin(sqrt(x))."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    return 2.0 / math.pi * math.asin(math.sqrt(x))


def ks_distance(dist_counts, n):
    """KS distance between the empirical CDF of A/n and the arcsine CDF."""
    total = float(sum(dist_counts))
    running = 0.0
    worst = 0.0
    for j, cnt in enumerate(dist_counts):
        # compare just before and just after the jump at j/n
        worst = max(worst, abs(running / total - arcsine_cdf(j / n)))
        running += cnt
        worst = max(worst, abs(running / total - arcsine_cdf(j / n)))
    return worst


def fit_limit(ns, values):
    """Least-squares fit value ~ limit + slope / sqrt(n); returns both."""
    xs = [1.0 / math.sqrt(n) for n in ns]
    mx = sum(xs) / len(xs)
    my = sum(values) / len(values)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, values)) / sum(
        (x - mx) ** 2 for x in xs
    )
    return my - slope * mx, slope


def monte_carlo(n, trials, seed=20261223):
    """Seeded Monte Carlo win/tie rates for AB, BC, Z-vs-A, Z-vs-B."""
    rng = random.Random(seed)
    counts = {name: [0, 0] for name in ("AB", "BC", "ZA", "ZB")}
    for _ in range(trials):
        bits = rng.getrandbits(n)
        s = a = c = 0
        mx = 0
        b = z = 0
        for k in range(1, n + 1):
            if bits & 1:
                s += 1
            else:
                s -= 1
            bits >>= 1
            if s > 0:
                a += 1
            elif s < 0:
                c += 1
            else:
                z = k
            if s > mx:
                mx = s
                b = k
        for name, x, y in (("AB", a, b), ("BC", b, c), ("ZA", z, a), ("ZB", z, b)):
            if x > y:
                counts[name][0] += 1
            elif x == y:
                counts[name][1] += 1
    return {
        name: (win / trials, tie / trials) for name, (win, tie) in counts.items()
    }
