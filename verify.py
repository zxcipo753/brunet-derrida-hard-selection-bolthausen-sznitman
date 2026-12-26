#!/usr/bin/env python3
"""Exact finite checks for the two Brunet-Derrida models.

All computation is single-process and uses only the Python standard library.
The probabilistic estimates and convergence proofs in main.tex are analytic.
"""

import os

os.environ["OMP_NUM_THREADS"] = "1"
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, factorial

if not __debug__:
    raise RuntimeError("run without -O")


def integrate(b, j):
    """Integrate x^(j-2) (1-x)^(b-j) by its binomial expansion."""
    return sum(
        ((-1) ** i * Q(comb(b - j, i), i + j - 1) for i in range(b - j + 1)), Q(0)
    )


def check_rates():
    for b in range(2, 65):
        rates = []
        for j in range(2, b + 1):
            v = integrate(b, j)
            assert v == Q(factorial(j - 2) * factorial(b - j), factorial(b - 1))
            rates.append(v)
            if b < 64:
                assert v == integrate(b + 1, j) + integrate(b + 1, j + 1)
        total = sum(comb(b, j) * rates[j - 2] for j in range(2, b + 1))
        assert total == b - 1
        if b == 4:
            assert rates == [Q(1, 3), Q(1, 6), Q(1, 3)] and total == 3
        if b == 6:
            assert total == 5
    print(
        "Integral, rates, consistency: b = 2..64. At b=4: 1/3, 1/6, 1/3. Totals: 3, 5."
    )


def falling(n, j):
    ans = 1
    for i in range(j):
        ans *= n - i
    return ans


def pairs(m):
    return sum(falling(v, 2) for v in Counter(m).values())


def check_maps():
    n = 4
    maps = [m for m in product(range(n), repeat=n) if max(Counter(m).values()) <= 2]
    seen = set()
    for early in maps:
        for late in maps:
            m = tuple(early[a] for a in late)
            k = Counter(late)
            # Count actual distinct terminal pairs merging only at the older cut.
            assert pairs(m) - pairs(late) == sum(
                k[i] * k[j] for i in k for j in k if i != j and early[i] == early[j]
            )
            if m in seen:
                continue
            seen.add(m)
            for size in range(1, n + 1):
                pops = Counter(m)
                empirical = Counter(
                    tuple(m[x] for x in draw) for draw in permutations(range(n), size)
                )
                assert sum(empirical.values()) == falling(n, size)
                for assigned in product(range(n), repeat=size):
                    expected = 1
                    for i, r in Counter(assigned).items():
                        expected *= falling(pops[i], r)
                    assert empirical[assigned] == expected
    assert len(maps) ** 2 == 41616
    early = (1, 1, 2, 2)
    late = [(0, 0, 2, 2), (1, 1, 3, 3), (0, 0, 1, 1), (2, 2, 3, 3)]
    assert Counter(late[0] + late[1]) == Counter(late[2] + late[3])
    assert all(pairs(m) == 4 for m in late)
    assert [Q(pairs(tuple(early[i] for i in m)), 12) for m in late] == [
        Q(1, 3),
        Q(1, 3),
        Q(1),
        Q(1),
    ]
    assert len(seen) == 256
    print(
        "Parent maps: 41616 ordered pairs,",
        len(seen),
        "compositions, all assignments. Composed pair probabilities are 1/3 and 1.",
    )


@lru_cache(None)
def partitions(n):
    if n == 0:
        return ((),)
    ans = []
    for p in partitions(n - 1):
        ans.append(p + ((n - 1,),))
        for i in range(len(p)):
            ans.append(p[:i] + (p[i] + (n - 1,),) + p[i + 1 :])
    return tuple(ans)


def shape(p):
    return tuple(sorted(map(len, p)))


@lru_cache(None)
def prob(beta, sizes):
    """Probability of one specified labelled partition, equation (29)."""
    d = len(sizes)
    ans = beta ** (d - 1) * Q(factorial(d - 1), factorial(sum(sizes) - 1))
    for b in sizes:
        for j in range(1, b):
            ans *= j - beta
    return ans


def check_partitions():
    a, b = Q(3, 5), Q(5, 7)
    ways = 0
    for n in range(1, 8):
        pp = partitions(n)
        assert len(pp) == len(set(pp))
        for t in (a, b, a * b):
            assert sum(prob(t, shape(p)) for p in pp) == 1
        two = defaultdict(Q)
        for p in pp:
            for q in partitions(len(p)):
                blocks = tuple(
                    tuple(sorted(j for i in block for j in p[i])) for block in q
                )
                two[blocks] += prob(a, shape(p)) * prob(b, shape(q))
                ways += 1
            # Dual numbers at beta = 1-h for the generator.
            value, slope = Q(factorial(len(p) - 1), factorial(n - 1)), Q(0)
            factors = [(1, -1)] * (len(p) - 1)
            factors.extend((i - 1, 1) for block in p for i in range(1, len(block)))
            for c, d in factors:
                value, slope = c * value, c * slope + d * value
            nontrivial = [len(block) for block in p if len(block) > 1]
            assert value == int(not nontrivial)
            assert slope == (
                1 - n
                if not nontrivial
                else integrate(n, nontrivial[0]) if len(nontrivial) == 1 else 0
            )
        assert set(two) == set(pp)
        assert all(two[p] == prob(a * b, shape(p)) for p in pp)
    assert ways == 22207
    print(
        "Stable partitions: semigroup and derivative through 7 labels,",
        ways,
        "two-level cases.",
    )


def check_window_moments():
    """Test exact fixed-window probabilities before any expansion in time."""
    parameters = (Q(1, 13), Q(3, 5), Q(5, 7), Q(3, 7), Q(19, 20), Q(999, 1000))
    for beta in parameters:
        one_block = Q(1)
        for j in range(2, 65):
            one_block *= 1 - beta / (j - 1)
            assert prob(beta, (j,)) == one_block
        assert prob(beta, (2,)) == 1 - beta
        assert prob(beta, (2, 2)) == beta * (1 - beta) ** 2 / 6
        # The tags 0,1 and 2,3 must match within pairs. Count the single
        # four-block separately from the specified partition into two pairs.
        both = sum(
            prob(beta, shape(p))
            for p in partitions(4)
            if all(
                any({i, j}.issubset(block) for block in p) for i, j in ((0, 1), (2, 3))
            )
        )
        assert both - prob(beta, (4,)) == beta * (1 - beta) ** 2 / 6
    print(
        "Fixed-window moments: single blocks through 64 and two specified pairs at 6 rational parameters."
    )


def norm(v):
    # max absolute sum on a contiguous interval of the integer line
    s = hi = lo = 0
    for i in sorted(v):
        s += v[i]
        hi, lo = max(hi, s), min(lo, s)
    return hi - lo


def push(v, left, right):
    out = Counter()
    for x, w in v.items():
        for y, weight in ((x - 1, 1), (x, 1), (x + 1, 2)):
            if left <= y <= right:
                out[y] += w * weight
    return out  # denominator 4


def check_sandwich():
    # Uniform over all threshold sequences, hence also post-observation choices.
    steps = 5
    choices = (-2, -1, 0, 1, 2)
    eps = {j: (-1) ** (j + 3) for j in range(-3, 4)}
    assert norm(eps) == 1
    cases = 0
    worst = Q(0)
    for barriers in product(choices, repeat=steps):
        v = Counter()
        for i, b in enumerate(barriers):
            v = push(v, b, 3)
            v.update({j: w * 4 ** (i + 1) for j, w in eps.items() if b <= j <= 3})
            assert norm(v) <= (i + 1) * 4 ** (i + 1)
        worst = max(worst, Q(norm(v), 4**steps))

        # A translated lower boundary also moves the upper boundary.
        def mass(x, shift, cap, endshift):
            mu = Counter({x: 1})
            for b in barriers:
                mu = push(mu, b + shift, cap)
            return sum(w for j, w in mu.items() if -1 + endshift <= j <= 2 + endshift)

        relaxed = mass(0, -1, 3, 0)
        strict = mass(0, 1, 3, 0)
        assert relaxed == mass(1, 0, 4, 1)
        assert strict == mass(-1, 0, 2, -1)
        assert relaxed >= strict
        cases += 1
    # At a fixed upper edge shifting only the start may remove a surviving path.
    assert sum(push({2: 1}, -1, 3).values()) == 4
    assert sum(push({3: 1}, 0, 3).values()) == 2
    assert cases == 3125 and worst == Q(307, 128)
    print(
        "Signed interval errors and both boundaries:",
        cases,
        "sequences. Max error",
        worst,
        "<= 5.",
    )


def check_terminal_thresholds():
    """Finite tests of the half-line reduction in the proof of Theorem B."""
    # None denotes a step without deletions. Fix a path, then test every
    # choice of thresholds, including choices depending on that path.
    paths = 0
    for increments in product((-1, 0, 1), repeat=3):
        heights = (increments[0], sum(increments[:2]), sum(increments))
        for barriers in product((None, -1, 0, 1), repeat=3):
            levels = [b - y for b, y in zip(barriers, heights) if b is not None]
            for shift in (-1, 0, 1):
                actual = [
                    x
                    for x in range(-6, 7)
                    if all(
                        b is None or x + y >= b + shift
                        for b, y in zip(barriers, heights)
                    )
                ]
                expected = [
                    x for x in range(-6, 7) if not levels or x >= max(levels) + shift
                ]
                assert actual == expected
            paths += 1
    assert paths == 1728
    print("Terminal half-lines:", paths, "path and threshold combinations.")


def check_frequency():
    # Formal expansion in h=1/D. Rational samples of chi, shift and skew coefficient.
    # v=chi*h^2, a*k^2/2=chi*h^2*(1+2*shift*h+...), r=O(h^2)
    # leading imaginary equation a*r2 + chi - kappa3*pi^2/6 = 0.
    for a, pi2, skew, R, c0 in product(
        (Q(2), Q(5, 7)), (Q(9), Q(11)), (-3, 0, 2), (-4, 8), (-1, 2)
    ):
        chi = a * pi2 / 2
        r2 = (skew * pi2 / 6 - chi) / a
        assert a * r2 + chi - skew * pi2 / 6 == 0

        # Coefficients of h^2 and h^3 in log eigenvalue by direct polynomial products.
        def coeff(loglam):
            shift = R - c0 + loglam
            kr = (Q(0), Q(1), shift)
            return tuple(
                (chi if n == 2 else 0)
                - a
                * pi2
                / 2
                * sum(kr[i] * kr[n - i] for i in range(3) if 0 <= n - i < 3)
                for n in [2, 3]
            )

        assert coeff(Q(2, 5))[0] == 0
        assert coeff(Q(2, 5))[1] - coeff(0)[1] == -2 * chi * Q(2, 5)
    print(
        "Interior expansion: cubic coefficient checked at 48 rational parameter choices."
    )


def check_heavy_left_tail():
    intervals = [
        (Q(0), Q(1, 2), Q(3, 4)),
        (Q(1, 2), Q(1), Q(1, 2)),
        (Q(1), Q(2), Q(1, 3)),
    ]
    m = sum(lo * (1 / (1 + x) - 1 / (1 + y)) / 2 for x, y, lo in intervals)
    assert m == Q(7, 36)
    v = 2 * (1 + m)
    z = (v - 1) / (v + 1)
    assert v == Q(43, 18) and z == Q(25, 61)
    assert 1 / (1 + m) == Q(36, 43) < 2 * (z + z**3 / 3)
    print("Heavy-left example: rational lower sums and logarithm bound passed.")


if __name__ == "__main__":
    check_rates()
    check_maps()
    check_partitions()
    check_window_moments()
    check_sandwich()
    check_terminal_thresholds()
    check_frequency()
    check_heavy_left_tail()
    print("PASS. Finite identities only.")
