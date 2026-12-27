#!/usr/bin/env python3
"""Finite identities and numerical diagnostics for hard selection.

All computation is single-process and uses only the Python standard library.
The probabilistic estimates and convergence proofs in main.tex are analytic.
"""

import os
import cmath
import math
import resource

os.environ["OMP_NUM_THREADS"] = "1"
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product, permutations, combinations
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
    """Probability of one specified labelled partition, equation (33)."""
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


def check_families():
    # P(B=2)=5/8, otherwise 0. X=-1,+1 with probabilities 4/5,1/5.
    # theta=log 2, kappa(theta)=0. The tilted law is symmetric.
    m = Q(5, 4)
    xp = {-1: Q(4, 5), 1: Q(1, 5)}
    tilted = {x: m * p * Q(2)**x for x, p in xp.items()}
    assert tilted == {-1: Q(1, 2), 1: Q(1, 2)}
    for n in range(1, 11):
        for j in range(n+1):
            x = 2*j - n
            assert (x+n) % 2 == 0
            assert m**n * xp[1]**j * xp[-1]**(n-j) * Q(2)**x == Q(1, 2)**n
    offspring = {0: Q(3, 8), 2: Q(5, 8)}
    for n in range(1, 11):
        short = sum(math.prod(offspring[i] for i in sizes)
                    for sizes in product(offspring, repeat=n) if sum(sizes) < n)
        # e^(-t)=4/5 in the exponential Markov bound.
        bound = Q(5, 4) * sum(p * Q(4, 5)**b for b,p in offspring.items())
        assert 0 < short <= bound**n < 1
    # Actual one-generation ranking with empty, one- and three-child families.
    # A twice-sized generating function is unnecessary: enumerate child locations.
    dist = {0: Q(1, 4), 1: Q(1, 4), 3: Q(1, 2)}
    positions = [0, 0, 1]
    cap = len(positions)
    prob = Q(0)
    expected = defaultdict(Q)
    for sizes in product(dist, repeat=cap):
        bprob = math.prod(dist[b] for b in sizes)
        parents = [i for i,b in enumerate(sizes) for _ in range(b)]
        for steps in product([-1, 1], repeat=len(parents)):
            weights = bprob * math.prod(xp[v] for v in steps)
            z = [positions[i]+v for i,v in zip(parents, steps)]
            for y in z:
                expected[y] += weights * Q(2)**y
            prob += weights
            if len(z) < cap:
                continue
            height = sorted(z, reverse=True)[cap-1]
            above = [j for j,y in enumerate(z) if y > height]
            tied = [j for j,y in enumerate(z) if y == height]
            slots = cap-len(above)
            # First two factorial moments for random ties.
            parts = Counter(parents[i] for i in tied)
            obs1 = Counter()
            obs2 = Counter()
            cases = 0
            for draw in combinations(tied, slots):
                c = Counter(parents[i] for i in draw)
                obs1.update(c)
                obs2.update({i:a*(a-1) for i,a in c.items()})
                cases += 1
            assert cases == comb(len(tied), slots)
            for i,a in parts.items():
                assert obs1[i]*len(tied) == cases*slots*a
                assert obs2[i]*len(tied)*(len(tied)-1) == cases*slots*(slots-1)*a*(a-1)
    want = defaultdict(Q)
    for x in positions:
        for j,p in xp.items():
            want[x+j] += Q(7, 4)*Q(2)**(x+j)*p
    assert prob == 1 and want == expected
    print("Exact: empty families, tilt, shortage bound, all three-parent ranks and neutral ties.")


def intnorm(d):
    s = lo = hi = 0
    for j in sorted(d):
        s += d[j]
        lo, hi = min(lo,s), max(hi,s)
    return hi-lo


def check_thresholds():
    # Input survival is decreasing; the output is a fractional lower cut
    # and a hard upper cut. Denominators 2, 4 and 2.
    vals = {-3: 7, -2:-12, -1:6, 0:-8, 1:10, 2:-2, 3:7}
    def one(v, step):
        top, bot, num = step
        out = Counter()
        for x,w in v.items():
            mul = 2 if x < top else int(x == top)
            for h,p in [(-1,1), (0,2), (1,1)]:
                y = x+h
                survival = (num if y == bot else 2*int(y>bot)) * int(y<=3)
                out[y] += w*mul*p*survival
        assert intnorm(out) <= 16*intnorm(v)
        return out

    options = list(product([0,2,4],[-2,0,1],[0,1,2]))
    cases = 0
    for seq in product(options, repeat=3):
        d = vals
        for j,step in enumerate(seq):
            d = one(d, step)
        assert intnorm(d) <= 16**3*intnorm(vals)
        cases += 1

    # Verify the split interval argument and its reverse survival factor.
    paths = 0
    for steps in product([-2, 0, 2], repeat=4):
        for lower in product([-2, 0, 1], repeat=4):
            sets = []
            for strict in [False,True]:
                allowed = []
                for x in range(-12,13):
                    y = x
                    for h,b in zip(steps,lower):
                        y += h
                        if y>4 or y<b or (strict and y==b):
                            break
                    else:
                        if -2<=y<=2:
                            allowed.append(x)
                if allowed:
                    assert allowed == list(range(allowed[0], allowed[-1]+1))
                    y = 2
                    for h in steps[::-1][:-1]:
                        y -= h
                        assert y >= -2
                sets.append(set(allowed))
            assert sets[1] <= sets[0] and len(sets[0]-sets[1])<=2
            paths += 1
    print(f"Exact: {cases} fractional threshold sequences, {paths} reverse interval cases.")


def check_residues():
    # Synthetic affine tails on seven residues. For W=+/-h the Poisson
    # source b is the second difference divided by two. The source mass
    # and its first moment recover the slope and each intercept.
    h = Q(7, 3)
    for j in range(7):
        offset = Q(j, 3)
        intercept = Q((j+2)**2, 19)
        for k in range(17):
            def f(n):
                if n>2:
                    return h*n+offset+intercept
                return Q(0) if n < -2 else Q((n**2+7*k)%13, 23)
            b = {n:(f(n-1)+f(n+1))/2-f(n) for n in range(-6,7)}
            assert 2*sum(b.values())/h == 1
            assert -2*sum((h*n+offset)*v for n,v in b.items())/h == intercept
    print("Exact: 119 lattice Poisson sources and slope/intercept recovery.")


def check_batch():
    # Ordinary pgf, independent batch pgf and (23), with an atom for no batch.
    for j in [2,3,9]:
        for k in [1,2,7,19,37]:
            for r in [Q(1,500),Q(1,3),Q(2,3)]:
                for t in [Q(1,1024),Q(1,32),Q(1,4),Q(2,3)]:
                    base = 1-(1-t)**j
                    batch = r*(1-(1-t)**k)
                    full = 1-((1-r)*(1-t)**j + r*(1-t)**(j+k))
                    m = j+r*k
                    delta = r*k/m * (1-(1-(1-t)**k)/(k*t))
                    assert full == base+(1-base)*batch
                    assert full == m*t*(1-delta) - (j*t-base) - base*batch
                    assert 0 <= delta <= r*k/m
    # Discrete auxiliary version of the mean tilt used in (1), (5), (13).
    for D in [10, 20, 31, 57]:
        ks = [2**j for j in range(1,D)]
        m0 = Q(5, 2)
        md = m0/(1-Q(1,D**2))
        law = [md / (len(ks)*D**2*k) for k in ks]
        assert sum(law)<1 and m0+sum(r*k for r,k in zip(law,ks))==md
        for c in ks:
            kept = [(k,r) for k,r in zip(ks,law) if k<=c]
            first = sum(k*r for k,r in kept)
            assert sum(k*k*r for k,r in kept) <= c*first
            assert (m0+first)/md == 1-Q(len(ks)-len(kept),len(ks)*D**2)
    print("Exact: 180 batch union identities, tilted fractions and capped squares.")


def check_cyclic():
    # Contiguous circular ties have the same mean but can have macroscopic variance.
    for n in range(4, 45):
        for size in range(1,n):
            for slots in range((n+2)//3,n//2+1):
                overlap = [max(0,min(start+slots,size)-start)+min(size,max(0,start+slots-n))
                           for start in range(n)]
                assert sum(overlap)==size*slots
                var_num = n*sum(x*x for x in overlap)-sum(overlap)**2
                # Compare to variance of a hypergeometric (n,size,slots).
                assert var_num*(n-1) >= size*(n-size)*slots*(n-slots)
                if size*4>=n and size*4<=3*n:
                    assert var_num*1000 > n**4
    print("Exact: circular and uniform ties through 44 tied children.")


@lru_cache(None)
def enumerate_partitions(n):
    if not n:
        return ((),)
    out = []
    for p in enumerate_partitions(n-1):
        out.append(p+((n-1,),))
        for i in range(len(p)):
            out.append(p[:i]+(p[i]+(n-1,),)+p[i+1:])
    return tuple(out)


@lru_cache(None)
def eppf(beta, shape):
    d = len(shape)
    v = beta**(d-1)*Q(factorial(d-1),factorial(sum(shape)-1))
    for b in shape:
        for i in range(1,b):
            v *= i-beta
    return v


def check_sampling():
    a,b = Q(3,5), Q(5,7)
    pairs = 0
    for n in range(1,8):
        ps = enumerate_partitions(n)
        def prob(p,t):
            return eppf(t,tuple(sorted(map(len,p))))
        composed = defaultdict(Q)
        for p in ps:
            for q in enumerate_partitions(len(p)):
                r = tuple(tuple(sorted(i for j in group for i in p[j])) for group in q)
                composed[r] += prob(p,a)*prob(q,b)
                pairs += 1
        assert sum(composed.values()) == 1
        assert set(composed) == set(ps) and all(composed[p]==prob(p,a*b) for p in ps)
        for p in ps:
            # Differentiate (33) at beta=1-t in the dual numbers.
            value = Q(factorial(len(p)-1),factorial(n-1))
            slope = 0
            factors = [(1,-1)]*(len(p)-1)
            factors += [(j-1,1) for group in p for j in range(1,len(group))]
            for c,d in factors:
                value,slope = c*value,c*slope+d*value
            sizes = [len(group) for group in p if len(group)>1]
            if not sizes:
                assert value==1 and slope==1-n
            elif len(sizes)==1:
                j = sizes[0]
                assert value==0 and slope==Q(factorial(j-2)*factorial(n-j),factorial(n-1))
            else:
                assert value==slope==0
    assert pairs==22207
    for n in range(2,65):
        assert sum(Q(comb(n,j)*factorial(j-2)*factorial(n-j),factorial(n-1))
                   for j in range(2,n+1))==n-1
    for z in [a,b,a*b,Q(1,4),Q(1,2)]:
        assert eppf(z,(2,))-eppf(z,(3,)) == z*(1-z)/2
        assert eppf(z,(2,2)) == z*(1-z)**2/6
    print("Exact: 22207 two-step partitions, derivatives through 7 labels, rates through 64.")


def check_modes():
    # Numerical roundoff test of (20), factoring out the known lattice phase.
    h = math.log(2)
    a = h*h
    lam = math.pi**2*a/2
    for mode in [1,2,3,7]:
        omega = 2*math.pi*mode/h
        sig = math.pi*cmath.sqrt(1-1j*omega)
        for z in [0.06,0.28,0.54,0.78,0.99]:
            def env(x):
                return cmath.sin(sig*x)/cmath.sin(sig)
            assert abs((lam*(1-1j*omega)-a*sig*sig/2)*env(z))<1e-11
            for D in [128,256,512,1024]:
                v = lam/D**2
                shift = sum(env(z+(v+x)/D) for x in [h,-h])/2
                err = abs(cmath.exp((1-1j*omega)*v)*shift-env(z))
                assert err*D**3 < 0.5*(1+omega)**2
                if z==0.99 and D==1024:
                    unmatched = abs(math.exp(v)*shift-env(z))
                    assert unmatched > 100*err
    print("Numerical: 80 periodic mode tests with the drift phase retained.")


def sat_log(r):
    if r < -18:
        return 0.5*math.exp(r)
    if r > 35:
        return 1-math.exp(-r)
    z = math.exp(r)
    return 1+math.expm1(-z)/z


def bump(x):
    z = 20*x-17
    return math.exp(-1/(1-z*z)) if abs(z)<1 else 0.0


def check_saturation():
    # Integrate the log kernel with the threshold exactly at a quadrature edge.
    step = 1/2000
    c = math.fsum((sat_log((j+0.5)*step)-int(j>=0))*step for j in range(-80000,80000))
    assert abs(c-(0.5772156649015329-1))<2.e-8
    n = 32000
    grid = [0.8+(i+0.5)/(10*n) for i in range(n)]
    raw = [bump(x) for x in grid]
    mass = math.fsum(raw)
    w = [q/mass for q in raw]
    for y in [0.835,0.85,0.865]:
        U = math.fsum(t for x,t in zip(grid,w) if x<y)
        wy = bump(y)*10*n/mass
        for b in [0.27,1.0,3.7]:
            target = c+math.log(b)
            for D in [400,1600,6400]:
                corrected = math.fsum(t*sat_log(math.log(b)+D*(y-x))
                                      for x,t in zip(grid,w))
                residue = (corrected-U)*D/wy
                assert abs(residue-target) < 240/D
    print(f"Numerical: saturation constant {c:.10f}, 27 translated batch profiles.")


def check_spectrum():
    # Independent finite-difference eigenvalue method. The analytic proof uses
    # ODE perturbation. Here sign changes in LDL pivots bracket the first eigenvalue.
    a = 2*math.log(2)
    baseline = math.pi**2*a
    nquad = 50000
    Utab = [0.0]
    for j in range(nquad):
        Utab.append(Utab[-1]+bump(0.8+(j+0.5)/(10*nquad)))
    total = Utab[-1]
    def w(x):
        return bump(x)*10*nquad/total
    def U(x):
        if x<=0.8:
            return 0.
        if x>=0.9:
            return 1.
        z = 10*nquad*(x-0.8)
        i = min(nquad-1,int(z))
        return (Utab[i]+(z-i)*(Utab[i+1]-Utab[i]))/total
    def ground(n, left=0., right=1., eps=0., profile=False):
        h = (right-left)/n
        c = a/(2*h*h)
        xs = [left+j*h for j in range(n+1)]
        potentials = [U(x)+eps*w(x) for x in xs]
        low,high = 0.,baseline+3
        for _ in range(49):
            lam = (low+high)/2
            # Positive definiteness test for operator - lam*I, divided by c.
            pivot = 1.
            nonpos = False
            for j in range(1,n):
                delta = (potentials[j]-lam)/c - (1/pivot-1) if j>1 else (potentials[j]-lam)/c+1
                pivot = 1+delta
                if pivot<=0:
                    nonpos = True
                    break
            if nonpos:
                high = lam
            else:
                low = lam
        lam = (low+high)/2
        if not profile:
            return lam
        # Solve from the right to implement the derivative normalization.
        f = [0.]*(n+1)
        f[n-1] = h
        for j in range(n-1,0,-1):
            f[j-1] = f[j]+(f[j]-f[j+1])+(potentials[j]-lam)*f[j]/c
        assert abs(f[0])<1.e-6 and min(f[1:n])>0
        I = h*math.fsum(z*z for z in f)
        sat = h*math.fsum(w(x)*y*y for x,y in zip(xs,f))
        vir = h*math.fsum((1-x)*w(x)*y*y for x,y in zip(xs,f))
        eng = math.fsum((u-v)**2 for u,v in zip(f,f[1:]))/h
        slope = (-3*f[0]+4*f[1]-f[2])/(2*h)
        rates = [(a/2+sat)/I, a*slope*slope/(2*I), (a*eng+vir)/I]
        assert max(rates)-min(rates)<0.00008
        assert min(rates)>baseline+0.005
        return lam,rates[0]
    results = []
    for n in [1600,3200,6400]:
        lam,rate = ground(n,profile=True)
        eps = 0.00015
        shift_left = (ground(n,left=eps)-ground(n,left=-eps))/(2*eps)
        # Both the upper zero and the saturation potential shift in (22).
        shift_top = (ground(n,right=1-eps,eps=eps)-ground(n,right=1+eps,eps=-eps))/(2*eps)
        assert max(abs(rate-shift_left),abs(rate-shift_top))<0.00009
        results.append(rate)
    assert abs(results[-1]-results[-2])<0.00001
    print(f"Numerical: a=2 log 2, no batches {baseline:.9f}, smooth potential {rate:.9f}.")
    print(f"Numerical: left derivative {shift_left:.9f}, upper/medium derivative {shift_top:.9f}.")


def main():
    check_rates()
    check_maps()
    check_partitions()
    check_window_moments()
    check_sandwich()
    check_terminal_thresholds()
    check_frequency()
    check_heavy_left_tail()
    check_families()
    check_thresholds()
    check_residues()
    check_batch()
    check_cyclic()
    check_sampling()
    check_modes()
    check_saturation()
    check_spectrum()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    import sys
    mb = rss/(1024**2 if sys.platform=="darwin" else 1024)
    if sys.platform in ("darwin","linux"):
        assert mb < 400
        print(f"Peak resident memory {mb:.1f} MiB")
    print("PASS: finite identities and numerical diagnostics only.")


if __name__=="__main__":
    main()
