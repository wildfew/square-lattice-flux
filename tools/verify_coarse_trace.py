"""Trace comparison for arbitrary Peierls phases, with no spectral-gap input.

The scalar interpolation, low-order walk counts and infinite-series budgets
are all checked with integer or rational arithmetic. Requires Python 3.10+.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb

from verify_bulk_stiffness import divide_series, sqrt_box, sqrt_series
from verify_ninth_flux import Box, ONE, SCALE, Z

ORDER = 40
DIRECTIONS = ((1, 0), (-1, 0), (0, 1), (0, -1))


def check_scalar():
    """Interval proof on 8 <= d <= 16 after removing the two double roots."""
    minimum = SCALE
    for i in range(8192):
        d = Box((8192 + i) * SCALE // 1024, (8193 + i) * SCALE // 1024)
        t = sqrt_box(d)
        s = sqrt_box(ONE.scaled(4) + t)
        c = ONE.positive_div((t * s).scaled(16))
        b = (c - (s - ONE.scaled(2)).positive_div(d.scaled(8))).positive_div(t)
        assert b.hi < 0
        # When q <= 0 the bracket c+b(q-2t) is at least c.
        assert c.lo * 100000 > 64 * SCALE
        # When q >= 0 the minimum of the divided difference occurs at q=12.
        edge = ONE.scaled(4) + s
        floor = c + b * (ONE.scaled(12) + t.scaled(2))
        floor += ONE.positive_div((s * edge * edge).scaled(4))
        floor -= ((ONE.scaled(12) + t) * (ONE.scaled(12) + t)).over(100000)
        minimum = min(minimum, floor.lo)
    assert minimum > 0
    print("Cubic interpolation: 8192 boxes, positive divided margin >", minimum / SCALE * .999)


def walk_data(length):
    """Return endpoint, integer winding in axial gauge, and its absolute area."""
    for steps in product(DIRECTIONS, repeat=length):
        x = y = 0
        winding = Counter()
        for dx, dy in steps:
            if dy:
                for j in range(min(0, x), max(0, x)):
                    winding[j, y + min(0, dy)] += dy if x > 0 else -dy
            x += dx
            y += dy
        mask = tuple(sorted((p, w) for p, w in winding.items() if w))
        yield (x, y), mask, sum(abs(w) for _, w in mask)


def check_walks():
    small = Counter()
    diagonal = Counter()
    shifted = Counter()
    row_cost = 0
    for length, weight in [(6, 1), (4, -12), (2, 48), (0, -64)]:
        for end, mask, area in walk_data(length):
            if end == (0, 0):
                diagonal[mask] += weight
                small[length, 1] += area
                small[length, 2] += area**2
            elif end == (4, 0):
                shifted[mask] += weight
            if length in (2, 4):
                row_cost += (8 if length == 2 else 1) * area
    assert row_cost == 232
    assert sum(abs(v) for v in diagonal.values()) == 96
    assert diagonal[()] == 24
    assert sum(v for key, v in diagonal.items() if len(key) == 1) == 48
    assert sum(v for key, v in diagonal.items() if len(key) == 2) == 24
    assert shifted[()] == 4
    assert Counter(len(k) for k, v in shifted.items() if v and k) == {1: 8, 2: 6, 3: 4, 4: 2}
    assert all(v == 1 for k, v in shifted.items() if k)
    assert [small[n, j] for n in (4, 6) for j in (1, 2)] == [8, 8, 192, 240]
    print("Walk sums: central weights 24,48,24; shifted 4,8,6,4,2; row cost", row_cost)
    return small


def coefficients(a=2):
    d = [ONE.scaled(12), ONE] + [Z] * (ORDER - 1)
    t = sqrt_series(d)
    s = sqrt_series([t[0] + ONE.scaled(4)] + t[1:])
    reward = [x.over(4) for x in s]
    reward[0] -= Box.rational(a).over(4)
    reciprocal_t = divide_series([ONE] + [Z] * ORDER, t)
    c = [x.over(16) for x in divide_series(reciprocal_t, s)]
    second = divide_series([v.over(2) for v in reward], d)
    b = divide_series([x - y for x, y in zip(c, second)], t)
    return reward, c, b


def returns(n):
    return comb(n, n // 2)**2


def upper(box):
    return F(max(abs(box.lo), abs(box.hi)), SCALE)


def mean(series):
    return sum((series[n].scaled(returns(n)) for n in range(0, ORDER + 1, 2)), Z)


def check_series(small):
    reward, c, b = coefficients()
    cost = F(0)
    for n in range(4, ORDER + 1, 2):
        area = n*n // 16
        area2 = small[n, 2] if n < 8 else returns(n) * area**2
        area1 = small[n, 1] if n < 8 else returns(n) * area
        cost += 64 * area2 * (upper(reward[n]) + 8*upper(c[n]) + 96*upper(b[n]))
        cost += 384 * area1 * upper(b[n-1])
    neighbor = sum((b[n].scaled(returns(n+1)//4) for n in range(1, ORDER, 2)), Z)
    central = mean(b)
    alpha = mean(c).scaled(8) + central.scaled(48) - neighbor.scaled(16)
    # On |z|=11 all three analytic functions are bounded by 2.
    # All omitted error terms, starting at coarse walk length 42, are
    # bounded by 20000 n^4 (4/11)^n. This includes the open-path index n-1.
    start = ORDER + 2
    ratio = F(4, 11)
    assert ratio * F(start + 1, start)**4 < F(1, 2)
    tail = 2 * 20000 * start**4 * ratio**start
    assert tail < F(1, 10**6)
    coefficient_error = 1000 * ratio**(ORDER + 1)
    low = F(alpha.lo, SCALE) - coefficient_error
    high = F(alpha.hi, SCALE) + coefficient_error
    assert F("0.038") < low <= high < F("0.040")
    assert F(neighbor.lo, SCALE) > coefficient_error
    net = cost + F(24*central.hi + 56*neighbor.hi, SCALE) + tail + coefficient_error
    assert net < -F(1, 250)
    print("Coarse-loop error majorant through length 40:", float(cost))
    print("Tail allowance:", float(tail))
    print("Mean cosine coefficient:", float(low), float(high))
    print("Net adjacent-pair coefficient at most", float(net))
    print("Certified: alpha in (0.038,0.040) and pair penalty > 1/250.")


if __name__ == "__main__":
    check_scalar()
    check_series(check_walks())
