"""A stationary-chemical-potential lower bound for every signed flux network."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

from verify_bulk_stiffness import sqrt_box
from verify_coarse_trace import coefficients, mean, ORDER, returns, upper, walk_data
from verify_global_moments import walk_table
from verify_ninth_flux import Box, ONE, SCALE

LAMBDA = F(118, 10**6)
SLOPES = (F("1.7558798"), F("1.7558800"))


def check_envelope():
    """Bound a convex divided difference by its tangent at q=5."""
    a = Box(int(SLOPES[0] * SCALE), int(SLOPES[1] * SCALE))
    floor = SCALE
    for i in range(8192):
        d = Box((8192 + i)*SCALE//1024, (8193 + i)*SCALE//1024)
        t = sqrt_box(d)
        s = sqrt_box(ONE.scaled(4) + t)
        c = ONE.positive_div((t*s).scaled(16))
        b = (c - (s-a).positive_div(d.scaled(8))).positive_div(t)
        assert b.hi < 0 and c.lo * 200 > SCALE
        u = s + ONE.scaled(3)
        r = ONE.positive_div((s*u*u).scaled(4))
        minus_derivative = r.positive_div(u.scaled(3))
        linear = b - minus_derivative
        value = c + b*t + r + minus_derivative*(ONE.scaled(5) + t)
        value -= (linear*linear).positive_div(Box.rational(4*LAMBDA))
        floor = min(floor, value.lo)
    assert floor > SCALE // 20000
    print("Tangent quadratic minimum exceeds 1/20000 throughout both intervals.")


def check_residual():
    # W^2 - T^2, where W = H^4 - 8 H^2 + 4.
    weights = {8: 1, 6: -16, 4: 72, 2: -64}
    data = {(): 12}
    for n, coeff in weights.items():
        counts, _ = walk_table(n)
        for key, val in counts.items():
            data[key] = data.get(key, 0) + coeff*val
    pair = ((0, 0), (0, 1))
    square = ((0, 0), (0, 1), (1, 0), (1, 1))
    assert {k: v for k, v in data.items() if v} == {(): 144, pair: -160, square: 16}
    print("Residual trace weights (constant, pair, square): 144 -160 16.")


def canonical(mask):
    def transform(swap, i, j, sign):
        trip = [(i*(y if swap else x), j*(x if swap else y), sign*w)
                for (x, y), w in mask]
        x0 = min((x for x, _, _ in trip), default=0)
        y0 = min((y for _, y, _ in trip), default=0)
        return tuple(sorted((x-x0, y-y0, w) for x, y, w in trip))
    return min(transform(*choice) for choice in product([0, 1], [-1, 1], [-1, 1], [-1, 1]))


def all_angles():
    weights = Counter({(): 12})
    for n, k in [(8, 1), (6, -16), (4, 72), (2, -64)]:
        for end, mask, _ in walk_data(n):
            if end == (0, 0):
                weights[canonical(mask)] += k
    assert {k: v for k, v in weights.items() if v} == {
        (): 152, ((0, 0, -1),): 288, ((0, 0, -2),): 8,
        ((0, 0, -1), (0, 1, -1)): 192, ((0, 0, -1), (0, 1, 1)): 32,
        ((0, 0, -1), (1, 1, -1)): 32, ((0, 0, -1), (1, 1, 1)): 32,
        ((0, 0, -1), (0, 1, -1), (0, 2, -1)): 32,
        ((0, 0, -1), (0, 1, -1), (1, 0, -1)): 64,
        ((0, 0, -1), (0, 1, -1), (1, 0, -1), (1, 1, -1)): 16}
    print("Continuous residual: all ten winding classes matched.")
    assert 450*352 < 160000 and 352 < 10*36


def check_signed():
    # Bound the three coefficient sums at the endpoints by convexity in a.
    tail = 2 * 20000 * (ORDER + 2)**4 * F(4, 11)**(ORDER + 2)
    assert tail < F(1, 10**6)
    for a in SLOPES:
        reward, c, b = coefficients(a)
        # At zero flux every coarse holonomy is 1. The cubic contribution
        # is exact here, so this tests the chosen scalar bound itself.
        neighbor = sum((b[n].scaled(returns(n+1)//4)
                        for n in range(1, ORDER, 2)), ONE.scaled(0))
        cubic = mean(c).scaled(8) + (mean(b) + neighbor).scaled(96)
        residual = returns(8) - 16*returns(6) + 72*returns(4) - 64*returns(2) + 12
        assert residual == 848
        remainder = 1000 * F(4, 11)**(ORDER+1)
        lo = F(cubic.lo, SCALE) + residual*LAMBDA - remainder
        hi = F(cubic.hi, SCALE) + residual*LAMBDA + remainder
        assert F(".061") < lo <= hi < F(".063")
        print("Flat-field majorant excess at", a, "in", float(lo), float(hi))
        loop = F(0)
        mixed = F(0)
        for n in range(4, ORDER+1, 2):
            area2 = {4: 8, 6: 240}.get(n, returns(n)*(n*n//16)**2)
            loop += 64*area2*upper(reward[n])
            area1 = {4: 8, 6: 192}.get(n, returns(n)*(n*n//16))
            mixed += area1*(12*(8*upper(c[n])+48*upper(b[n])) + 800*upper(b[n-1]))
        diag = F(b[0].hi + 4*b[2].hi, SCALE)
        diag += sum(returns(n)*upper(b[n]) for n in range(4, ORDER+1, 2))
        edge = sum(returns(n+1)*upper(b[n])/4 for n in range(1, ORDER, 2))
        total = loop + 24*(diag+edge) + 160*LAMBDA + tail
        assert diag < 0 and total < -F(35, 10000)
        assert mixed + tail < F(".010")
        assert 16*edge + 96*LAMBDA + tail < F(".0133")
        assert F(".010") + 6*F(".0133") < F(".09")
        assert 12*F(".0133") + 144*LAMBDA < F(".18")
        assert F(".0035") - F(".09")/40 - F(".18")/1600 > F(".001")
        print("Mixed curvature cost", float(mixed + tail),
              "triple coefficient", float(16*edge+96*LAMBDA+tail))
        print("a", a, "loop cost", float(loop), "diagonal", float(diag),
              "edge", float(edge), "net upper bound", float(total))
    print("Smoothed grand potential penalty exceeds 0.0035 per interface edge before winding.")


if __name__ == "__main__":
    check_envelope()
    check_residual()
    all_angles()
    check_signed()
