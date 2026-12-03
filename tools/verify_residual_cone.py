"""Rational verification of the stationary trace bound with moment remainders."""
from collections import Counter
from fractions import Fraction as F

from verify_bulk_stiffness import sqrt_box
from verify_coarse_trace import coefficients, DIRECTIONS, ORDER, returns, upper
from verify_ninth_flux import Box, ONE, SCALE
from verify_signed_grand import SLOPES


def area_moments(n):
    """Absolute winding area, including self-intersections and repeated edges."""
    totals = Counter()
    def visit(x, y, left, winding):
        if abs(x)+abs(y) > left:
            return
        if left == 0:
            totals[sum(abs(v) for v in winding.values())] += 1
            return
        for dx, dy in DIRECTIONS:
            changed = winding
            if dy and x:
                changed = winding.copy()
                for j in range(min(x, 0), max(x, 0)):
                    changed[j, y+min(dy, 0)] += dy if x > 0 else -dy
            visit(x+dx, y+dy, left-1, changed)
    visit(0, 0, n, Counter())
    assert sum(totals.values()) == returns(n)
    return tuple(sum(k**j*v for k, v in totals.items()) for j in (1, 2))


def loop_budget():
    areas = {n: area_moments(n) for n in (4, 6, 8, 10)}
    assert list(areas.values()) == [(8, 8), (192, 240), (3728, 5856), (67200, 129120)]
    print("Absolute area sums (first and second moments):", areas)
    for a in SLOPES:
        s, c, b = coefficients(a)
        loss = F(0)
        for n in range(4, ORDER+1, 2):
            count = returns(n)
            area = n*n//16
            u, v = areas.get(n, (count*area, count*area**2))
            loss += 64*v*upper(s[n])+8*u*(8*upper(c[n])+48*upper(b[n]))
            loss += 208*u*upper(b[n-1])
        diag = F(b[0].hi+4*b[2].hi, SCALE)
        diag += sum(returns(n)*upper(b[n]) for n in range(4, ORDER+1, 2))
        edge = sum(returns(n+1)*upper(b[n])/4 for n in range(1, ORDER, 2))
        tail = 2*20000*(ORDER+2)**4*F(4, 11)**(ORDER+2)
        gain = -24*diag-56*edge-loss-tail
        assert gain > F(".01615")
        print("a", a, "loop loss", float(loss), "net gain >=", float(gain))


def positive_cubic(poly, lo, hi, depth=0):
    """Certify positivity of a cubic on [lo,hi] by scaled Bernstein coefficients."""
    x = Box.rational(lo)
    w = Box.rational(hi-lo)
    a, b, c, d = poly
    f0 = a + x*(b+x*(c+x*d))
    f1 = w*(b+x*(c.scaled(2)+x*d.scaled(3)))
    f2 = w*w*(c+x*d.scaled(3))
    f3 = w*w*w*d
    rows = [f0, f0+f1.over(3), f0+(f1.scaled(2)+f2).over(3), f0+f1+f2+f3]
    if min(v.lo for v in rows) > 0:
        return depth
    if depth > 9 or rows[0].hi < 0 or rows[3].hi < 0:
        raise ArithmeticError((lo, hi, [v.lo/SCALE for v in rows]))
    mid = (lo+hi)/2
    return max(positive_cubic(poly, lo, mid, depth+1),
               positive_cubic(poly, mid, hi, depth+1))


def check_scalar():
    a = Box(int(SLOPES[0]*SCALE), int(SLOPES[1]*SCALE))
    depth = 0
    floor = SCALE
    # Use the tangent to 1/[4s(s+sqrt(4+q))^2] at q=q0, separately for
    # the affine and quadratic envelopes. All divisions round outwards.
    scale = Box.rational(F(1, 10**6))
    for i in range(8192):
        d = Box((8192+i)*SCALE//1024, (8193+i)*SCALE//1024)
        t = sqrt_box(d)
        s = sqrt_box(ONE.scaled(4)+t)
        c = ONE.positive_div((t*s).scaled(16))
        b = (c-(s-a).positive_div(d.scaled(8))).positive_div(t)
        u = d-ONE.scaled(12)
        # Quadratic envelope depending on the coarse shift T.
        lam = scale*(ONE.scaled(49)-u.scaled(9)+(u*u).scaled(2))
        assert lam.lo > 0 and b.hi < 0
        q0 = ONE.scaled(5)+((d-ONE.scaled(8)).scaled(7)).over(10)
        y = sqrt_box(ONE.scaled(4)+q0)
        r = ONE.positive_div((s*(y+s)*(y+s)).scaled(4))
        v = r.positive_div(y*(y+s))
        linear = b-v
        margin = c+b*t+r+v*(q0+t)-(linear*linear).positive_div(lam.scaled(4))
        floor = min(floor, margin.lo)
        assert margin.lo > 0, (i, margin.lo/SCALE)
        # Affine envelope in q. The zero branch is needed only on [-4,0].
        p, w = scale.scaled(-34), scale.scaled(45)
        zero = [c-(b*t).scaled(2)+p*d, b-(p*t).scaled(2)+w*d, p-(w*t).scaled(2), w]
        depth = max(depth, positive_cubic(zero, F(-4), F(0)))
        q0 = ONE.scaled(5).over(2)
        y = sqrt_box(ONE.scaled(4)+q0)
        r = ONE.positive_div((s*(y+s)*(y+s)).scaled(4))
        v = r.positive_div(y*(y+s))
        main = [c+(b*t).scaled(2)+r+v*q0+p*d, b-v+(p*t).scaled(2)+w*d,
                p+(w*t).scaled(2), w]
        depth = max(depth, positive_cubic(main, F(-1), F(12)))
    print("Scalar envelopes: 8192 outward boxes, quadratic tangent margin >",
          floor/SCALE*.999, "affine Bernstein depth", depth)


if __name__ == "__main__":
    loop_budget()
    check_scalar()
