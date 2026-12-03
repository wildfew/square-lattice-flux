"""Certify the first-harmonic criterion for denominators with square factors."""

from fractions import Fraction as F
from math import isqrt

from verify_ninth_flux import Box, ONE, SCALE, Z, continuant, cospi, sinpi


def diagonal(q, v):
    return [cospi(v+F(2*k, q)).scaled(2) for k in range(q)]


def minors(z, d):
    q = len(d)
    t = [z-b for b in d]*2
    return [continuant(t[j+1:j+q]) for j in range(q)]


def path_derivative(terms):
    prev, cur, previous_derivative, derivative = Z, ONE, Z, Z
    for term in terms:
        new_derivative = cur+term*derivative-previous_derivative
        prev, cur = cur, term*cur-prev
        previous_derivative, derivative = derivative, new_derivative
    return derivative


def critical_equation(z, d):
    t = [z-x for x in d]
    return path_derivative(t)-path_derivative(t[1:-1])


def numerator(z, q, s, v):
    m = minors(z, diagonal(q, v))
    return sum(((sinpi(v+F(2*j, q))*sinpi(F(2*j, s))*x).scaled(-2)
                for j, x in enumerate(m)), Z)


def verify(q, s):
    a = Box.rational(4-F(10, q))
    b = Box.rational(4)
    # Delete the site closest to the potential maximum. The open-path
    # diagonal below majorizes the remaining sites simultaneously for all v.
    prev, cur = Z, ONE
    for j in range(1, q):
        r = min(j, q-j)
        d = cospi(F(2*r-1, q)).scaled(2)
        prev, cur = cur, (a-d)*cur-prev
        if cur.lo <= 0:
            raise ArithmeticError(f"s={s}: interlacing separator, row {j}")
    d0 = diagonal(q, F(0))
    if critical_equation(a, d0).hi >= 0 or critical_equation(b, d0).lo <= 0:
        raise ArithmeticError(f"s={s}: critical bracket")
    left, right = a.lo, b.hi
    for _ in range(200):
        mid = (left+right)//2
        value = critical_equation(Box(mid, mid), d0)
        if value.lo > 0:
            right = mid
        elif value.hi < 0:
            left = mid
        else:
            break
    c = Box(left, right)
    t = [c-d for d in d0]
    tc = continuant(t)-continuant(t[1:-1])+ONE.scaled(2)
    if tc.hi >= -4*SCALE:
        raise ArithmeticError(f"s={s}: uniform upper band inclusion")
    n0 = numerator(c, q, s, F(0))
    n1 = numerator(c, q, s, F(1, q)).positive_div(cospi(F(1, s)))
    coef_a, coef_b = (n0+n1).over(2), (n0-n1).over(2)
    abs_b = max(abs(coef_b.lo), abs(coef_b.hi))
    if coef_a.hi >= 0 or 2*abs_b >= -coef_a.hi:
        raise ArithmeticError(f"s={s}: leading harmonics")
    unit = SCALE//10**10
    lo, hi = c.lo//unit, -((-c.hi)//unit)
    return (f"s={s:2d}  q={q:3d}  [{lo}, {hi}] / 10^10 contains c; "
            f"P(c)<-4, A(c)<0, 2|B(c)|<|A(c)|")


if __name__ == "__main__":
    count = 0
    for q in range(9, 197):
        divisors = [s for s in range(3, isqrt(q)+1) if q % (s*s) == 0]
        if divisors:
            print(verify(q, max(divisors)))
            count += 1
    print(f"{count} fixed denominators certified")
