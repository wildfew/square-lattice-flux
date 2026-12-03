"""Outward-rounded rational certificates for the one-ninth-flux theorem."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path
import re


DIGITS = 90
SCALE = 10**DIGITS


def ceildiv(a, b):
    return -((-a) // b)


class Box:
    """Both stored integers are endpoints on the grid SCALE^(-1) Z."""

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @classmethod
    def rational(cls, x):
        f = F(x) * SCALE
        return cls(f.numerator // f.denominator, ceildiv(f.numerator, f.denominator))

    def __add__(a, b):
        return Box(a.lo+b.lo, a.hi+b.hi)

    def __sub__(a, b):
        return Box(a.lo-b.hi, a.hi-b.lo)

    def __mul__(a, b):
        products = [a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi]
        return Box(min(products)//SCALE, ceildiv(max(products), SCALE))

    def positive_div(a, b):
        if b.lo <= 0:
            raise ArithmeticError("uncertified positive denominator")
        return a * Box(SCALE**2 // b.hi, ceildiv(SCALE**2, b.lo))

    def scaled(a, n):
        return Box(min(n*a.lo, n*a.hi), max(n*a.lo, n*a.hi))

    def over(a, n):
        if n <= 0:
            raise ValueError("positive integer required")
        return Box(a.lo//n, ceildiv(a.hi, n))


Z, ONE = Box.rational(0), Box.rational(1)


def atan_interval(q):
    lower = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(70))
    return Box(Box.rational(lower).lo, Box.rational(lower + F(1, 141*q**141)).hi)


PI = atan_interval(5).scaled(16) - atan_interval(239).scaled(4)


@lru_cache(None)
def cospi(s):
    s = F(s) % 2
    s = min(s, 2-s)
    x = PI * Box.rational(s)
    neg_square = (x*x).scaled(-1)
    term = total = ONE
    for k in range(1, 56):
        term = (term*neg_square).over(2*k*(2*k-1))
        total += term
    # Taylor through degree 111 with argument at most 4.
    err = ceildiv(SCALE*4**112, factorial(112))
    return Box(total.lo-err, total.hi+err)


def sinpi(s):
    return cospi(F(1, 2)-s)


def continuant(terms):
    prev, cur = Z, ONE
    for t in terms:
        prev, cur = cur, t*cur-prev
    return cur


def cyclic(z, d, cosu):
    t = [z-x for x in d]
    return continuant(t) - continuant(t[1:-1]) - cosu.scaled(2)


def minors(z, d):
    doubled = [z-x for x in d]*2
    return [continuant(doubled[k+1:k+9]) for k in range(9)]


def rows(v):
    d = [cospi(v+F(2*k, 9)).scaled(2) for k in range(9)]
    deriv = [(sinpi(v+F(2*k, 9))*sinpi(F(2*k, 3))).scaled(-2) for k in range(9)]
    return d, deriv


def lean_inputs():
    source = Path(__file__).resolve().parents[1] / "lean" / "NinthFlux.lean"
    lean = source.read_text(encoding="utf-8")
    unit = SCALE//10**6
    for v, suffix in ((F(0), "Zero"), (F(1, 3), "Third")):
        for name, values in zip(("diag", "deriv"), rows(v)):
            label = name+suffix
            matched = re.search(r"def "+label+r" : List Int :=\s*\[([^\]]+)\]", lean)
            if matched is None:
                raise ArithmeticError(f"missing Lean table {label}")
            bounds = [int(k.strip()) for k in matched.group(1).split(",")]
            if len(bounds) != len(values) or any(
                    k*unit > value.lo or (k+2)*unit < value.hi
                    for k, value in zip(bounds, values)):
                raise ArithmeticError(f"incorrect Lean enclosure {label}")
    print("All 36 trigonometric input intervals in lean/NinthFlux.lean certified")


def numerator(z, v):
    d, deriv = rows(v)
    return sum((a*b for a, b in zip(deriv, minors(z, d))), Z)


def polynomial_continuant(d):
    previous, cur = [], [ONE]
    for x in d:
        new = [Z] + cur
        for j, c in enumerate(cur):
            new[j] = new[j] - x*c
        for j, c in enumerate(previous):
            new[j] = new[j] - c
        previous, cur = cur, new
    return cur


def horner(p, x):
    y = Z
    for c in reversed(p):
        y = y*x+c
    return y


def between(x, a, b):
    if not a*SCALE < x.lo <= x.hi < b*SCALE:
        raise ArithmeticError(f"interval failed: {[x.lo, x.hi]} vs {[a,b]}")


def analytic_constants():
    d, _ = rows(F(0))
    p = polynomial_continuant(d)
    for j, c in enumerate(polynomial_continuant(d[1:-1])):
        p[j] = p[j]-c
    p[0] = p[0]+ONE.scaled(2)  # D(z;0,0) + 4
    edge = Box.rational(F(33, 10))
    if horner(p, edge).hi >= -4*SCALE:
        raise ArithmeticError("bottom of the upper band")
    r = [1, 2, 3, 4, 4, 3, 2, 1]
    major = [cospi(F(2*k-1, 9)).scaled(2) for k in r]
    for length in range(1, 9):
        if continuant(edge-x for x in major[:length]).lo <= 0:
            raise ArithmeticError("second band bound")
    lower, upper = Box.rational(F(3058, 1000)), Box.rational(F(3059, 1000))
    dp = [c.scaled(j) for j, c in enumerate(p) if j]
    if horner(dp, lower).hi >= 0 or horner(dp, upper).lo <= 0:
        raise ArithmeticError("critical bracket")
    # Taylor coefficients of P''(lower+x) are positive.
    ddp = [c.scaled(j) for j, c in enumerate(dp) if j]
    for k in range(len(ddp)):
        shifted = [ddp[j].scaled(comb(j, k)) for j in range(k, len(ddp))]
        if horner(shifted, lower).lo <= 0:
            raise ArithmeticError("critical point uniqueness")
    c = Box(lower.lo, upper.hi)
    t = horner(p, c)
    n0, npi = numerator(c, 0), numerator(c, F(1, 3))
    a, b = (n0-npi).over(2), (n0+npi).over(2)
    between(t, -1950, -1840)
    between(a, -3120, -2940)
    between(b, 190, 350)
    print("3058/1000 < c < 3059/1000; -1950 < P(c) < -1840")
    print("-3120 < A(c) < -2940; 190 < B(c) < 350")


def isolate(d, cu):
    lo, hi = 33*SCALE//10, 4*SCALE
    for _ in range(108):
        mid = (lo+hi)//2
        val = cyclic(Box(mid, mid), d, cu)
        if val.hi < 0:
            lo = mid
        elif val.lo > 0:
            hi = mid
        else:
            # The residue interval may contain zero at a bisection point.
            # Accept only after exhibiting an enclosing sign change.
            delta = SCALE//10**36
            left, right = Box(mid-delta, mid-delta), Box(mid+delta, mid+delta)
            if cyclic(left, d, cu).hi >= 0 or cyclic(right, d, cu).lo <= 0:
                raise ArithmeticError("unresolved bisection step")
            return Box(left.lo, right.hi)
    return Box(lo, hi)


def finite_current(m):
    if m % 3 == 0:
        raise ValueError("the three-channel unfolding requires gcd(m,3)=1")
    beta = F(1, 3) if m % 2 == 0 else F(0)  # in units of pi
    u_angles = Counter()
    for k in range(m):
        s = F(2*k+3*beta, m) % 2
        u_angles[min(s, 2-s)] += 1
    current = Z
    for h in range(m):
        d, dh = rows(F(2*h+beta, 3*m))
        for u, multiplicity in u_angles.items():
            z = isolate(d, cospi(u))
            ms = minors(z, d)
            num = sum((a*b for a, b in zip(dh, ms)), Z)
            current += num.positive_div(sum(ms, Z)).scaled(multiplicity)
    current = current.over(m*m)
    if current.lo <= 0 <= current.hi:
        raise ArithmeticError(f"zero not excluded for m={m}")
    # Round out again, on a coarser decimal grid, for legible exact endpoints.
    keep = max(0, len(str(max(abs(current.lo), abs(current.hi))))-5)
    step = 10**keep
    lower, upper = current.lo//step, ceildiv(current.hi, step)
    if lower*upper <= 0:
        raise ArithmeticError("summary endpoints lost the sign")
    print(f"L={3*m:2d}  N={m*m:3d}  {lower} * 10^{keep-DIGITS} < J < "
          f"{upper} * 10^{keep-DIGITS}")


if __name__ == "__main__":
    analytic_constants()
    lean_inputs()
    for multiplier in (2, 4, 5, 7, 8, 10, 11, 13, 14, 16, 17, 19, 20):
        finite_current(multiplier)
