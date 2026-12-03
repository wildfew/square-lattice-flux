"""Certify three all-holonomy comparisons using integer Harper supersolutions."""

from fractions import Fraction as F
from math import factorial


# Each entry records L, the upper Harper diagonal in thousandths, a positive
# test vector (reflection halves), and rational edge and occupied-mean bounds.
EXAMPLES = {
    8: (4, [2001, 1416, 1, -1413, -1999],
        [100000, 64533, 21092, 4875, 1843], 3293, 3414),
    9: (6, [2001, 1534, 349, -999, -1878],
        [100000, 68082, 24561, 5953, 1404], 3364, 3464),
    12: (6, [2001, 1734, 1001, 1, -999, -1731, -1999],
         [100000, 75502, 34242, 10447, 2427, 497, 181], 3517, 3527),
}


def atan_bounds(inverse):
    # Alternating arctangent series, through adjacent odd powers.
    upper = sum(F((-1)**k, (2*k+1)*inverse**(2*k+1)) for k in range(9))
    return upper - F(1, 19 * inverse**19), upper


def pi_bounds():
    lo5, hi5 = atan_bounds(5)
    lo239, hi239 = atan_bounds(239)
    # Machin's identity follows by taking the tangent on (0, pi/2).
    return 16*lo5 - 4*hi239, 16*hi5 - 4*lo239


def cos_bounds(pi_multiple):
    if not 0 <= pi_multiple <= 1:
        raise ValueError("argument must lie in [0, pi]")
    # Taylor's absolute remainder through degree 19; powers of the
    # nonnegative argument vary monotonically on its rational enclosure.
    pl, ph = pi_bounds()
    lo, hi = pi_multiple * pl, pi_multiple * ph
    lower = upper = F(0)
    for k in range(10):
        low_term = lo**(2*k) / factorial(2*k)
        high_term = hi**(2*k) / factorial(2*k)
        if k % 2:
            lower -= high_term
            upper -= low_term
        else:
            lower += low_term
            upper += high_term
    error = hi**20 / factorial(20)
    return lower - error, upper + error


def verify(q, example):
    size, diagonal, vector, upper, lower = example
    particles, remainder = divmod(size**2, q)
    if remainder:
        raise ArithmeticError("incompatible flux")
    for k, bound in enumerate(diagonal):
        if 2000 * cos_bounds(F(2*k, q))[1] > bound:
            raise ArithmeticError(f"q={q}, diagonal {k}")
    v = [vector[min(k, q-k)] for k in range(q)]
    for k in range(q):
        d = diagonal[min(k, q-k)]
        if 1000*(v[k-1] + v[(k+1) % q]) + d*v[k] >= upper*v[k]:
            raise ArithmeticError(f"q={q}, supersolution row {k}")
    c = lambda x: cos_bounds(x)[0]
    if particles == 2:
        trial = 2 + 2*c(F(1, size))
    elif particles == 3:
        trial = F(4, 3)*(2*c(F(2, 3*size)) + c(F(4, 3*size)))
    elif particles == 4:
        trial = 4*c(F(1, size))
    else:
        raise ValueError("unimplemented momentum shell")
    if trial <= F(lower, 1000) or lower <= upper:
        raise ArithmeticError("occupied mean comparison")
    print(f"q={q}, L={size}, N={particles}: "
          f"uniform energy minus flat energy per particle > {F(lower-upper, 1000)}")


if __name__ == "__main__":
    for denominator, example in EXAMPLES.items():
        verify(denominator, example)
