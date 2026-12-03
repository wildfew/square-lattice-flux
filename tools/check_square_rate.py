"""High-precision Bloch sums for the square-torus trial state (stdlib only).

Reports rounded diagnostics. The finite rational certificate is separate.
"""
from decimal import Decimal as D, localcontext
from functools import lru_cache


def atan_inverse(q):
    x = 1 / D(q)
    power = x
    total = x
    for k in range(1, 10000):
        power *= -x * x
        updated = total + power / (2*k + 1)
        if updated == total:
            return total
        total = updated
    raise ArithmeticError("Arctangent series failed to converge")


def square_sums(m, digits):
    with localcontext() as context:
        context.prec = digits
        pi = 16 * atan_inverse(5) - 4 * atan_inverse(239)

        @lru_cache(None)
        def cosine(k):
            # cos(pi*k/(2m)), reduced to [0,pi].
            index = k % (4*m)
            x = pi * min(index, 4*m-index) / (2*m)
            term = total = D(1)
            for j in range(1, 10000):
                term *= -x*x / ((2*j)*(2*j-1))
                updated = total + term
                if updated == total:
                    return total
                total = updated
            raise ArithmeticError("Cosine series failed to converge")

        penalty = current = D(0)
        for k in range(m):
            center = 12 + 2*cosine(4*k)
            for j in range(m):
                w_ref = center + 2*cosine(8*j)
                w_alt = center + 2*cosine(8*j+2)
                a, b = w_ref.sqrt(), w_alt.sqrt()
                e_ref, e_alt = (4+a).sqrt(), (4+b).sqrt()
                penalty += e_ref - e_alt
                # sin((2*pi*j+pi/2)/m) = cos(pi/2 - (2*pi*j+pi/2)/m)
                current += cosine(m-4*j-1)*2*(2+b)/(e_alt*b)
        penalty /= 4*m*m
        current /= 4*m*m
        return penalty, current, current**2/penalty


if __name__ == "__main__":
    print("side  twist cost/site    current/site      current^2/cost")
    for m in (3, 5, 7, 9, 15, 25, 41, 63):
        res = square_sums(m, m+35)
        replay = square_sums(m, m+48)
        if any(abs(x-y) > abs(y)*D("1e-12") for x, y in zip(res, replay)):
            raise ArithmeticError("Precision replay disagreed")
        cost, current, ratio = replay
        if cost <= 0 or ratio <= 1:
            raise ArithmeticError("Trial state failed on a listed size")
        print(f"{2*m:4d}  {cost:.7E}    {current:+.7E}    {ratio:.9f}")
