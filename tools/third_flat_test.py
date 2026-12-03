"""Rational upper test of the bulk defect ratio at one third by zero flux."""
from fractions import Fraction as F
from math import comb, isqrt

M, scale = 128,10**12
p = F(22,7)
a0, a1 = F('1.30170167'), F('1.30170168')


def lower(j):
    j = min(j,M-j)
    if 2*j == M:
        return -scale
    x = 2*p*j/M
    assert x < F(314,100)
    term = s = F(1)
    for k in range(1,18):
        term *= -x*x/((2*k)*(2*k-1))
        s += term
    return int((scale*s)//1)


def main():
    # Reference magnitude. All omitted even coefficients are negative.
    term = total = F(1)
    for n in range(0,20,2):
        term *= F(9*n*n-1,288*(n+2)*(n+1))
        total += term*comb(n+2,n//2+1)**2
    assert total > 0
    ref = ((isqrt(6*scale**2)+1)*total/scale-a0)/3
    # Conditional Jensen on squares centered at 2*pi*(j,k)/M.
    cosines = [lower(j) for j in range(M)]
    factor = 2*(1-p*p/(6*M*M))/scale
    assert factor > 0
    flat = sum(max(0,factor*(x+y)-a1) for x in cosines for y in cosines)/(M*M)
    assert 0 < (ref-flat)*F(2,9) < F(1,100)
    print("Reference magnitude upper, zero-field magnitude lower (units 1e-9):",
          -((-10**9*ref)//1), (10**9*flat)//1)
    print("Certified bulk ratio at one third < 1/100.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
