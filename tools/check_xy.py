"""Exact diagnostics for the independent XY example. No floating point or optimizer."""
from fractions import Fraction as F
from random import Random
from itertools import product


def east(a, i, j):
    return a[i % len(a)][j % len(a[0])]


def square(u, v):
    return (u[0]-v[0])**2+(u[1]-v[1])**2


def check(a):
    g = b = c = s = 0
    volume = len(a)*len(a[0])
    for i, row in enumerate(a):
        for j, z in enumerate(row):
            g += z[0]**2
            for di, dj in ((1, 0), (0, 1)):
                u, v = east(a, i+di, j+dj), east(a, i+2*di, j+2*dj)
                b += square(z, u)
                c += square(z, v)
                s += (z[0]-u[0]+v[0])**2
                s += sum((1+t*z[1])*(1-t*u[1])*(1+t*v[1]) for t in (-1, 1))
    assert 2*b-c+6*g == s >= 0 and c <= 8*volume
    for k in (F(0), F(1, 7), F(1, 2), F(11, 10)):
        e = 4*g+b-k*c
        assert e-(1-2*k)*(4*g+b) == k*(2*g+s) >= 0
        if 2*k >= 1:
            assert e >= (4-8*k)*volume
    return tuple(F(x, volume) for x in (g, b, c, s))


def main():
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled.')
    rng = Random(106)
    def rotor():
        t = F(rng.randrange(-11, 12), rng.randrange(1, 8))
        return ((1-t*t)/(1+t*t), 2*t/(1+t*t))
    for n in range(1, 9):
        for m in range(1, 9):
            check([[rotor() for _ in range(n)] for _ in range(m)])
    print('64 two-dimensional rational rotor arrays passed.')
    def sign(t):
        return (0, t)
    for n in range(1, 11):
        for bits in product((1, -1), repeat=n):
            g,b,c,s = check([[sign(v) for v in bits]])
            isolated = any(bits[j-1] == bits[(j+1) % n] == -bits[j] for j in range(n))
            assert (s > 0) == isolated
    print('2046 cyclic sign words checked for the critical equality condition.')
    for n in (2, 3, 8, 53, 300):
        g,b,c,s = check([[sign(1)]*n+[sign(-1)]*n])
        assert (g,b,c,s) == (0,F(4,n),F(8,n),0)
    print('Sparse wall witnesses passed at widths 2, 3, 8, 53, 300.')
    t = (1,1,-1,-1)
    g,b,c,s = check([[sign(i*j) for i in t] for j in t])
    assert (g,b,c,s) == (0,4,8,0)
    print('4 x 4 strong-coupling equality witness passed.')


if __name__ == '__main__':
    main()
