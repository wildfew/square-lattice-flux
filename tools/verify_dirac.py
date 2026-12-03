"""Exact checks on normalizations in the Dirac heat-trace argument."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb

STEPS = ((1,0),(-1,0),(0,1),(0,-1))


def area_moments():
    paths = Counter({(0,0,0):1})
    for n in range(1,33):
        new = Counter()
        for (x,y,area),count in paths.items():
            for u,v in STEPS:
                if abs(x+u)+abs(y+v) <= 32-n:
                    new[x+u,y+v,area+x*v] += count
        paths = new
        if n%2:
            continue
        r = comb(n,n//2)**2
        closed = {a:k for (x,y,a),k in paths.items() if x==y==0}
        assert sum(closed.values()) == r
        assert all(closed.get(-a)==v for a,v in closed.items())
        val = F(sum(a*a*c for a,c in closed.items()),r)
        assert val == F(n*n*(n-2),48*(n-1))
        assert val < F(n*n,48)
    print("Square-walk counts and signed area second moments at all even lengths through 32.")


def diagonal_bridge():
    for n in (2,4,6,8):
        words = [w for w in product((-1,1),repeat=n) if sum(w)==0]
        for i in range(n):
            for j in range(n):
                cov = F(sum(w[i]*w[j] for w in words),len(words))
                assert cov == F(n*int(i==j)-1,n-1)
        for x,y in product(words,repeat=2):
            u,area = 0,0
            for a,b in zip(x,y):
                area += u*((a-b)//2)
                u += (a+b)//2
            bilinear = sum(x[i]*y[j]-y[i]*x[j] for i in range(n) for j in range(i+1,n))
            assert bilinear == -4*area
    print("Diagonal bridge covariance and the factor 1/4 in the area formula through length 8.")


def multiply(a,b):
    # Formal monomials U^i V^j w^k with UV=-w VU. The full trace is
    # obtained by keeping i=j=0, with w=e^{ib} a free Laurent parameter.
    c = Counter()
    for (i,j,k),r in a.items():
        for (u,v,l),s in b.items():
            c[i+u,j+v,k+l-j*u] += (-1 if j*u%2 else 1)*r*s
    return Counter({k:v for k,v in c.items() if v})


def moments():
    h = Counter({(x,y,0):1 for x,y in STEPS})
    a = Counter({(2*x,2*y,0):1 for x,y in STEPS})
    a[0,0,0] = 4
    b = Counter()
    for x,y in product((-1,1),repeat=2):
        b[x,y,0] += 1
        b[x,y,-x*y] -= 1
    comp = a.copy()
    comp.update(b)
    assert multiply(h,h) == comp
    one = Counter({(0,0,0):1})
    hs = one
    for n in range(1,11):
        hs = multiply(hs,h)
        if n%2:
            continue
        # Expand all noncommutative words in A and bM separately.
        total = Counter()
        for word in product((0,1),repeat=n//2):
            v = one
            for s in word:
                v = multiply(v,(a,b)[s])
            trace = Counter({k:r for (x,y,k),r in v.items() if x==y==0})
            if sum(word)%2:
                assert not trace
            total.update(trace)
        assert Counter({k:r for k,r in total.items() if r}) == Counter(
            {k:r for (x,y,k),r in hs.items() if x==y==0})
    print("Formal magnetic Laurent moments through degree 10 and odd-turn cancellation.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    area_moments()
    diagonal_bridge()
    moments()
