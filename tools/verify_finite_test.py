"""Exact small-order checks for reflected plaquette samples and spectral corrections."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb
from verify_ninth_flux import SCALE, Z
from verify_coarse_trace import coefficients, ORDER

from verify_coarse_trace import walk_data


def fold(j, size):
    k = j % (2*size)
    return min(k, 2*size-1-k)


def checkerboard():
    # A spatial checkerboard change of plaquette phase has h=0 and G=sin^2(2 theta).
    reward, _, _ = coefficients()
    def moment(k):
        return comb(k, k//2) if k % 2 == 0 else 0

    def weight(k):
        return F(moment(k), 2) - F(moment(k+1), 4)

    value = Z
    for n in range(2, ORDER+1):
        j = n-2
        avg = sum(comb(j, i)*weight(i)*weight(j-i) for i in range(j+1))
        scale = -32*n*(n-1)*avg
        assert scale.denominator == 1
        value += reward[n].scaled(scale.numerator)
    # Cauchy on radius 11 for s, whose modulus is below 3.
    start = ORDER+1
    assert F(start+1, start-1)*F(4, 11) < F(1, 2)
    tail = 3*start*(start-1)*F(4, 11)**start
    lo, hi = F(value.lo, SCALE)-tail, F(value.hi, SCALE)+tail
    assert F(".0037414437") < lo <= hi < F(".0037414440")
    print("Checkerboard limiting ratio in", float(lo), float(hi))


def reflection():
    for m in range(1, 65):
        steps = Counter(fold(k+1, m)-fold(k, m) for k in range(2*m))
        assert steps == Counter({0: 2, 1: m-1, -1: m-1})
        for s in range(1, 1+m//2):
            interior = sum(all(fold(k+j, m) == fold(k, m)+sign*j
                               for j in range(-s, s+1))
                           for sign in (1, -1) for k in range(2*m))
            assert 1-F(interior, 2*m)**2 <= F(4*s, m)
    # At a fold the pair contributes twice the squared cosine.
    for m in range(1, 65):
        for g, h in product((0, 1), repeat=2):
            expected = g + F(m-1, m)*h + F(2*g, m)
            assert expected == (1+F(2, m))*g + (1-F(1, m))*h
    print("Exact repeated edges, interior fractions and d-averages for widths 1 through 64.")


def add(p, q, k=1):
    out = Counter(p)
    for key, val in q.items():
        out[key] += k*val
    return Counter({key: v for key, v in out.items() if v})


def moments():
    # A raw winding coefficient is a Laurent monomial in the unit face variables.
    # Identify translated windings under the spatial average.
    moments = {}
    def anchored(mask):
        if not mask:
            return ()
        i = min(x for (x, y), w in mask)
        j = min(y for (x, y), w in mask)
        return tuple(((x-i, y-j), w) for (x, y), w in mask)
    for n in (0, 2, 4, 6, 8):
        moments[n] = Counter(anchored(mask) for end, mask, _ in walk_data(n)
                             if end == (0, 0))
    def corrected(p):
        val = grad = 0
        for mask, weight in p.items():
            k = sum(w for _, w in mask)
            val += weight*(1, 0, -1, 0)[k % 4]
            grad -= weight*k*(0, 1, 0, -1)[k % 4]
        shift = Counter({(): -val})
        for sign in (1, -1):
            shift[(((0, 0), sign),)] = F(grad, 2)
        return add(p, shift)

    powers = [{0: F(1)}, {1: F(1, 4)}]
    for n in range(2, 9):
        powers.append(add({k+1: v/2 for k, v in powers[n-1].items()}, powers[n-2], -1))
    def trace(poly):
        p = Counter()
        for k, v in poly.items():
            p = add(p, moments[k], v)
        return p

    h = Counter({(): 1})
    for axis, sign in product(((0, 1), (1, 0)), (-1, 1)):
        h[(((0, 0), sign), (axis, sign))] = F(1, 4)
    residual = trace({8: 1, 6: -16, 4: 72, 2: -64, 0: 12})
    assert corrected(residual) == residual
    assert not corrected(trace(powers[2])) and not corrected(trace(powers[4]))
    assert add(h, corrected(trace(powers[6])), -F(16, 3)) == {}
    assert add(add(residual, h, -384), corrected(trace(powers[8])), -512) == {}
    print("Exact centered spatial traces: Q2=Q4=0, 16 Q6=3 h, 512 Q8=tr(R^2)/V-384 h.")


if __name__ == "__main__":
    checkerboard()
    reflection()
    moments()
    assert 352 < 10*36 and 9*90 < 1000
    assert 9*22**2 < 49*90
    assert 3204*22**2 < 450*72*7**2
    print("Finite-test scalar margins verified. No sign certificate for the all-period infimum.")
