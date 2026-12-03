"""Exact certificate of the all-period supporting inequality. Standard library only.

Run without -O. The Gram data are integers. No optimizer, eigensolver or external
numerical library is used by this checker.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import json
from math import comb
from pathlib import Path
import sys

from verify_ten_step import paths, plus, power, reduce_paths, residual_square, row, canonical
from verify_residual_cone import area_moments, coefficients, ORDER, returns, upper, SCALE, SLOPES
from verify_coarse_trace import mean
from verify_short_polynomial import verify as verify_scalar

ROOT = Path(__file__).resolve().parents[1]
CERT = ROOT / 'verification' / 'global-gram.json'
WEIGHTS = ((3255, 7802, -11676, 5543), (-4044,), (3810,))
BASE = 51200
GAIN = 18300
ETA = 500


def cubic():
    assert ORDER == 40
    areas = {n: area_moments(n) for n in (4, 6, 8, 10)}
    ratio = F(4, 11)
    assert ratio*F(43, 42)**4 < F(1, 2)
    tail = 40000*42**4*ratio**42
    scalar_tail = 1000*ratio**41
    for i, a in enumerate(SLOPES):
        s, c, b = coefficients(a)
        bstar = sum((b[n].scaled(returns(n+1)//4) for n in range(1, ORDER, 2)),
                    b[0].scaled(0))
        alpha = mean(c).scaled(8)+mean(b).scaled(48)-bstar.scaled(16)
        if i == 0:
            assert F(alpha.hi, SCALE)+scalar_tail < -F(1, 10**8)
        else:
            assert F(alpha.lo, SCALE)-scalar_tail > F(1, 10**8)
        assert F(bstar.lo, SCALE)-scalar_tail >= F(120, 10**6)
        diag = F(b[0].hi+4*b[2].hi, SCALE)
        strip = mixed = F()
        for n in range(4, ORDER+1, 2):
            count = returns(n)
            u, v = areas.get(n, (count*(n*n//16), count*(n*n//16)**2))
            diag += count*upper(b[n])
            strip += 16*v*upper(s[n])
            mixed += u*(4*(8*upper(c[n])+48*upper(b[n]))+104*upper(b[n-1]))
        # Tail bounds for each displayed quantity are separately enlarged.
        low = -24*diag-56*F(bstar.hi, SCALE)-tail-56*scalar_tail
        assert 10**6*low > 18900
        assert 10**6*(strip+tail) < 57 and 10**6*(mixed+tail) < 1266
        print('Slope endpoint', a, 'alpha sign', '-' if i == 0 else '+',
              'edge >= 120, gain >= 18900, strip <= 57, mixed <= 1266')
    assert 4*(18900-GAIN)*(960-57) > 1266**2


@lru_cache(None)
def moment(n, offset=0):
    # K^n or K^n followed by one straight return in the axial gauge.
    return reduce_paths(power(n, offset))


def residual(n):
    # tau K^n R^2, using the trace only. T^2 contributes its four returns.
    assert 0 <= n <= 3
    return plus((1, moment(n+4)), (-24, moment(n+2)), (148, moment(n)),
                (-8, moment(n+2, 4)), (96, moment(n, 4)))


def target():
    h = row((1, ''), (1, '00 01'))
    twice_g = row((1, ''), (1, '00 00'))
    triple = row((3, '00'), (1, '00 01 02'))
    outer = plus((4, residual_square(2, 2)), (8, residual_square(3, 1)))
    q = plus((4, moment(4, 4)), (-96, moment(2, 4)), (-8, moment(2)), (96, {(): 1}))
    terms = [((GAIN+3840-ETA)*BASE, h), (-ETA*BASE//2, twice_g), (-1920*BASE, triple)]
    for i, weight in enumerate(WEIGHTS[0]):
        for k in range(i+1):
            terms.append((-weight*(512//8**i)*comb(i, k)*(-4)**(i-k), residual(k)))
    terms.extend([(-128*WEIGHTS[1][0], q), (-128*WEIGHTS[2][0], residual(0)),
                  (-64*WEIGHTS[2][0], outer)])
    assert [sum(residual(i).values()) for i in range(4)] == [848, 8064, 83552, 874752]
    assert sum(q.values()) == 1056 and sum(outer.values()) == 272
    return plus(*terms)


def blocks():
    # Deterministic recursion order in verify_ten_step.paths, with repeated
    # winding masks removed. The (7,0) endpoint would give only a singleton.
    for i in range(7):
        for j in range(i+1):
            if i+j <= 7 and (7-i-j) % 2 == 0:
                yield list(paths(7, i, j))


def difference(a, b):
    mask = plus((1, dict(a)), (-1, dict(b)))
    return canonical(tuple(mask.items()))


def reduced(block):
    # Replace a character by itself minus the signed representative at +i.
    first = {}
    for i, mask in enumerate(block):
        k = sum(w for p, w in mask)
        p, l = first.setdefault(k % 2, (i, k))
        if p != i:
            yield i, p, 1 if (k-l) % 4 == 0 else -1


def letters(block):
    return [[difference(a, b) for b in block] for a in block]


def matrix(rows):
    size = len(rows)
    assert all(len(r) == i+1 and all(type(a) is int for a in r) for i, r in enumerate(rows))
    return [[rows[max(i, j)][min(i, j)] for j in range(size)] for i in range(size)]


def positive(g):
    # Lower Schur complements by integer rounding and a diagonal safety charge.
    # At each step the error before the charge is symmetric with entries < 1.
    a = g
    minimum = None
    while a:
        pivot = a[0][0]
        assert pivot > 0
        minimum = pivot if minimum is None else min(minimum, pivot)
        r = a[0][1:]
        n = len(r)
        a = [[line[j+1]-(r[i]*r[j]//pivot)-(n if i == j else 0)
              for j in range(n)] for i, line in enumerate(a[1:])]
    return minimum


def replay(data):
    den = data['denominator']
    assert type(den) is int and den > 0 and den % BASE == 0
    observed = Counter()
    shapes = []
    bs = list(blocks())
    assert len(bs) == len(data['blocks']) == 9
    for block, lower in zip(bs, data['blocks']):
        rr = list(reduced(block))
        assert len(rr) == len(lower) == len(block)-2
        gram = matrix(lower)
        piv = positive(gram)
        table = letters(block)
        for a, (i, p, u) in enumerate(rr):
            for b, (j, q, v) in enumerate(rr):
                val = gram[a][b]
                observed[table[i][j]] += val
                observed[table[i][q]] -= v*val
                observed[table[p][j]] -= u*val
                observed[table[p][q]] += u*v*val
        shapes.append(len(rr))
        print('Positive Gram block', len(rr), 'minimum integer pivot', piv)
    assert shapes == [118, 103, 79, 63, 55, 33, 29, 19, 5]
    expected = target()
    assert len(observed) == 468
    assert not plus((BASE, observed), (-den, expected))
    print('All 468 Laurent orbit coefficients matched exactly. Denominator', den)
    print('All-period margin:', ETA, 'millionths times (G+h).')


def finite():
    # All even L >= 512. Verify the first four sizes and the four-step ratios.
    for L in range(512, 516):
        xi = 100000*F(4, 11)**((L-6+3)//4)
        # b_L = 2 L sqrt(2000 xi) bounds the face angles. Require 4 L b_L
        # <= 10^-8 / L^2. This also gives L^2 b_L < 1.
        assert 64*2000*L**8*xi < F(1, 10**16)
        assert 10**12*L**4*F(1, 2)**((L-2+3)//4) < F(1, 1000)
    assert F(516, 512)**8*F(4, 11) < 1 and F(516, 512)**4 < 2
    assert 22*128*F(11, 12)**128 < 1 and F(129, 128)*F(11, 12) < 1
    assert 46*128 < 2**128
    assert 3*128*F(11, 100)**257 < F(1, 10)
    assert 4*9*10*1500 == 540000
    print('Finite-size and current budgets checked from L=512.')


def main():
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled.')
    verify_scalar(WEIGHTS)
    cubic()
    replay(json.loads((Path(sys.argv[1]) if len(sys.argv) > 1 else CERT).read_text(encoding='utf8')))
    finite()


if __name__ == '__main__':
    main()
