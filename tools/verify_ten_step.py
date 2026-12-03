"""Integer walk identities and rational spectral certificates for the ten-step bound."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb

from verify_signed_grand import canonical
from verify_short_polynomial import verify

DIR = ((1, 0), (-1, 0), (0, 1), (0, -1))


def plus(*pairs):
    out = Counter()
    for factor, row in pairs:
        for key, val in row.items():
            out[key] += factor*val
    return Counter({k: v for k, v in out.items() if v})


def winding(mask, x, y, dy):
    if not dy or not x:
        return mask
    counts = dict(mask)
    for i in range(min(0, x), max(0, x)):
        key = (i, min(y, y+dy))
        counts[key] = counts.get(key, 0)+(dy if x > 0 else -dy)
    return tuple(sorted((k, v) for k, v in counts.items() if v))


@lru_cache(None)
def paths(n, x, y):
    # Ordinary paths from the origin to (x,y), in axial gauge.
    if abs(x)+abs(y) > n:
        return Counter()
    if n == 0:
        return Counter({(): 1})
    out = Counter()
    for dx, dy in DIR:
        for k, v in paths(n-1, x-dx, y-dy).items():
            out[winding(k, x-dx, y-dy, dy)] += v
    return out


def power(n, x=0, y=0):
    return plus(*[(comb(n, j)*(-4)**(n-j), paths(2*j, x, y)) for j in range(n+1)])


def reduce_paths(p):
    out = Counter()
    for k, v in p.items():
        out[canonical(k)] += v
    return out


def residual_square(x, y):
    row = power(2, x, y)
    if (x, y) == (0, 0):
        row[()] -= 12
    out = Counter()
    for a, i in row.items():
        for b, j in row.items():
            q = plus((1, dict(a)), (-1, dict(b)))
            out[canonical(tuple(q.items()))] += i*j
    return out


# A string such as '00 01 -10' represents cos(phi00+phi01-phi10).
def row(*terms):
    out = Counter()
    for weight, spec in terms:
        mask = Counter()
        for word in spec.split():
            mask[tuple(map(int, word[-2:]))] += -1 if word.startswith('-') else 1
        out[canonical(tuple((k, v) for k, v in mask.items() if v))] += weight
    return out


def walks():
    o = residual_square(0, 0)
    a = plus((4, residual_square(2, 0)))
    b = plus((4, residual_square(1, 1)), (8, residual_square(3, 1)))
    x = plus((4, residual_square(2, 2)))
    h = row((1, ''), (1, '00 01'))
    g2 = row((1, ''), (1, '00 00'))
    def p(j):
        return row((1, '00 '+j), (1, '00 -'+j))
    p1, p2 = p('01'), p('11')
    diag = row((1, ''), (-1, '00 -11'))
    square = row((1, ''), (-1, '00 01 10 11'))
    line = row((3, '00'), (1, '00 01 02'))
    bent = row((3, '00'), (1, '00 01 10'))
    assert o == plus((8, g2), (16, p1), (8, p2))
    assert a == plus((32, h), (16, p1), (16, p2), (16, diag), (32, bent), (-8, square))
    assert b == plus((96, h), (-16, diag), (32, line), (16, bent))
    assert x == plus((32, h), (16, bent), (8, p2), (-8, square))
    assert [sum(u.values()) for u in (o, a, b, x)] == [64, 256, 384, 144]
    print('Four residual supports at zero flux:', [sum(u.values()) for u in (o, a, b, x)])
    weighted = plus((55, o), (65, a), (70, b), (77, x))
    assert weighted == plus((11264, h), (440, g2), (1920, p1), (2096, p2),
                            (-80, diag), (2240, line), (4432, bent), (-1136, square))
    # K*T^j has zero averaged diagonal. The straight axial path has unit gauge.
    j = reduce_paths(plus((1, power(5)), (-24, power(3)), (-8, power(3, 4))))
    even = plus((1096, h), (320, p1), (320, p2), (80, p('02')), (80, p('12')),
                (80, g2), (-160, square), (1, row(
                    (-160, ''), (160, '00 01 02 10'), (-80, ''), (80, '00 01 11 12'),
                    (-24, ''), (24, '00 01 02 03'), (-80, ''), (80, '00 01 02 11'),
                    (40, ''), (40, '00 01 02 10 11 12'))))
    # w_ab = 1+z_a z_b. The five-face remainder is Re z_00 w_02,01 w_10,11.
    pent = row((1, '00'), (1, '00 01 02'), (1, '00 10 11'), (1, '00 01 02 10 11'))
    def mixed(r):
        return row((2, '00'), (1, '00 01 '+r), (1, '00 01 -'+r))
    repeat = row((3, '00'), (1, '00 00 01'))
    odd = plus((320, bent), (48, line), (80, repeat), (160, mixed('12')),
               (160, mixed('10')), (80, mixed('02')), (160, pent))
    assert j == plus((1, even), (1, odd))
    assert sum(even.values()) == sum(odd.values()) == 4032
    print('Ten-step winding classes:', len(j), 'even and odd zero-flux values:',
          sum(even.values()), sum(odd.values()))
    assert len(j) == 25 and sum(j.values()) == 8064
    print('Exact Laurent identities matched for all four supports and J.')


def spectra():
    tests = [
        (0, ((4875,), (-3400,), (1800,), (-600,), (1050,)), (55, 65, 70, 77)),
        (17, ((3250, 13600), (-2940,), (5170,)), (-1,)*4),
        (30, ((4300, 24000), (-2630,), (5560,)), (-43,)*4),
        (43, ((6720, 34400), (-240,), (7300,)), (-76,)*4),
    ]
    for slope, weights, caps in tests:
        print('Slope', slope)
        verify(weights)
        assert (weights[0][1] if slope else 0) == 800*slope
        coeffs = [F(r[0], 100) for r in weights]
        coeffs[0] -= 4*slope
        def entry(x, y):
            def count(n, k):
                return comb(n, (n-k)//2) if n >= abs(k) and (n-k) % 2 == 0 else 0
            return sum(abs(c)*count(n, x+y)*count(n, x-y)/4**n if n else c*(x == y == 0)
                       for n, c in enumerate(coeffs))
        u, v, w = entry(0, 0), entry(1, 0), entry(1, 1)
        print('Return, axial, diagonal:', u, v, w, 'caps:', caps)
        assert u <= caps[0] and u+v <= caps[1] and u+2*v+w <= caps[3]
        assert caps[2]-u >= w and (caps[2]-u)*(caps[2]-u-w) >= 2*v*v


def margins():
    assert 16150-77*209 >= 1+F(209+160, 16)
    assert 16150-43*4032+76*2071 >= 1+F(2071+160, 16)
    assert 209 >= 1+F(209+160, 16)
    assert 17824*F(14143, 10000)+8864 < 34073
    assert 14143**2 > 2*10000**2 and 728**2 < 53*100**2
    assert 11264+F(8912, 53)+F(34073*100, 728) < 16148
    assert 24608+F(8912, 2)-16150 == 8610*F(3, 2)-1
    print('Margins checked: 209 h, 2071 h, 53 G, gamma >= -8610/10^6.')


if __name__ == '__main__':
    walks()
    spectra()
    margins()
