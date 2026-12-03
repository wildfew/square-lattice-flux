"""Exact Bernstein check for the degree (4,2) residual majorant. Standard library only."""
from fractions import Fraction as F
from math import comb, lcm
from verify_signed_grand import SLOPES

# P(u,v) = sum_ji WEIGHTS[j][i] u^i v^j / 100.
WEIGHTS = ((3241, 10703, -19675, 8647, 3900),
           (-4800, 3629, 3949, -13529, 5382),
           (3210, 1883, -7198, 1216, 2624))


class Poly(dict):
    def __add__(self, other):
        out = Poly(self)
        for key, value in convert(other).items():
            out[key] = out.get(key, 0)+value
        return Poly({k: v for k, v in out.items() if v})

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self+(-convert(other))

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        out = Poly()
        for (i, j), a in self.items():
            for (k, l), b in convert(other).items():
                key = (i+k, j+l)
                out[key] = out.get(key, 0)+a*b
        return out

    __rmul__ = __mul__

    def __pow__(self, exponent):
        assert isinstance(exponent, int) and exponent >= 0
        out = convert(1)
        for _ in range(exponent):
            out = out*self
        return out


def convert(x):
    return x if isinstance(x, Poly) else Poly({(0, 0): x})


def bernstein(poly):
    nx = max(i for i, j in poly)
    ny = max(j for i, j in poly)
    a = [[F(poly.get((i, j), 0), comb(nx, i)*comb(ny, j))
          for j in range(ny+1)] for i in range(nx+1)]
    factor = lcm(*(x.denominator for r in a for x in r))
    b = [[int(x*factor) for x in row] for row in a]
    x = [[sum(comb(i, k)*b[k][j] for k in range(i+1))
          for j in range(ny+1)] for i in range(nx+1)]
    return [[sum(comb(j, k)*row[k] for k in range(j+1)) for j in range(ny+1)]
            for row in x]


def split(row):
    # Common denominator 2^degree after de Casteljau subdivision.
    a, b = [], []
    while row:
        a.append(row[0] << (len(row)-1))
        b.append(row[-1] << (len(row)-1))
        row = [x+y for x, y in zip(row, row[1:])]
    return a, b[::-1]


def certify(box, depth=0):
    if all(min(row) > 0 for row in box):
        return 1, depth
    assert depth < 40 and min(box[i][j] for i in (0, -1) for j in (0, -1)) > 0, depth
    children = zip(*(split(row) for row in box))
    stats = [certify(list(zip(*child)), depth+1) for child in children]
    return sum(n for n, _ in stats), max(d for _, d in stats)


def branch(a, occupied, weights=WEIGHTS):
    x, z = Poly({(1, 0): 1}), Poly({(0, 1): 1})
    s = F("2.613")+F(".2155")*x
    y = F("1.7")+F("2.3")*z if occupied else F("1.8")*z
    t = s**2-4
    q = y**2-4
    u, v = (q-4)*F(1, 8), (t**2-12)*F(1, 4)
    p = sum(F(n, 10**8)*u**i*v**j for j, row in enumerate(weights)
            for i, n in enumerate(row))
    signed = t if occupied else -t
    bound = t**2+(t-2*s*(s-a))*(q+2*signed)+16*s*t**3*p*(q+signed)**2
    if occupied:
        bound = (y+s)**2*bound+4*t**3
    return bernstein(bound)


def verify(weights=WEIGHTS):
    assert 0 < F("2.613")**2-4 and (F("2.613")**2-4)**2 < 8
    assert F("2.8285")**2 > 8 and F("1.7") < min(SLOPES) < max(SLOPES) < F("1.8")
    for a in SLOPES:
        for occupied in (False, True):
            box = branch(a, occupied, weights)
            leaves, depth = certify(box)
            print("a", a, "active branch", occupied, "degrees", len(box)-1, len(box[0])-1,
                  "positive boxes", leaves, "depth", depth)
    print("Verified both branches throughout the full spectral and chemical-potential intervals.")


if __name__ == "__main__":
    verify()
