"""Second proof checker for the Gram identity. Python standard library only.

No imports from the first checker. Reconstruct the monomial order from words
read backwards. Form the tested polynomial from open residual columns of
length <= 7, using horizontal magnetic bonds for the row-count gauge.
"""
from collections import Counter, defaultdict
from itertools import product
from math import isqrt
from pathlib import Path
import json

DIR = (1, -1, 1j, -1j)
CERT = Path(__file__).resolve().parents[1]/'verification'/'global-gram.json'


def merge(x, y, sign=1):
    a = dict(x)
    for p, n in y:
        a[p] = a.get(p, 0)+sign*n
    return frozenset((p, n) for p, n in a.items() if n)


def orbit(word):
    if not word:
        return ()
    # Rotate and reflect, then translate the lexicographically first face
    # to zero. Its coefficient is always chosen positive.
    def normalize(items):
        items.sort()
        x, y, t = items[0]
        return tuple((a-x, b-y, n if t > 0 else -n) for a, b, n in items)
    return max(normalize([(int(z.real), int(z.imag), n) for p, n in word
                          for z in (r*(p.conjugate() if flip else p),)])
               for flip in (False, True) for r in DIR)


def hop(p, step, vertical):
    if vertical:
        x, y = int(p.real), int(p.imag+min(step.imag, 0))
        return frozenset((i+1j*y, int(step.imag)*(1 if x > 0 else -1))
                         for i in range(min(x, 0), max(x, 0)))
    x, y = int(p.real+min(step.real, 0)), int(p.imag)
    return frozenset((x+1j*i, int(step.real)*(-1 if y > 0 else 1))
                     for i in range(min(y, 0), max(y, 0)))


def monomials(length=7):
    grouped = defaultdict(dict)
    for rev in product(DIR, repeat=length):
        end = sum(rev)
        if not 0 <= end.imag <= end.real < length:
            continue
        pos, k = 0, frozenset()
        for e in reversed(rev):
            k = merge(k, hop(pos, e, True))
            pos += e
        grouped[(end.real, end.imag)][k] = 1
    for key in sorted(grouped):
        first = {}
        reduced = []
        for k in grouped[key]:
            phase = 1j**sum(v for p, v in k)
            u, factor = first.setdefault(abs(phase.real), (k, phase))
            if u != k:
                reduced.append([(k, 1), (u, -int((phase/factor).real))])
        yield reduced


def check_psd(a, scale=10**16):
    # Directly verify scale*A = L L^t + D, with D strictly diagonally dominant.
    n = len(a)
    assert scale > 0
    r = [[val*scale for val in row] for row in a]
    for i in range(n):
        v = isqrt(r[i][i]-scale)
        col = [(r[j][i]+v//2)//v for j in range(i, n)]
        col[0] = v
        for j in range(i, n):
            for k in range(i, j+1):
                r[j][k] -= col[j-i]*col[k-i]
    for i in range(n):
        assert r[i][i] > sum(abs(r[max(i, j)][min(i, j)]) for j in range(n) if j != i)


def from_gram(data, length=7):
    ans = Counter()
    for basis, lower in zip(monomials(length), data['blocks'], strict=True):
        check_psd(lower, 10**28 if length==8 else 10**16)
        assert len(basis) == len(lower)
        for i, vals in enumerate(lower):
            assert len(vals) == i+1
            for j, g in enumerate(vals):
                for a, s in basis[i]:
                    for b, t in basis[j]:
                        ans[orbit(merge(a, b, -1))] += (1 if i == j else 2)*g*s*t
    return ans


def walk(col, stride=1):
    out = Counter()
    for (p, w), a in col.items():
        for e in DIR:
            k = w
            for i in range(stride):
                k = merge(k, hop(p+i*e, e, False))
            out[p+stride*e, k] += a
    return out


def combine(*pairs):
    ans = Counter()
    for mult, col in pairs:
        for key, value in col.items():
            ans[key] += mult*value
    return {k: v for k, v in ans.items() if v}


def inner(left, right):
    by_end = defaultdict(list)
    for (p, k), v in left.items():
        by_end[p].append((k, v))
    ans = Counter()
    for (p, k), v in right.items():
        for l, w in by_end[p]:
            ans[orbit(merge(k, l, -1))] += v*w
    return ans


def from_columns():
    e = {(0, frozenset()): 1}
    h2 = walk(walk(e))
    r = combine((1, walk(walk(h2))), (-8, h2), (4, e), (-1, walk(e, 4)))
    y = combine((1, walk(walk(r))), (-8, r))  # 8 U R
    hy = walk(y)
    outer = {k: v for k, v in r.items() if abs(k[0].real)+abs(k[0].imag) == 4}
    mm, yy = inner(r, r), inner(y, y)
    one = lambda *pts: {orbit(Counter(pts).items()): 1}
    h = combine((1, one()), (1, one(0, 1)))
    g2 = combine((1, one()), (1, one(0, 0)))
    t = combine((3, one(0)), (1, one(0, 1, 2)))
    assert sum(mm.values()) == 848 and sum(inner(r, walk(r, 4)).values()) == 1056
    # In units 1/51200. The cubic moment uses H*H - 8I on the y columns.
    return combine((51200*(18300+3840-500), h), (-51200*1920, t), (-25600*500, g2),
                   (-3255*512, mm), (-7802*64, inner(r, y)), (11676*8, yy),
                   (-5543, inner(hy, hy)), (5543*8, yy),
                   (4044*128, inner(r, walk(r, 4))), (-3810*128, mm),
                   (-3810*64, inner(outer, outer)))


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    data = json.loads(CERT.read_text())
    gram = from_gram(data)
    print('Verified nine integer factorizations with positive diagonally dominant remainders.')
    columns = from_columns()
    assert len(gram) == 468
    assert not combine((51200, gram), (-data['denominator'], columns))
    print('Opposite axial gauge: 468 orbit coefficients agree by open-column multiplication.')
    print('Total of unscaled Gram coefficients at zero flux:', sum(gram.values()))
    print('Independent exact audit passed.')


if __name__ == '__main__':
    main()
