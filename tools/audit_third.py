"""Independent reconstruction of both one-third Gram identities, using only integers."""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from fractions import Fraction as Q
import json
import sys

from math import isqrt
from audit_global_sos import DIR, merge, orbit, hop, walk, inner, combine


def check_psd(a):
    # Directly verify scale*A = L L^t + D, with D strictly diagonally dominant.
    n = len(a)
    scale = 10**32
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


def reduced(labels):
    phases = {}
    for k, area in enumerate(labels):
        j = area % 3
        if j in phases:
            yield [(k, 1), (phases[j], -1)]
        elif len(phases) == 2:
            yield [(k, 1)] + [(v, 1) for v in phases.values()]
        else:
            phases[j] = k


def expand(lower, labels):
    check_psd(lower)
    basis = list(reduced(labels))
    assert len(basis) == len(lower)
    for i, row in enumerate(lower):
        assert len(row) == i+1
        for j, value in enumerate(row):
            for u, x in basis[i]:
                for v, y in basis[j]:
                    yield u, v, (1+(i != j))*value*x*y


def edge(data):
    # Unsymmetrized two strips and their actual weights. The seventh
    # coordinate is the independent holonomy closing the marked step.
    base = [(0,)*7]
    for sign, off in ((1, 0), (-1, 3)):
        for a in range(off, off+3):
            for b in range(a, off+3):
                base.append(tuple(sign*int(a <= i <= b) for i in range(7)))
    words = base + [r[:6]+(1,) for r in base]
    val = Counter()
    for u,v,c in expand(data['blocks'][0], [sum(r[:6]) for r in words]):
        x = tuple(p-q for p,q in zip(words[u],words[v]))
        for sw,rev,neg in product([0,1], repeat=3):
            l, r, z = x[:3],x[3:6],x[6]
            if sw:
                l, r, z = r, l, -z
            if rev:
                l, r = l[::-1], r[::-1]
            val[tuple((-1)**neg*a for a in l+r+(z,))] += c
    expected = Counter()
    def cosine(k, coeff):
        for sign in (1,-1):
            expected[tuple(sign*a for a in k)] += 4*data['denominator']*coeff
    unit = [(0,)*j+(1,)+(0,)*(6-j) for j in range(7)]
    def pair(a,b,c):
        cosine(base[0], Q(3,2)*c)
        cosine(unit[a], c)
        cosine(unit[b], c)
        cosine(tuple(p+q for p,q in zip(unit[a],unit[b])), c)
    for a,b in [(0,1),(1,2),(3,4),(4,5)]:
        pair(a,b,Q(1,16))
    pair(1,4,Q(7,4))
    pair(0,3,Q(1,8))
    pair(2,5,Q(1,8))
    cosine(base[0], Q(9,4)+Q(3,5))
    cosine(unit[-1], -Q(3,5))
    for k in (base[3],base[9]):
        cosine(k,-Q(9,8))
    for k in [base[0]]*3+base[1:]:
        cosine(k,1)
        cosine(k[:6]+(1,),-1)
    assert not combine((1,expected),(-1,val))
    print('Edge: all oriented frequencies match after explicit averaging over 8 actions.')


def groups():
    z = defaultdict(dict)
    for rev in product(DIR, repeat=6):
        end = sum(rev)
        if not 0 <= end.imag <= end.real < 6:
            continue
        p, mask = 0, frozenset()
        for d in reversed(rev):
            mask = merge(mask,hop(p,d,True))
            p += d
        z[end.real,end.imag][mask] = 1
    for k in sorted(z):
        yield list(z[k])


def short(data):
    gram = Counter()
    for words, lower in zip(groups(),data['blocks'],strict=True):
        labs = [sum(v for _,v in w) for w in words]
        for i,j,c in expand(lower,labs):
            gram[orbit(merge(words[i],words[j],-1))] += c
    def residual(col):
        return combine((1,walk(walk(walk(col)))),(-6,walk(col)),(-1,walk(col,3)))
    start = {(0,frozenset()):1}
    r = residual(start)
    # Paths multiply on the right. Pair R H^i with T R so that the
    # trace is H^i R T R. Neither operator is commuted through R.
    rt = residual(walk(start,3))
    y = [r]
    for k in range(3):
        y.append(walk(y[-1]))
    mom = [inner(c,c) for c in y]+[inner(y[1],rt),inner(y[3],rt),inner(rt,rt)]
    def one(*pts):
        return {orbit(Counter(pts).items()):1}
    h2 = combine((3,one()), (4,one(0)), (2,one(0,1)))
    assert mom[0] == combine((12,h2))
    dt = combine((1,one()),(-1,one(0,1,2)))
    dz = combine((1,one()),(-1,one(*(i+j*1j for i,j in product(range(3),repeat=2)))))
    costs = [-2474*4096, 6980*256, -7254*16, 2681, -1439*256, 611*16, 165*256]
    target = combine((-15201*2048,h2),(5606*4096,dt),(-950*4096,dz),
                     *((-c,m) for c,m in zip(costs,mom,strict=True)))
    assert len(gram)==110 and not combine((4096,gram),(-data['denominator'],target))
    print('Short: 110 orbits reconstructed by open columns in the opposite axial gauge.')


def marked():
    # Horizontal displacement +3. Verify every individual monomial of H^5.
    counts = Counter()
    for w in product(DIR,repeat=5):
        if sum(w)!=3:continue
        p,m = 0,frozenset()
        for d in w:
            m = merge(m,hop(p,d,False))
            p += d
        counts[m]+=1
    expected = Counter({frozenset():13})
    for y in (0,-1):
        for i in range(3):
            for j in range(i,3):
                expected[frozenset((x+1j*y,2*y+1) for x in range(i,j+1))]+=1
    # The sign of winding depends on which side is called positive.
    assert counts == expected or counts == Counter({frozenset((x,-n) for x,n in w):v
                                                     for w,v in expected.items()})
    print('H^5 at (3,0): 13 straight terms plus 12 individual side intervals.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    src = Path(__file__).resolve().parents[1]/'verification'/'third-gram.json'
    data = json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else src).read_text())
    marked()
    assert len(data['edge']['blocks']) == 1
    edge(data['edge'])
    short(data['short'])
    print('All 10 integer matrices pass the triangular-factor positivity test.')
