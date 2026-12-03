"""Eight-step proof of the stronger quarter-filling lower bound."""
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path
from verify_ten_step import paths, plus, row, winding, DIR, canonical
from verify_global_sos import matrix, positive, reduced
from verify_short_polynomial import verify as scalar

BASE = 409600
ETA = 1100
GAIN = 18450
W = ((3267,8692,-12549,7273,-1813),(-4541,-3078,3134),(3468,))
CERT = Path(__file__).resolve().parents[1]/'verification'/'quarter-eight.json'


def blocks():
    for i in range(8):
        for j in range(i+1):
            if i+j <= 8 and (i+j)%2 == 0:
                yield list(paths(8,i,j))


@lru_cache(maxsize=60000)
def classify(mask):
    return canonical(mask)


def difference(a,b):
    t = dict(a)
    for p,v in b:
        t[p] = t.get(p,0)-v
    return classify(tuple(sorted((p,v) for p,v in t.items() if v)))


def walk(a,n=1):
    result = Counter()
    for (x,y,mask),v in a.items():
        for dx,dy in DIR:
            m = mask
            for k in range(n):
                m = winding(m,x+k*dx,y+k*dy,dy)
            result[x+n*dx,y+n*dy,m] += v
    return result


def residual(a):
    b = walk(walk(a))
    return plus((1,walk(walk(b))),(-8,b),(4,a),(-1,walk(a,4)))


def shift(a):
    return plus((1,walk(walk(a))),(-8,a))


def inner(a,b):
    # Use one endpoint per square orbit and restore its multiplicity.
    grouped = {}
    for (x,y,k),v in a.items():
        if 0<=y<=x:
            grouped.setdefault((x,y),[]).append((k,v))
    out = Counter()
    for (x,y,k),v in b.items():
        if not 0<=y<=x:
            continue
        size = 1 if x==0 else 4 if y==0 or y==x else 8
        for l,w in grouped.get((x,y),()):
            out[difference(k,l)] += size*v*w
    return out


def terms():
    e = {(0,0,()):1}
    r = residual(e)
    a = shift(r)
    b = shift(a)
    t = residual(walk(e,4))
    rows = ([(r,r),(r,a),(a,a),(a,b),(b,b)],[(r,t),(a,t),(b,t)],[(t,t)])
    return [[inner(x,y) for x,y in pairs] for pairs in rows]


def target():
    h = row((1,''),(1,'00 01'))
    g2 = row((1,''),(1,'00 00'))
    triple = row((3,'00'),(1,'00 01 02'))
    pieces = [((GAIN+3840-ETA)*BASE,h),(-ETA*BASE//2,g2),(-1920*BASE,triple)]
    for j,series in enumerate(terms()):
        for i,k in enumerate(series):
            a = 100*8**i*4**j
            assert BASE%a == 0
            pieces.append((-W[j][i]*(BASE//a),k))
    return plus(*pieces)


def replay(data):
    den = data['denominator']
    assert type(den) is int and den>0 and den%BASE==0
    out = Counter()
    sizes = []
    for z,lower in zip(blocks(),data['blocks'],strict=True):
        rr = list(reduced(z))
        assert len(rr)==len(lower)==len(z)-2
        a = matrix(lower)
        pivot = positive(a)
        sizes.append(len(a))
        print("Positive block",len(a),"smallest rounded pivot",pivot)
        table = [[difference(x,y) for y in z] for x in z]
        for i,(x,u,s) in enumerate(rr):
            for j,(y,v,t) in enumerate(rr[:i+1]):
                c = a[i][j]*(1 if i==j else 2)
                out[table[x][y]] += c
                out[table[x][v]] -= t*c
                out[table[u][y]] -= s*c
                out[table[u][v]] += s*t*c
    assert len(sizes)==14
    assert not plus((BASE,out),(-den,target()))
    print("All",len(out),"Laurent classes agree exactly. Denominator",den)
    print("All-period margin",ETA,"millionths.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    scalar(W)
    assert 4*(18900-GAIN)*(960-57)>1266**2
    replay(json.loads(CERT.read_text(encoding='utf8')))
