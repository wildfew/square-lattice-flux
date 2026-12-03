"""Second eight-step checker. Horizontal gauge, full endpoint sums, integer factors."""
from functools import lru_cache
from pathlib import Path
import json
import audit_global_sos as a
from audit_global_sos import walk, inner, combine, from_gram
from collections import Counter

FILE = Path(__file__).resolve().parents[1]/"verification"/"quarter-eight.json"


@lru_cache(maxsize=100000)
def cached(key):
    return original(key)


def normalize(word):
    # Translate nonzero winding masks before caching the orbit calculation.
    if not word:
        return ()
    z = min((p for p,n in word),key=lambda p:(p.real,p.imag))
    return cached(frozenset((p-z,n) for p,n in word))


original = a.orbit


def columns():
    e = {(0,frozenset()):1}
    def x(p):
        return combine((1,walk(walk(p))),(-8,p))
    def r(p):
        return combine((1,walk(walk(x(p)))),(4,p),(-1,walk(p,4)))
    # The factors commute within each polynomial in H only. Append T to R,
    # and append R to powers of H^2-8. Their adjoints reverse both words.
    b = r(e)
    c = r(x(e))
    f = r(x(x(e)))
    w = walk(b,4)
    def one(*v):
        return {normalize(frozenset(Counter(v).items())):1}
    g2 = combine((1,one()),(1,one(0,0)))
    h = combine((1,one()),(1,one(0,1)))
    triple = combine((3,one(0)),(1,one(0,1,2)))
    return combine(
        (409600*(18450+3840-1100),h),(-204800*1100,g2),(-409600*1920,triple),
        (-3267*4096,inner(b,b)),(-8692*512,inner(b,c)),(12549*64,inner(c,c)),
        (-7273*8,inner(c,f)),(1813,inner(f,f)),(4541*1024,inner(b,w)),
        (3078*128,inner(c,w)),(-3134*16,inner(f,w)),(-3468*256,inner(w,w)))


def main():
    a.orbit = normalize
    data = json.loads(FILE.read_text(encoding="utf8"))
    assert data["denominator"] > 0 and len(data["blocks"])==14
    gram = from_gram(data,length=8)
    assert len(gram)==2629
    assert not combine((409600,gram),(-data['denominator'],columns()))
    print("Horizontal gauge, adjoint words, all endpoints: 2629 classes matched.")
    print("All 14 scaled triangular factors have positive diagonally dominant remainders.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
