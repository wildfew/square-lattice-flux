"""Gauge-free integer audit of both one-third Gram identities. Standard library only."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path
import json

DEFAULT = Path(__file__).resolve().parents[1]/'verification'/'third-gram.json'


def positive(a):
    # Bareiss elimination. The diagonal pivots are the actual leading minors.
    d = 1
    b = [row[:] for row in a]
    for k,row in enumerate(b):
        pivot = row[k]
        assert pivot > 0, 'nonpositive leading principal minor'
        for i in range(k+1,len(b)):
            for j in range(k+1,i+1):
                q,r = divmod(pivot*b[i][j]-b[i][k]*b[j][k], d)
                assert not r
                b[i][j] = q
        d = pivot
    return len(str(d))


def expand(lower, labels):
    assert len(lower)==len(labels)-2
    for i,row in enumerate(lower):
        assert len(row)==i+1 and all(type(t) is int for t in row)
    positive(lower)
    ids = list(dict.fromkeys(z%3 for z in labels))
    assert len(ids) in (2,3)
    a,b = [next(i for i,z in enumerate(labels) if z%3==t) for t in ids[:2]]
    rows = []
    for i,z in enumerate(labels):
        if i in (a,b):
            continue
        row = {i:1}
        if z%3==ids[0]:
            row[a] = -1
        elif z%3==ids[1]:
            row[b] = -1
        else:
            row.update({a:1,b:1})
        # At a primitive cube root both real constraints reduce to equal sums.
        assert len({sum(c for j,c in row.items() if labels[j]%3==l) for l in range(3)})==1
        rows.append(row)
    for i,p in enumerate(rows):
        for j,q in enumerate(rows):
            t = lower[max(i,j)][min(i,j)]
            for u,cu in p.items():
                for v,cv in q.items():
                    yield u,v,t*cu*cv


def clean(d):
    return {k:v for k,v in d.items() if v}


def do_strip(data):
    den = data['denominator']
    assert type(den) is int and den>0 and len(data['blocks'])==1
    # Base 17 encodes the six face exponents and Z. No exponent exceeds 2.
    e = [17**i for i in range(7)]
    chars = [0]
    for off,sign in ((0,1),(3,-1)):
        for i in range(3):
            for j in range(i+1,4):
                chars.append(sign*sum(e[off+i:off+j]))
    def digits(n):
        out=[]
        for i in range(7):
            val=(n+8)%17-8
            out.append(val)
            n=(n-val)//17
        assert not n
        return out
    words=chars+[z+e[6] for z in chars]
    obs=Counter()
    for i,j,val in expand(data['blocks'][0],[sum(digits(x)[:6]) for x in words]):
        v=digits(words[i]-words[j])
        for rev in (False,True):
            for sw in (False,True):
                arr = [v[3*int(sw)+n] for n in range(3)]+[v[3*int(not sw)+n] for n in range(3)]
                if rev:
                    arr = arr[2::-1]+arr[5:2:-1]
                phi = sum(a*b for a,b in zip(arr,e))+(-1 if sw else 1)*e[6]*v[6]
                # The full matrix expansion already includes complex conjugates.
                obs[phi]+=val
    target=Counter()
    # Scale the pointwise strip difference by 160. Use |1+z+bar(w)|^2/2 directly.
    def real(x,c):
        target[x]+=c//2
        target[-x]+=c//2
        assert c%2==0
    for i,j,w in ((0,1,10),(1,2,10),(3,4,10),(4,5,10),(1,4,280),(0,3,20),(2,5,20)):
        for u,v in product([0,e[i],-e[j]],repeat=2):
            target[u-v]+=w//2
    for x in (sum(e[:3]),sum(e[3:6])):
        real(0,180)
        real(x,-180)
    real(0,96)
    real(e[6],-96)
    for x in [0,0]+chars:
        real(x,160)
        real(x+e[6],-160)
    assert clean({k:160*obs[k]-4*den*target[k] for k in obs.keys()|target.keys()})=={}
    print('Strip: oriented coefficients',len(clean(target)),'including the constant.')


# Store a path as signed multiplicities of positive EDGE traversals.
# Base 32 with balanced digits is injective through 12 steps. No gauge choice.
dirs=(1,-1,1j,-1j)
edges=[(x+1j*y,d) for x in range(-6,7) for y in range(-6,7)
       if abs(x)+abs(y)<=6 for d in (1,1j)]
powers={key:1<<(5*i) for i,key in enumerate(edges)}


def step(p,d):
    return powers[p,d] if d in (1,1j) else -powers[p+d,-d]


@lru_cache(None)
def paths(word):
    if not word:
        return {0:{0:1}}
    out=defaultdict(Counter)
    l = word[-1]
    for d in dirs:
        for p,keys in paths(word[:-1]).items():
            q=p+l*d
            if abs(q.real)+abs(q.imag)>6:
                continue
            drift=sum(step(p+k*d,d) for k in range(l))
            for z,c in keys.items():
                out[q][z+drift]+=c
    return out


@lru_cache(None)
def unpack(z):
    vals=[]
    while z:
        i=((z & -z).bit_length()-1)//5
        digit=((z>>(5*i))+16)%32-16
        vals.append((*edges[i],digit))
        z-=digit<<(5*i)
    return tuple(vals)


def key(chain):
    # No rotation or sign quotient. Only translate to the support's lower corner.
    if not chain:
        return ()
    x0=min(p.real for p,d,c in chain)
    y0=min(p.imag for p,d,c in chain)
    return tuple(sorted((int(p.real-x0),int(p.imag-y0),int(d.real),c) for p,d,c in chain))


@lru_cache(None)
def normal(z):
    return key(unpack(z))


def images(z):
    for a in dirs:
        for rev in (False,True):
            chain=[]
            for p,d,c in unpack(z):
                q=a*(p.conjugate() if rev else p)
                f=a*(d.conjugate() if rev else d)
                if f in (-1,-1j):
                    q,f,c=q+f,-f,-c
                chain.append((q,f,c))
            yield key(chain)


@lru_cache(None)
def trace(word):
    # Split the actual noncommuting operator word at a central point.
    split=min(range(len(word)+1),key=lambda i:abs(sum(word)-2*sum(word[:i])))
    left,right=paths(word[:split]),paths(word[split:][::-1])
    raw=Counter()
    for p in left.keys() & right.keys():
        for x,n in left[p].items():
            for y,m in right[p].items():
                raw[x-y]+=n*m
    out=Counter()
    for z,n in raw.items():
        out[normal(z)]+=n
    return out


def residual(i,j):
    # Expand H^i R T^j R literally. T is a complete length-three shift.
    terms=[((1,1,1),1),((1,),-6),((3,),-1)]
    out=Counter()
    for (a,r),(b,s) in product(terms,repeat=2):
        word=(1,)*i+a+(3,)*j+b
        for k,v in trace(word).items():
            out[k]+=r*s*v
    return out


def rectangle(x,y):
    p=z=0
    for d,n in ((1,x),(1j,y),(-1,x),(-1j,y)):
        for _ in range(n):
            z+=step(p,d)
            p+=d
    return z


def do_short(data):
    den=data['denominator']
    assert type(den) is int and den>0
    raw=Counter()
    groups=paths((1,)*6)
    pts=sorted((int(p.real),int(p.imag)) for p in groups if 0<=p.imag<=p.real<6)
    assert len(pts)==9
    for (x,y),lower in zip(pts,data['blocks'],strict=True):
        words=list(groups[x+1j*y])
        areas=[int(sum(p.real*d.imag*c for p,d,c in unpack(z))) for z in words]
        for i,j,c in expand(lower,areas):
            raw[words[i]-words[j]]+=c
    gram=Counter()
    for z,c in raw.items():
        for k in images(z):
            gram[k]+=c
    # The target is computed on every oriented edge current up to translation.
    # Normalize all scalar terms by 4096. Only horizontal/vertical strips are averaged.
    rhs=Counter()
    def cos(z,v):
        assert v%2==0
        rhs[normal(z)]+=v//2
        rhs[normal(-z)]+=v//2
    cos(0,(5606-950)*4096-15201*6144)
    cos(rectangle(1,1),-15201*8192)
    for w,h in ((2,1),(1,2)):
        cos(rectangle(w,h),-15201*2048)
        cos(rectangle(3 if w==2 else 1,3 if h==2 else 1),-5606*2048)
    cos(rectangle(3,3),950*4096)
    for i,j,c in [(0,0,-2474),(2,0,6980),(4,0,-7254),(6,0,2681),
                  (1,1,-1439),(3,1,611),(0,2,165)]:
        for k,t in residual(i,j).items():
            rhs[k]-=t*c*4**(6-i-j)
    diff=clean({k:4096*gram[k]-8*den*rhs[k] for k in gram.keys() | rhs.keys()})
    assert not diff, (len(diff),next(iter(diff.values())))
    print('Short: matched',len(clean(rhs)),'nonzero oriented edge-current coefficients.')
    print('All ten blocks passed exact leading-minor tests. Sizes:',
          [24]+[len(x) for x in data['blocks']])


def run():
    if not __debug__:
        raise RuntimeError("Use assertions.")
    data=json.loads(DEFAULT.read_text(encoding="utf8"))
    do_strip(data['edge'])
    do_short(data['short'])
    for name,fn in [('edge',do_strip),('short',do_short)]:
        t=data[name]
        t['blocks'][0][0][0]+=1
        try:
            fn(t)
        except AssertionError:
            print("Rejected a one-unit diagonal change in",name)
        else:
            raise RuntimeError("Corrupted identity accepted.")


if __name__=='__main__':
    run()
