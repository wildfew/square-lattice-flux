"""Exact all-period comparison at one-third filling. Python standard library only."""
import sys
import json
from pathlib import Path
from verify_global_sos import positive, matrix
from third_scalar import WEIGHTS, INDICES, scalar
from third_loops import budgets
from verify_ten_step import paths, row, plus, reduce_paths, canonical, DIR, winding
from functools import lru_cache
from collections import Counter
from itertools import product
from math import comb
from fractions import Fraction as F

@lru_cache(None)
def walks(i,j):
    if j==0: return reduce_paths(paths(i,0,0))
    if j==1: return plus((4,reduce_paths(paths(i,3,0))))
    out=Counter()
    for word in product(DIR,repeat=j):
        x,y=map(lambda a:3*sum(a),zip(*word))
        if abs(x)+abs(y)>i:continue
        for start,v in paths(i,-x,-y).items():
            z=start;u,w=-x,-y
            for dx,dy in word:
                for _ in range(3):
                    z=winding(z,u,w,dy)
                    u+=dx;w+=dy
            out[canonical(z)]+=v
    return out

@lru_cache(None)
def moment(i,j):
    assert (i,j) in INDICES
    return plus((1,walks(i+6,j)),(-12,walks(i+4,j)),(36,walks(i+2,j)),
                (-2,walks(i+3,j+1)),(12,walks(i+1,j+1)),(1,walks(i,j+2)))

def target():
    w = WEIGHTS
    hcost, dcost, zcost = 2285, 851, 950
    h2=row((3,''),(4,'00'),(2,'00 01'))
    d=row((1,''),(-1,'00 01 02'))
    z=row((1,''),(-1,'00 01 02 10 11 12 20 21 22'))
    assert moment(0,0)==plus((12,h2))
    ks=INDICES
    return plus((-F(12916+hcost,2),h2),(6457-dcost,d),(-zcost,z),
            *[(-F(v,4**(i+j)),moment(i,j)) for (i,j),v in zip(ks,w)])

def difference(a,b):
    return canonical(tuple(plus((1,dict(a)),(-1,dict(b))).items()))

def blocks(L):
    for i in range(L):
        for j in range(i+1):
            if i+j<=L and (L-i-j)%2==0:
                yield list(paths(L,i,j))
def directions(z):
    seen={}
    return [((1,0),(0,1),(-1,-1))[seen.setdefault(k,len(seen))]
        for k in [sum(w for p,w in a)%3 for a in z]]

def orbit(a):
    i,j,k,l,m,n,t=a
    return min(tuple(s*r for r in p) for p in [
      a,(k,j,i,n,m,l,t),(l,m,n,i,j,k,-t),(n,m,l,k,j,i,-t)] for s in [1,-1])

def edge_words():
    a=[(0,0,0,0,0,0,0)]
    for i in range(2):
        for k in range(3):
            for j in range(k,3):
                a.append(tuple((-1)**i if k+3*i<=n<=j+3*i else 0 for n in range(7)))
    return a+[x[:-1]+(1,) for x in a]


def edge_target():
    s,ha,hb,hc,dd = F(3,5), F(1,4), F(7,4), F(1,4), F(9,4)
    t=Counter()
    def add(v,z=(),a=0):
        k=[0]*6+[a]
        for j in z:k[j]+=1
        t[orbit(tuple(k))]+=F(v)
    def h(v,i,j):
        add(3*F(v)/2);add(v,[i]);add(v,[j]);add(v,[i,j])
    h(ha,0,1);h(hb,1,4);h(hc,0,3)
    add(dd);add(-dd,[0,1,2])
    add(s+3);add(-s-3,[],1)
    for i in range(3):
        for j in range(i,3):
            add(-2,range(i,j+1),1);add(2,range(i,j+1))
    return t

def reduction(u):
    # Rows express the values at both homogeneous cube roots of unity.
    r = u.index((1,0))
    s = u.index((0,1))
    return [[(i,1)]+[(p,-v) for p,v in zip((r,s),row) if v]
            for i,row in enumerate(u) if i not in (r,s)]


def constraints(edge):
    if edge:
        z=edge_words()
        u=[((1,0),(0,1),(-1,-1))[sum(x[:-1])%3] for x in z]
        table=[[orbit(tuple(p-q for p,q in zip(x,y))) for y in z] for x in z]
        yield table,u
    else:
        for z in blocks(6):
            yield [[difference(a,b) for b in z] for a in z],directions(z)


def check(data,edge):
    den=data['denominator']
    assert type(den) is int and den>0
    obs=Counter()
    dims=[]
    for (table,u),lower in zip(constraints(edge),data['blocks'],strict=True):
        rows=reduction(u)
        assert len(rows)==len(lower)
        a=matrix(lower)
        print('  block',len(a),'minimum integer Schur pivot',positive(a))
        dims.append(len(a))
        for l,f in enumerate(rows):
            for k,g in enumerate(rows):
                for i,x in f:
                    for j,y in g:
                        obs[table[i][j]]+=a[l][k]*x*y
    ref=edge_target() if edge else target()
    assert not plus((1,obs),(-den,ref))
    assert len(obs)==(58 if edge else 110)
    assert dims==([24] if edge else [47,46,37,28,28,18,19,13,4])
    print('  matching Laurent classes',len(obs),'common denominator',den)


def replay(data):
    for name,edge in [('edge',True),('short',False)]:
        print(name, 'certificate')
        check(data[name],edge)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O.')
    scalar()
    budgets()
    default=Path(__file__).resolve().parents[1]/'verification'/'third-gram.json'
    replay(json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else default).read_text(encoding='utf8')))
    assert 230+128*2+F(3,5)*772<=950
    assert 54*8+F(9,4)*378<=1285 and F(9,4)*378<=851
    assert 2285-1285==1000
    print('One-third filling: all-period margin at least h/1000.')
