"""Coarse closed-walk budgets from cyclic reduction and rational series."""
from math import isqrt, comb
from fractions import Fraction as F
from third_scalar import SLOPES
def red(N):
 p=[1]+[0]*(N+1)
 cs={};counts={}
 for n in range(1,N+1):
  p=[4*p[1]]+[p[i-1]+3*p[i+1] for i in range(1,N+1)]+[0]
  if n%2: continue
  cs[n]={k:p[k]+sum(p[k+2*j]*2*3**(j-1) for j in range(1,(n-k)//2+1)) for k in range(4,n+1,2)}
  counts[n]=comb(n,n//2)**2-p[0]-sum(cs[n][k]*counts[k] for k in range(4,n,2))
 return cs,counts

from itertools import product
from collections import Counter
def area_k(k):
    # First step east, then rotate. Compute absolute area with multiplicity.
    steps=((1,0),(-1,0),(0,1),(0,-1))
    ct=Counter()
    def visit(x,y,last,n,mask):
        if n==0:
            if last!=1:
                ct[sum(map(abs,mask.values()))]+=4
            return
        for i,(dx,dy) in enumerate(steps):
            if i==last^1 or abs(x+dx)+abs(y+dy)>=n:continue
            m=mask
            if x and dy:
                m=mask.copy()
                for j in range(min(0,x),max(0,x)):
                    u=(j,min(y,y+dy))
                    m[u]=m.get(u,0)+(dy if x>0 else -dy)
            visit(x+dx,y+dy,i,n-1,m)
    visit(1,0,0,k-1,{})
    return sum(ct.values()),sum(a*a*b for a,b in ct.items())

def budgets():
    # y = largest root of x^3-6x=t. dy(0)=1/12.
    N=146
    root=10**30
    L=F(isqrt(6*root**2),root)
    U=L+F(1,root)
    cs,count=red(N)
    area={}
    for k in range(4,N+1,2):
        if k<=14:
            n,q=area_k(k)
            assert n==count[k]
            print('Cyclic length, returns, squared area sum:',k,n,q)
        else:q=count[k]*(k*k//16)**2
        area[k]=q
    def series(l,r,s):
        a=[r,s]
        for n in range(N+1):
            a.append(a[n]*F(9*n*n-l,9*32*(n+2)*(n+1)))
        return a
    # For each separate Taylor component, the ratio after two orders
    # is at most 0.51 after multiplying by 4^n, also after two derivatives.
    assert F(N+1,2*N)*F(N+2,N)**4 < F(3,5)
    for a in SLOPES:
        for g in (L,U):
            y=series(1,g,F(1,12))
            z=series(4,2,g/6)
            # c=(2y-a*y^2/2)'', b=(y^2/2-a*y)''.
            c=[(n+2)*(n+1)*(2*y[n+2]-a*z[n+2]/2) for n in range(N+1)]
            b=[(n+2)*(n+1)*(z[n+2]/2-a*y[n+2]) for n in range(N+1)]
            alpha=edge=ss=cc=bb=c0=b0=F(0)
            for n in range(0,N+1,2):
                r=comb(n,n//2)**2
                alpha+=r*c[n]
                if n:
                    edge+=r*b[n-1]/4
                if n>=4:
                    nn=sum(cs[n][k]*count[k] for k in cs[n])
                    sq=sum(cs[n][k]*area[k] for k in cs[n])
                    assert b[n-1]>0
                    ss+=abs(y[n])/3*sq
                    cc+=abs(c[n])*sq
                    bb+=b[n-1]*sq
                    c0+=abs(c[n])*nn
                    b0+=b[n-1]*nn
            # With n^4 for area squared and 4^n for the walk count.
            last=max(abs(y[N]), (N+2)*(N+1)*(2*abs(y[N+2])+abs(z[N+2])),
                     (N+1)*N*(abs(z[N+1])+2*abs(y[N+1])))
            err=F(1,10**12)
            assert 2*last*4**N*N**4 < err
            # Future odd z_j/y_j ratios lose at most sum_{j>N} j^-2.
            assert z[N+1]*(1-F(1,N))>2*a*y[N+1]>0
            assert (alpha-edge if a==SLOPES[1] else edge-alpha)>2*err
            assert 8*(edge-err)*10**6>6457 and 16*(edge+err)*10**6<12916
            for val,limit in zip((ss,cc,bb,c0,b0),(230,128,772,54,378)):
                assert (val+err)*10**6 < limit
        print('Slope endpoint',a,'sign',('-' if a==SLOPES[0] else '+'),
              'budgets in millionths: S 230 C 128 B 772 C0 54 B0 378')
