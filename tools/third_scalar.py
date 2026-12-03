"""Exact paired scalar majorant at one-third filling, using Bernstein polynomials."""
from math import comb, isqrt
from fractions import Fraction as F
from verify_short_polynomial import Poly, bernstein, certify, convert

SLOPES=(F("1.30170167"),F("1.30170168"))
WEIGHTS=(-2474,6980,-7254,2681,-1439,611,165)
INDICES=((0,0),(2,0),(4,0),(6,0),(1,1),(3,1),(0,2))

def check_branch(a,active):
    x0,z=Poly({(1,0):1}),Poly({(0,1):1})
    x= SLOPES[0]+(4-SLOPES[0])*x0 if active else SLOPES[1]*x0
    v=F(36603,100000)*(2*z-1)
    t=12*v-8*v**3
    w=6-3*v**2
    class Pair:
        def __init__(self,A,B=0):
            self.A=convert(A)
            self.B=convert(B)
        def __add__(self,o):
            if not isinstance(o,Pair):o=Pair(o)
            return Pair(self.A+o.A,self.B+o.B)
        __radd__=__add__
        def __neg__(self):
            return Pair(-self.A,-self.B)
        def __sub__(self,o):
            return self+(-o)
        def __rsub__(self,o):
            return (-self)+o
        def __mul__(self,o):
            if not isinstance(o,Pair):o=Pair(o)
            return Pair(self.A*o.A+self.B*o.B*w,self.B*o.A+self.A*o.B)
        __rmul__=__mul__
        def __pow__(self,k):
            p=Pair(1)
            for i in range(k):p=p*self
            return p
    def branch(X,y,pos):
        d=3*y**2-6
        C=(y-a)*d
        B=d-6*y*(y-a)
        h=Pair(X)-y
        if not pos:return -(C+B*h),d**3*h**2
        V=h**2+6*y*h+9*y**2+2*d
        return -(C*V+B*(h*V+6*y*d)), d**3*(h**2+3*y*h+d)**2
    U,D=branch(x,Pair(v,1),active)
    R,S=branch(-x,Pair(-v,1),False)
    p=sum(F(m,4**(i+j))*(x**i)*(t**j) for (i,j),m in zip(INDICES,WEIGHTS))
    both=(D*S)*(2*p)-(U*S+R*D)*10**6
    # Rational upper/lower polynomials for sqrt(6-3*v^2).
    k=10**20
    lo=F(isqrt(6*k*k),k)
    b=convert(1)
    c=F(1)
    for i in range(1,10):
        c*=F(2*i-3,2*i)
        b+=c*(v**(2*i))*F(1,2**i)
    assert F(36603,100000)**2/2 < F(7,100)
    for h in [lo*(b-2*F(7,100)**10),(lo+F(1,k))*b]:
        grid=bernstein(both.A+both.B*h)
        print('a',a,'active',active,'degrees',len(grid)-1,len(grid[0])-1,'boxes and depth',certify(grid))

def scalar():
    v=F(36603,100000)
    assert 12*v-8*v**3 > 4 and 12-24*v*v>0
    for a in SLOPES:
        for active in (False,True):check_branch(a,active)

if __name__=='__main__':scalar()
