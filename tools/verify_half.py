"""Exact algebraic checks for the gapless reflection bound. Python 3.10+.

All matrices below are over the rationals. Complex determinants are checked
through realification. The examples are tests of the general handwritten proof.
"""
from fractions import Fraction as F
from itertools import product


def series(*terms):
    n = max(len(a) for c, a in terms)
    p = [0]*n
    for c, a in terms:
        for j, v in enumerate(a):
            p[j] += c*v
    while len(p)>1 and not p[-1]:
        p.pop()
    return p


def mul(*ps):
    ans = [1]
    for p in ps:
        tmp = [0]*(len(ans)+len(p)-1)
        for i, x in enumerate(ans):
            for j, y in enumerate(p):
                tmp[i+j] += x*y
        ans = tmp
    return ans


def scalar():
    # s = Omega^2 / t^2 in [0,1/5].
    rem = series((1, mul([1,5],[1,-5,2])),
                 (-1, mul([1,-5],[1,-1],[1,-1],[1,1],[1,3],[1,3])))
    assert rem == [0,0,0,34,-67,-24,45]
    assert series((25,rem[3:]),(-1,mul([1,-5],[359,120])),
                  (-1125,[0,0,0,1])) == [491]
    assert series((1,mul([1,-1],[1,-1])),(-1,[0,3,-1])) == [1,-5,2]
    # Coefficients in the differentiated primitive, written as polynomials in u^2.
    assert series((1,mul([-4,1],[1,1],[1,1])),(-2,[1,-1]),(6,[1,1])) == [0,1,-2,1]
    # Rigorous rational bounds from Machin's formula and alternating Taylor sums.
    def atan(q,n):
        return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
    lo, hi = 16*atan(5,10)-4*atan(239,5), 16*atan(5,11)-4*atan(239,4)
    assert F(223,71) < lo < hi < F(22,7)
    from math import isqrt
    scale = 10**20
    r = F(isqrt(5*scale**2),scale)
    R = r+F(1,scale)
    assert r*r < 5 < R*R
    lower = (9-28/lo)/(15*R)
    upper = (9-28/hi)/(15*r)
    assert F(1,400) < F("0.00260347442422") < lower < upper < F("0.00260347442424")
    print("Kernel comparison, layer series and derivative of the primitive agree exactly.")
    print("0.00260347442422 < c0 < 0.00260347442424, in particular c0 > 1/400.")


def T(a):
    return [list(row) for row in zip(*a)]


def scale(a,c):
    return [[c*x for x in row] for row in a]


def add(a,b,c=1):
    return [[x+c*y for x,y in zip(s,t,strict=True)] for s,t in zip(a,b,strict=True)]


def I(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]


def mm(a,*bs):
    for b in bs:
        bt = T(b)
        a = [[sum(x*y for x,y in zip(s,t,strict=True)) for t in bt] for s in a]
    return a


def block(a,b,c,d):
    return [u+v for u,v in zip(a+c,b+d,strict=True)]


def invdet(a):
    n = len(a)
    b = [s+t for s,t in zip(a,I(n),strict=True)]
    det = F(1)
    for k in range(n):
        if not b[k][k]:
            j = next(i for i in range(k+1,n) if b[i][k])
            b[k],b[j] = b[j],b[k]
            det *= -1
        p = b[k][k]
        det *= p
        b[k] = [F(x,p) for x in b[k]]
        for i in range(n):
            if i != k and b[i][k]:
                q = b[i][k]
                b[i] = [x-q*y for x,y in zip(b[i],b[k],strict=True)]
    return [row[n:] for row in b], det


def example(A,B,t,a,border):
    n = len(A)
    assert A == T(A) and B == T(B)
    P = [[a*int(i==j and i in border) for j in range(n)] for i in range(n)]
    def complexify(h):
        d = scale(I(len(h)),t)
        return block(d,scale(h,-1),h,d)
    def value(c,d):
        return invdet(complexify(block(c,P,P,d)))[1]
    # Each real determinant equals |det(tI+iH)|^2.
    parent = value(A,B)
    left, right = value(A,scale(A,-1)), value(scale(B,-1),B)
    assert min(parent,left,right)>0 and parent**2 <= left*right
    def green(h):
        g = invdet(complexify(h))[0]
        ids = list(border)+[n+j for j in border]
        return [[a*g[i][j] for j in ids] for i in ids]
    x, y = green(A), T(green(B))
    j = I(len(x))
    dx, dy = add(j,mm(T(x),x)), add(j,mm(y,T(y)))
    v = add(x,y,-1)
    loss = mm(invdet(dx)[0],T(v),invdet(dy)[0],v)
    graph_det = invdet(add(j,loss,-1))[1]
    assert graph_det == parent**2/(left*right)
    assert (graph_det==1) == (x==y)
    return graph_det


def graphs():
    cases = 0
    for m in (2,3,4):
        A = [[F(int(abs(i-j)==1)*2,3) if i!=j else F(i+1,5)
              for i in range(m)] for j in range(m)]
        for mode in range(3):
            B = scale(A,-1)
            if mode == 1:
                B[0][0] += F(3,7)
            if mode == 2:
                B[0][1] *= -1
                B[1][0] *= -1
            for t in (F(1,3),F(7,2)):
                v = example(A,B,t,F(2,3),[0,m-1])
                assert (v==1) == (mode==0)
                cases += 1
    print(cases, "rational Schur/graph determinant identities, including equality controls.")


def indexing():
    for m in range(2,49):
        pairs = [(i,i+m) for i in range(m)]
        assert sorted(x for pair in pairs for x in pair) == list(range(2*m))
        for h in range(m):
            v = [0]*(2*m)
            for l in range(-h,h+1):
                v[l%(2*m)] += (-1)**(l+h)
                v[(l+1)%(2*m)] += (-1)**(l+h)
                assert sorted([l%(2*m),(m+l)%(2*m)]) == [l%m,l%m+m]
            assert sum(map(abs,v)) == 2
            assert v[-h] == 1 and v[h+1] == 1
    print("Both seam indices and alternating layer cancellation checked for lengths 4 through 96.")
    for shape in ((4,4),(4,6),(6,8),(4,4,6),(4,4,4,4)):
        d = len(shape)
        def step(x,j):
            u = list(x)
            u[j] = (u[j]+1)%shape[j]
            return tuple(u)
        def sign(x,j):
            return (-1)**(sum(x[:j])+(shape[j]//2-1)*int(x[j]==shape[j]-1))
        for x in product(*(range(k) for k in shape)):
            for j in range(d):
                v, y = 1,x
                for _ in range(shape[j]):
                    v *= sign(y,j)
                    y = step(y,j)
                assert v == (-1)**(shape[j]//2-1) and y == x
                for k in range(j):
                    assert sign(x,j)*sign(step(x,j),k)*sign(step(x,k),j)*sign(x,k) == -1
    print("Reference plaquettes and cycles checked on five 2D, 3D and 4D tori.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    scalar()
    graphs()
    indexing()
