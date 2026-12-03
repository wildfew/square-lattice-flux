"""Standalone exact check of the one-third quintic inequality, from the interpolant.
No project imports. Work over Z[x,v,m]/(m^2-6+3v^2)."""
from math import comb, lcm


class Poly(dict):
    def __add__(self, other):
        out = Poly(self)
        for k, a in poly(other).items():
            out[k] = out.get(k, 0)+a
            if not out[k]:
                del out[k]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -a for k, a in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        for (a,b,c), p in self.items():
            for (i,j,k), q in poly(other).items():
                for extra, factor in ([(0,1)] if c+k < 2 else [(0,6),(2,-3)]):
                    pos = (a+i,b+j+extra,(c+k)%2)
                    out[pos] = out.get(pos,0)+p*q*factor
        return Poly({k:s for k,s in out.items() if s})

    __rmul__ = __mul__

    def __pow__(self, n):
        r = poly(1)
        for _ in range(n):
            r *= self
        return r


def poly(x):
    if isinstance(x, Poly):
        return x
    return Poly({(0,0,0):x}) if x else Poly()


x, v, m = (Poly({e:1}) for e in [(1,0,0),(0,1,0),(0,0,1)])
den = 10**8
lo, hi = 130170167, 130170168


def divide(p, root):
    result = poly(0)
    while p:
        n = max(i for i,j,k in p)
        assert n > 0, "nonzero remainder at contact"
        lead = Poly({(i-1,j,k):a for (i,j,k),a in p.items() if i==n})
        result += lead
        p -= lead*(x-root)
    return result


def comparison(a, paid):
    y, w = m+v, m-v
    t = y**3-6*y
    assert t == 12*v-8*v**3 == 6*w-w**3
    phi = x**3-6*x-t
    assert phi == (x-y)*(x+w)*(x+2*v)
    # Return den*d^3 I_t(X) and d^3 without using cancelled error formulas.
    def interp(X,Y):
        d = 3*Y**2-6
        val = den*Y-a
        linear = d*val+(den*d-6*Y*val)*(X-Y)
        return (X**2+X*Y+Y**2-6)**2*linear, d**3
    pos, dp = interp(x,y)
    neg, dn = interp(-x,w)
    p = (-2474*4**6+6980*4**4*x**2-7254*16*x**4+2681*x**6
         -1439*4**4*x*t+611*16*x**3*t+165*4**4*t**2)
    residue = (pos*dn+neg*dp)
    if paid:
        residue -= (den*x-a)*dp*dn
    lhs = 2*den*p*phi**2*dp*dn+10**6*4**6*residue
    root = y if paid else -2*v
    return divide(divide(lhs,root),root)


def transform(n, low, high, scale):
    # Homogeneous coefficients after x=(low+high*z)/(scale*(1+z)), z>=0.
    return [[scale**(n-i)*sum(comb(i,a)*low**(i-a)*high**a*comb(n-i,j-a)
            for a in range(max(0,j-n+i), min(i,j)+1)) for i in range(n+1)]
            for j in range(n+1)]


def box(p, paid):
    assert all(k==0 for i,j,k in p)
    n, r = max(i for i,j,k in p), max(j for i,j,k in p)
    left,right = (lo,4*den) if paid else (0,hi)
    S = transform(n,left,right,den)
    T = transform(r,-36603,36603,100000)
    tmp = [[0]*(r+1) for _ in range(n+1)]
    for (i,j,k),c in p.items():
        for a in range(n+1):
            tmp[a][j] += c*S[a][i]
    # Convert the positive orthant polynomial to Bernstein coefficients.
    common = lcm(*(comb(n,i) for i in range(n+1)))*lcm(*(comb(r,j) for j in range(r+1)))
    return [[sum(x*y for x,y in zip(row,t))*(common//(comb(n,i)*comb(r,j)))
             for j,t in enumerate(T)] for i,row in enumerate(tmp)]


def bisect(a):
    left, right = [], []
    for row in a:
        lo, hi = [], []
        while row:
            lo.append(row[0] << (len(row)-1))
            hi.append(row[-1] << (len(row)-1))
            row = [x+y for x,y in zip(row,row[1:])]
        left.append(lo)
        right.append(hi[::-1])
    return list(zip(*left)),list(zip(*right))


def positive(a, depth=0):
    if min(map(min,a)) > 0:
        return 1,depth
    assert depth < 30 and all(a[i][j]>0 for i in (0,-1) for j in (0,-1))
    x,y = (positive(z,depth+1) for z in bisect(a))
    return x[0]+y[0],max(x[1],y[1])


def run():
    assert 12*36603*10**10-8*36603**3>4*10**15
    # Three upper Newton iterates for the radical and a reciprocal lower bound.
    W = 6-3*v**2
    N, D = poly(5),poly(2)
    for _ in range(3):
        N,D = N*N+W*D*D,2*N*D
    for a in (lo,hi):
        for paid in (False,True):
            diff = comparison(a,paid)
            A,B = (Poly({(i,j,0):val for (i,j,k),val in diff.items() if k==s})
                   for s in [0,1])
            for name, p in [('lower',A*N+B*W*D),('upper',A*D+B*N)]:
                grid = box(p,paid)
                n, d = positive(grid)
                print(a, 'active' if paid else 'inactive',name,
                      'degrees',len(grid)-1,len(grid[0])-1,'leaves',n,'max depth',d)
    print("Full paired quintic: exact double division and 8 positive rectangle tests.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required.")
    run()
