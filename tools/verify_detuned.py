"""Certified detuned checkerboard upper test. Only the Python standard library."""
from fractions import Fraction as F
from math import lcm
from verify_ninth_flux import SCALE, Z
import verify_coarse_trace as base

U, V = F(2231,100000), F(3753,10000)
L, H = F("1.755879890978"), F("1.755879890979")
N = 184
D = 1 << 76


def reference():
    # Narrow the existing affine stationarity bracket. Use separate tails.
    old = base.ORDER
    base.ORDER = 60
    try:
        for a in (L,H):
            s,c,b = base.coefficients(a)
            star = sum((b[j].scaled(base.returns(j+1)//4) for j in range(1,60,2)),Z)
            alpha = base.mean(c).scaled(8)+base.mean(b).scaled(48)-star.scaled(16)
            error = 1000*F(4,11)**61
            if a == L:
                assert F(alpha.hi,SCALE)+error < 0
                upper = F(base.mean(s).hi,SCALE)+error
            else:
                assert F(alpha.lo,SCALE)-error > 0
        return upper
    finally:
        base.ORDER = old


def times(p,b):
    # b stores HALF the three Chebyshev coefficients.
    out = [0]*(len(p)+2)
    for j,x in enumerate(p):
        for k,y in enumerate(b):
            out[abs(j-k)] += x*y
            out[j+k] += x*y
    return out


def trial():
    # Compute factorial-scaled Legendre recurrence in T_j(E/4).
    r = F(7,8)
    z2 = [(8+H**2)/36,-8*H/36,F(8,36)]
    h = [-(1+r)**2*t/2 for t in z2]
    h[0] += (1+r*r)/2
    d = lcm(*(2*x.denominator for x in h+z2+[r*r]))
    def dual(b):
        assert all(d%(2*y.denominator)==0 for y in b)
        return [int(d*y/2) for y in b]
    ht = dual(h)
    old,cur,total = [],[1],[1]
    den = 1
    for n in range(N):
        v = [(2*n+1)*x for x in times(cur,ht)]
        factor = n*n*int(d*d*r*r)
        for j,x in enumerate(old):
            v[j] -= factor*x
        for j,x in enumerate(total):
            total[j] = x*d*(n+1)+v[j]
        total.extend(v[len(total):])
        old,cur = cur,v
        den *= d*(n+1)
    eps = (1+r)*r**(N+1)/(1-r)
    scale = 3*(1+r)/((1+eps)*den*d)
    coeff = times(total,dual(z2))
    assert scale*sum(map(abs,coeff)) < 100
    return coeff,scale


def circle(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def mul(a,b):
    x,y = a
    u,v = b
    return x*u-y*v,x*v+y*u


def phases(n):
    c,s = circle(U)
    b = -s,c
    t = circle(V)
    powers = {0:(F(1),F(0))}
    for j in range(1,n+1):
        x,y = mul(powers[j-1],b)
        powers[j],powers[-j] = (x,y),(x,-y)
    table = {}
    for x,p in powers.items():
        for k,s in [(0,1),(1,-1)]:
            a,b = mul(p,(t[0],s*t[1])) if x%2 else p
            u,v = round(a*D),round(b*D)
            assert (a*D-u)**2+(b*D-v)**2 <= 1
            table[x,k] = u,v
    return table


def moments():
    # Store only the parity of j on its Manhattan ball. H/4 is a contraction.
    n = N+1
    phase = phases(n)
    side = 2*n+5
    center = side//2*(side+1)
    a,b,c,d = ([0]*(side*side) for _ in range(4))
    a[center] = D
    result = [D*D]
    for j in range(1,n+1):
        denom = 4*D if j==1 else 2*D
        ss = 0
        for x in range(-j,j+1):
            length = j-abs(x)
            u,v = phase[x,length%2]
            w,z = phase[x,1-length%2]
            mid = center+x*side
            for i in range(mid-length,mid+length+1,2):
                ar,ai = a[i+1],b[i+1]
                br,bi = a[i-1],b[i-1]
                re = D*(a[i+side]+a[i-side])+u*ar-v*ai+w*br+z*bi
                im = D*(b[i+side]+b[i-side])+u*ai+v*ar+w*bi-z*br
                f = re//denom-c[i]
                g = im//denom-d[i]
                c[i],d[i] = f,g
                ss += f*f+g*g
        a,c,b,d = c,a,d,b
        result.append(2*ss-D*D)
    # Each step has norm error at most 10*(n+1)/D. Propagate with U_j.
    err = F(10*(n+1)**3,D)
    assert err < F(1,10**12)
    return result,6*err


def main():
    ref = reference()
    p,scale = trial()
    val,err = moments()
    lower = scale*sum(x*y for x,y in zip(p[::2],val,strict=True))/(D*D)-H/2-100*err
    cb,sb = circle(U)
    ct,st = circle(V)
    defect = (1-(cb*cb-sb*sb)*(ct*ct-st*st))/2+2*sb*sb
    upper = (ref-lower)/defect
    print("Dyadic walk, Legendre degree",N,"occupation threshold bracket",L,H)
    print("Reference reward upper in 1e-12:",-((-10**12*ref)//1))
    print("Trial reward lower in 1e-12:",10**12*lower//1)
    print("Ratio upper rounded up in 1e-11:",-((-10**11*upper)//1))
    assert 0 < upper < F("0.003609122")
    print("Certified gamma_4 < 0.003609122.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
