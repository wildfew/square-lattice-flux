"""Mixed flux derivative at the quarter-flux reference, with an analytic tail."""
from fractions import Fraction as F
from math import comb
from verify_bulk_stiffness import sqrt_series, divide_series
from verify_ninth_flux import Box, ONE, Z, SCALE
from verify_detuned import L,H

ORDER = 63


def marked(degree):
    # For area A, staggered area C, store i^A times
    # (1,A,C,C^2,AC,AC^2) as two consecutive real and imaginary rows.
    zero = (0,)*12
    h = {(0,0):(1,)+(0,)*11}
    values = [0]
    for n in range(1,degree+1):
        row = {}
        radius = min(n,degree-n)
        for x in range(radius+1):
            for y in range((n-x)%2,radius-x+1,2):
                acc = [0]*12
                for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
                    u,v = x+dx,y+dy
                    source = h.get((abs(u),abs(v)),zero)
                    # Follow paths from (x,y) through its neighbor back to 0.
                    # Either reflection negates A and preserves C.
                    mirror = u<0 or v<0
                    p = x*dy
                    q = (x%2)*dy*(1-2*(min(y,v)%2))
                    for j in (0,1):
                        a,b,c,d,e,f = source[6*j:6*j+6]
                        if mirror:
                            b,e,f = -b,-e,-f
                        idx = 6*((p+j)%2)
                        s = (1 if (p+j)%4<2 else -1)*(-1 if mirror and j else 1)
                        acc[idx] += s*a
                        acc[idx+1] += s*(b+p*a)
                        acc[idx+2] += s*(c+q*a)
                        acc[idx+3] += s*(d+2*q*c+q*q*a)
                        acc[idx+4] += s*(e+p*c+q*(b+p*a))
                        acc[idx+5] += s*(f+p*d+2*q*(e+p*c)+q*q*(b+p*a))
                row[x,y] = tuple(acc)
        h = row
        # Real part of -i times the weighted moment.
        values.append(row.get((0,0),zero)[11])
    return values


def mixed(vals,a):
    n = ORDER
    root = sqrt_series([ONE.scaled(12),ONE]+[Z]*(n-1))
    band = sqrt_series([root[0]+ONE.scaled(4)]+root[1:])
    band[0] -= Box.rational(a)
    divided = divide_series(band,root)
    acc = Z
    poly = [1]
    for j in range(n+1):
        v = sum(c*vals[2*i] for i,c in enumerate(poly))
        w = sum(c*(vals[2*i+2]-4*vals[2*i]) for i,c in enumerate(poly))
        acc -= band[j].scaled(v)+divided[j].scaled(w)
        nxt = [0]*(len(poly)+2)
        for k,x in enumerate(poly):
            nxt[k] += 4*x
            nxt[k+1] -= 8*x
            nxt[k+2] += x
        poly = nxt
    return acc.over(8)  # -1/4 in the energy and 1/2! for the t^2 coefficient


def quartic():
    n = 48
    root = sqrt_series([ONE.scaled(12),ONE]+[Z]*(n-1))
    band = sqrt_series([root[0]+ONE.scaled(4)]+root[1:])
    def m(j):
        return comb(j,j//2) if j%2==0 else 0
    def moment(j):
        return 4*m(j)-4*m(j+1)+m(j+2)  # 16 times sin^4 times the power
    acc = Z
    for j in range(4,n+1):
        avg = sum(comb(j-4,i)*moment(i)*moment(j-4-i) for i in range(j-3))
        acc -= band[j].scaled(4*comb(j,4)*avg)
    assert F(n+2,n-2)*F(4,11)<F(1,2)
    tail = 24*comb(n+1,4)*F(4,11)**(n+1)
    assert F(596,10**6)<F(acc.lo,SCALE)-tail<F(acc.hi,SCALE)+tail<F(597,10**6)
    print("Pure fourth coefficient strictly between 596 and 597 millionths.")


def main():
    quartic()
    vals = marked(4*ORDER+2)
    assert vals[4]==8
    j = ORDER+1
    assert 580*8 < 16384//2 and F(9,20)*F(4*j+6,4*j+2)<F(1,2)
    err = 120*(4*j+2)*16384**3*F(9,20)**j
    for a in (L,H):
        b = mixed(vals,a)
        lo,hi = F(b.lo,SCALE)-err,F(b.hi,SCALE)+err
        print("Slope",a,"mixed coefficient enclosure in 1e-6:",10**6*lo//1,-((-10**6*hi)//1))
        assert F("-0.01661")<lo<hi<F("-0.01658")
    assert F(62,1000)/64-F(1658,10**5)/8+F(597,10**6)<-F(1,2000)
    print("Detuning b=t^2/8: fourth coefficient below -1/2000.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
