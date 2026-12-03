"""Sharp infinitesimal ratio at quarter flux and the nonlinear checkerboard budget."""
from fractions import Fraction as F
from math import comb
import verify_bulk_stiffness as walk
from verify_ninth_flux import Box, ONE, Z, SCALE
from verify_bulk_stiffness import sqrt_series

ORDER, CUT, DEG = 51,12,16


def cheb(j,i):
    # Bernstein coefficient i of T_j(2X-1), elevated to DEG.
    return F(sum((-1)**(j-a)*comb(2*j,2*a)*comb(DEG-j,i-a)
                 for a in range(j+1) if 0<=i-a<=DEG-j),comb(DEG,i))


def momentum():
    previous = walk.ORDER
    try:
        walk.ORDER = ORDER
        p,d = walk.odd_projector()
        raw = walk.physical_kernel(p,d)
    finally:
        walk.ORDER = previous
    w = {(i,j):c*(1+(i>0))*(1+(j>0)) for (i,j),c in raw.items()}
    a = [[w.get((i,j),0) for j in range(CUT+1)] for i in range(CUT+1)]
    assert all(a[i][j]==a[j][i] for i in range(CUT+1) for j in range(CUT+1))
    b = [[cheb(j,i) for j in range(CUT+1)] for i in range(DEG+1)]
    c = [[sum(x*y for x,y in zip(row,col)) for col in a] for row in b]
    corner = sum(x*y for x,y in zip(c[0],b[0]))/d
    gap = F(1)
    for i in range(DEG+1):
        for j in range(DEG+1):
            if i+j:
                v = sum(x*y for x,y in zip(c[i],b[j]))/d
                gap = min(gap,(v-corner)*DEG/(i+j)-corner)
    # Price every omitted term relative to X+Y, including the corner subtraction.
    dropped = F(sum(abs(v)*(1+2*max(i,j)**2) for (i,j),v in w.items()
                    if max(i,j)>CUT),d)
    def bound(n):
        m = 4*n+4
        return F(5,4)*m*m*(100+6720*n)*(1+2*m*m)
    rounding = sum(bound(j)*4**j*F(4,walk.COEFF) for j in range(ORDER+1))
    n = ORDER+1
    assert F(2,5)*F(n+1,n)**5 < F(1,2)
    tail = 2*bound(n)*F(2,5)**n
    assert gap-dropped-rounding-tail > F(23,1000)
    zero = F(sum(w.values()),d)
    assert F(144,1000) < zero-rounding-tail < zero+rounding+tail < F(146,1000)
    assert F(146,2000)-3*F("0.0037414437") < F(62,1000)
    print("Zero-mode Hessian between 0.144 and 0.146.")
    print("Bernstein degree",DEG,"retained frequencies",CUT,"projector order",ORDER)
    print("Margin before errors, rounded down in 1e-9:",(10**9*gap)//1)
    print("Discarded modes, arithmetic and tail, rounded up in 1e-9:",
          *[-((-10**9*x)//1) for x in (dropped,rounding,tail)])
    print("H(k) - H(pi,pi)*(1+X+Y) >= 0.023*(X+Y).")


def pure():
    # Quartic Jensen term and pocket budget.
    z = sqrt_series([Box.rational(F(28,3)),ONE,Z,Z,Z])
    s = sqrt_series([z[0]+ONE.scaled(4)]+z[1:])
    assert -144*F(s[4].hi,SCALE) > F(546,10**6)
    assert 4-F(7,4)**2 < 1
    assert 4-(4-F(7,4)**2)**2/4 > F(194,100)**2
    x = F(2,5)
    assert 1-x*x/2+x**4/24 < F(94,100)
    assert F(1,2)-x*x/24 > F(49,100)
    assert F(394,100)*F(49,100) > 4*F(69,100)**2
    assert F(1,4)**3/(24*F(314,100)*F(69,100)**2) < F(440,10**6)
    assert 546-440 > 100
    print("Pure checkerboard: quartic gain > 546 and pocket cost < 440 in millionths.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    pure()
    momentum()
