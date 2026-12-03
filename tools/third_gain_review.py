"""Finite differences of the actual occupied energy. Decimal diagnostic, not a proof."""
from decimal import Decimal as D, getcontext

getcontext().prec = 76
pi = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998")
s2 = D(2).sqrt()
b = 4*s2-2
R = 2/(b+(b*b-4).sqrt())
A = [0,D(2),2*s2]
K = D('0.087569967')  # trial curvature, checked by finite differences below


def cos(x):
    x %= 2*pi
    if x > pi:
        x -= 2*pi
    z = -x*x
    y = t = D(1)
    for n in range(2,140,2):
        t *= z/(n*(n-1))
        y += t
        if abs(t) < D('1e-78'):
            return y
    raise ArithmeticError()


def bottom(h,d):
    z = D(-3)
    for i in range(13):
        x,y,w = z-d[0], z-d[1], z-d[2]
        f = x*y*w-x-y-w-h
        if abs(f) < D('1e-69'):
            assert z < D('-1.99')
            return z
        z -= f/(x*y+x*w+y*w-3)
    raise ArithmeticError("Root residual")


def test(k,r,a,alpha,beta):
    n = 3*k+r
    c = (A[r]-R*A[3-r])/(12*pi*(3*s2).sqrt())
    lead = c*R**k/k
    u = [2*cos((2*pi*i+alpha)/a) for i in range(a)]
    v = [(2*pi*i+beta)/n for i in range(n)]
    w = [cos(pi/2-beta-2*pi*r*j/3) for j in range(3)]
    assert abs(sum(w)) < D("1e-70")
    norm = sum(t*t for t in w)
    assert abs(norm-D("1.5")) < D("1e-70")
    step = lead/K
    def energy(t):
        total = D(0)
        for angle in v:
            d = [2*cos(angle+2*pi*j/3+t*w[j]) for j in range(3)]
            total += sum(bottom(h,d) for h in u)
        return total/(3*a*n)
    e0,ep,em = [energy(t) for t in (0,step,-step)]
    ratio = (ep-em)/(2*step*norm*lead)
    curvature = (ep+em-2*e0)/(step*step*norm)
    gain = (e0-em)/(3*lead**2/(4*K))
    print("%2d %2d %2d    %.8f        %.9f       %.8f"%(k,r,a,ratio,curvature,gain))
    assert abs(curvature-K) < D('.003') and gain > 0
    if k == 36:
        assert abs(gain-1) < D('.15') and abs(ratio-1) < D('.08')


if __name__ == '__main__':
    print("k  r  a     current/lead      curvature       trial gain/lead")
    for r in (1,2):
        for k in (8,18,36):
            test(k,r,k+2,pi,pi/3)
            test(k,r,k//2+1,D('.31'),D('.73'))
    print("Fixed twists, mean-zero trial step, 76-digit arithmetic. Diagnostic only.")
