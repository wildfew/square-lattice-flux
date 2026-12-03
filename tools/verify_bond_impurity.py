"""Exact dyadic interval certificate for an arbitrary-strength single-bond impurity.

The intervals have integer endpoints in units of 2^-65. All divisions round
outward. The final inequalities and the analytic tail estimates are described
in research/competing-defects.md. Python standard library only.
"""
from dataclasses import dataclass
from math import comb

SCALE = 2**65


@dataclass(frozen=True)
class Interval:
    lo: int
    hi: int

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        prods = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(prods)//SCALE, -((-max(prods))//SCALE))

    def times(self, n):
        if n < 0:
            return (-self).times(-n)
        return Interval(n*self.lo, n*self.hi)

    def square(self):
        lower = 0 if self.lo <= 0 <= self.hi else min(self.lo**2,self.hi**2)
        upper = max(self.lo**2,self.hi**2)
        return Interval(lower//SCALE, -((-upper)//SCALE))

    def reciprocal_pos(self):
        assert self.lo > 0
        return Interval(SCALE**2//self.hi, -((-SCALE**2)//self.lo))


def integer(k):
    return Interval(k*SCALE, k*SCALE)


@dataclass(frozen=True)
class CBox:
    re: Interval
    im: Interval

    def __add__(self, other):
        return CBox(self.re+other.re,self.im+other.im)

    def __sub__(self, other):
        return CBox(self.re-other.re,self.im-other.im)

    def __mul__(self, other):
        return CBox(self.re*other.re-self.im*other.im,
                    self.re*other.im+self.im*other.re)

    def norm2(self):
        return self.re.square()+self.im.square()

    def reciprocal(self):
        inv=self.norm2().reciprocal_pos()
        return CBox(self.re*inv,-self.im*inv)


def real(k):
    return CBox(integer(k),integer(0))


def enclose(y):
    # P(-2+iy) = y^4-16y²-12+8iy³, whose squared modulus is >=144.
    y2=y.square()
    inv=CBox(y2.square()-y2.times(16)-integer(12),
             (y*y2).times(8)).reciprocal()
    inv2=inv*inv
    # Evaluate the truncated series by Horner's rule with integer coefficients.
    trunc=real(0)
    terms=9
    for k in reversed(range(terms)):
        trunc=real(comb(2*k,k)**2)+inv2*trunc
    z=CBox(integer(-2),y)
    # z³-4z = 6 y² + i(8y-y³).
    factor=CBox(y2.times(6),y.times(8)-y*y2)*inv
    g=factor*trunc
    # On 0<=y<=16: |z|<17; |z³-4z|/|P| < 420.
    # Error <= 420 * (1/9)^9 * 9/8.
    err=-((-420*9*SCALE)//(8*9**terms))
    extra=Interval(-err,err)
    g=CBox(g.re+extra,g.im+extra)
    inv4=CBox(Interval(SCALE//4,SCALE//4),integer(0))
    a=(z*g-real(1))*inv4
    f=a+a*a-g*g
    return f


def main():
    denom=1024
    integral_upper=0
    max_f2=0
    for i in range(16*denom):
        y=Interval(i*SCALE//denom,(i+1)*SCALE//denom)
        f=enclose(y)
        norm=f.norm2().hi
        max_f2=max(max_f2,norm)
        integral_upper+=f.re.hi+2*norm
    print("Integral of Re(F)+2|F|^2 on [0,16], upper endpoint")
    print(f"    {integral_upper}/{denom*SCALE}")
    print("Supremum of |F|^2 on [0,16], upper endpoint")
    print(f"    {max_f2}/{SCALE}")
    assert 100*integral_upper < -9*denom*SCALE
    assert 25*max_f2 < SCALE
    print("Both rational tests passed: integral < -9/100 and |F| < 1/5.")


if __name__=="__main__":
    main()

