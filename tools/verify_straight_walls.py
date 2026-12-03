"""Outward-rounded lower bound for the grand energy of two straight quarter-flux walls."""
from fractions import Fraction
from verify_bond_impurity import CBox, Interval, SCALE, integer, real
from verify_ninth_flux import cospi, SCALE as TRIG_SCALE


def endpoint(k,n):
    v=cospi(Fraction(k,n))
    return Interval((v.lo*SCALE)//TRIG_SCALE, -((-v.hi*SCALE)//TRIG_SCALE))


def main():
    parts=128
    cells=[]
    for j in range(parts):
        left,right=endpoint(j,parts),endpoint(j+1,parts)
        c=Interval(right.lo,left.hi)
        a,b=endpoint(4*j,parts),endpoint(4*(j+1),parts)
        c4=Interval(min(a.lo,b.lo),max(a.hi,b.hi))
        # cos(4v) is monotone within this cell since parts is divisible by 4.
        cells.append((c,c4,(integer(1)-c.square()).times(16)))
    steps=64
    total=0
    for j in range(8*steps):
        y=Interval(j*SCALE//steps,(j+1)*SCALE//steps)
        y2=y.square()
        P=CBox(y2.square()-y2.times(16)-integer(12),(y*y2).times(8))
        for c,c4,weight in cells:
            p=P-CBox(c4.times(2),integer(0))
            v=CBox(c.times(2)-integer(2),y)
            u=CBox(weight,integer(0))*v*v*(p*p-real(4)).reciprocal()
            total+=2*u.re.lo-u.norm2().hi
    denom=2*steps*parts*SCALE
    print(f"Rectangle integral lower bound, angular average and 0<=y<=8: {total}/{denom}")
    assert 100*total > 13*denom
    print("Lower integral exceeds 13/100. See the manuscript for the analytic frequency tail.")


if __name__=="__main__":
    main()

