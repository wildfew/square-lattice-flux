"""Certified two-sided canonical line tension from eight-site Sturm counts."""
from fractions import Fraction
from math import isqrt
from verify_ninth_flux import cospi, SCALE as TRIG_SCALE

N = 16384
D = 2**36


def integer_potential(k):
    # 2 cos(2*pi*k/N), replaced by a dyadic number with a certified error <= 1/D.
    k %= N
    if 2*k > N:
        k=N-k
    return COS[k]


def below(q, squared_bonds, j):
    # Inertia at physical test point (j+1/2)/D. All principal minors are odd.
    prev,cur,count=1, 2*q[0]-2*j-1, 0
    if cur<0:
        count=1
    for value,bond in zip(q[1:], squared_bonds):
        new=(2*value-2*j-1)*cur-(4*D**2*bond)*prev
        count += (new<0)!=(cur<0)
        prev,cur=cur,new
    return count


def rounded_roots(q, squared_bonds):
    # Return approximating values z/D within 1/(2D) for this rounded matrix.
    # The two bounds bracket every root because |lambda|<=4+1/D.
    e=[]
    for k in range(1,len(q)+1):
        lo,hi=-4*D-4,4*D+4
        while hi-lo>1:
            mid=(lo+hi)//2
            if below(q,squared_bonds,mid)<k: lo=mid
            else: hi=mid
        e.append(hi)
    return e


def main():
    global COS
    COS=[]
    for k in range(N//2+1):
        x=cospi(Fraction(2*k,N))
        v=(2*D*x.lo+TRIG_SCALE//2)//TRIG_SCALE
        assert max(abs(2*D*x.lo-v*TRIG_SCALE), abs(2*D*x.hi-v*TRIG_SCALE))<=TRIG_SCALE
        COS.append(v)
    vals=[]
    uniform_sum=0
    cache_energies={}
    for j in range(N):
        a=integer_potential(j)
        b=integer_potential(j+N//4)
        c=integer_potential(j+N//2)
        d=integer_potential(j+3*N//4)
        # Exchange b and d by reflection when applicable for the full 8-cycle.
        # Cached only for identical tridiagonal input tuples.
        key=(a,b,c,d)
        if key not in cache_energies:
            cache_energies[key]=rounded_roots((a,b,c,d,a),(2,1,1,2))+rounded_roots((b,c,d),(1,1))
        vals.extend(cache_energies[key])
        x=integer_potential(4*j)   # 2 cos(4v), error <=1/D
        for u in [-2,2]:
            # Root -sqrt(4+sqrt(12+2cos(4v)+u)).
            # Only integer square roots are used. Each sqrt argument exceeds one.
            inner=isqrt(((12+u)*D+x)*D)
            outer=isqrt((4*D+inner)*D)
            uniform_sum-=outer
    vals.sort()
    assert (-2*D+3 < vals[2*N-1] <= vals[2*N] < -9*D//5-3)
    # Weyl and root-bin error: at most 1.5/D per wall level.
    # The nesting of two integer square roots and trig input costs <=3/D per uniform level.
    # Both sectors have exactly 2N selected levels.
    mean=Fraction(sum(vals[:2*N])-uniform_sum,D*N)
    error=Fraction(9,D)
    # Both grand traces are 16-semiconcave, uniformly in the chemical potential.
    # Mean minus mesh is in [-16*h^2/12,16*h^2/24] for each trace.
    error+=2*Fraction(44,7*N)**2
    low,high=(mean-error)/2,(mean+error)/2
    print(f"angular grid size {N}, denominator {D}")
    print(f"certified lower and upper bounds on one-wall tension: {low} , {high}")
    assert Fraction(4843735,10**8)<low<high<Fraction(4843767,10**8)
    print("One-wall canonical tension is strictly between 0.04843735 and 0.04843767.")


if __name__=="__main__":
    main()

