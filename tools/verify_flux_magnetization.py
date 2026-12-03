"""Two rigorous signs of the bulk magnetic derivative inside the first gap."""
from fractions import Fraction as F
from verify_bulk_stiffness import ORDER, COEFF, dyadic, sqrt_series, divide_series
from verify_ninth_flux import ONE, Z, Box


def grand_polynomial(mu, order=ORDER):
    sq=sqrt_series([ONE.scaled(12),ONE]+[Z]*(order-1))
    band=sqrt_series([sq[0]+ONE.scaled(4)]+sq[1:])
    band[0]+=Box.rational(mu)
    divided=divide_series(band,sq)
    degree=4*order+2
    coeff=[0]*(degree+1)
    power=[1]
    for n in range(order+1):
        a,b=dyadic(band[n]),dyadic(divided[n])
        for k,v in enumerate(power):
            coeff[k]+=(-a+4*b)*v
            coeff[k+2]-=b*v
        nxt=[0]*(len(power)+4)
        for k,v in enumerate(power):
            nxt[k]+=4*v
            nxt[k+2]-=8*v
            nxt[k+4]+=v
        power=nxt
    return coeff


def origin_derivatives(degree):
    # Real and imaginary parts come in conjugate pairs under either reflection.
    h={(0,0):(1,0,0,0)}
    out=[0]
    for n in range(1,degree+1):
        nxt={}
        for x in range(n+1):
            for y in range((n-x)%2,n+1-x,2):
                acc=[0,0,0,0]
                for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]:
                    xx,yy=x+dx,y+dy
                    a,b,c,d=h.get((abs(xx),abs(yy)),(0,0,0,0))
                    if xx<0 or yy<0: b,d=-b,-d
                    # derivative of exp(i*x*dy*B) times the neighbor amplitude
                    c,d=c-x*dy*b,d+x*dy*a
                    phase=(x*dy)%4
                    if phase==1:a,b,c,d=-b,a,-d,c
                    elif phase==2:a,b,c,d=-a,-b,-c,-d
                    elif phase==3:a,b,c,d=b,-a,d,-c
                    acc[0]+=a
                    acc[1]+=b
                    acc[2]+=c
                    acc[3]+=d
                nxt[x,y]=tuple(acc)
        h=nxt
        out.append(h.get((0,0),(0,0,0,0))[2])
    return out


if __name__=="__main__":
    sums=origin_derivatives(4*ORDER+2)
    # Uniform base: the complex perturbation gives ||W||<=5 on the local
    # Cauchy circle of radius 1/(8192*(4n+2)) for a unit uniform flux change.
    k=ORDER+1
    tail=F(60*8192*(8*k+12),2**k)
    assert tail < F(1,60)
    coeff_error=sum(F(60*8192*(4*n+2)*5**n,COEFF) for n in range(k))
    for mu,sign in [(F(-12,5),1),(F(-13,10),-1)]:
        center=F(sum(a*b for a,b in zip(grand_polynomial(mu),sums)),4*COEFF)
        low,high=center-tail-coeff_error,center+tail+coeff_error
        print("mu",mu,"truncated slope",float(center),"enclosure",float(low),float(high))
        assert sign*center > tail+coeff_error
    print("Opposite strict signs certify a chemical potential in the common gap with zero bulk magnetic derivative.")

