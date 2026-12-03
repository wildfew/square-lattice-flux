"""Certified positivity of the infinite-plane quarter-flux orbital Hessian.

All spectral coefficients, magnetic walks, and final interpolation bounds are
evaluated with integer or rational arithmetic. No eigensolver or FFT is used.
"""
from fractions import Fraction as F
from math import isqrt
from verify_ninth_flux import Box, ONE, Z, SCALE, cospi

ORDER = 32
COEFF = 2**215
GRID = 64
TRIG = 10**12
KERNEL = 10**13


def sqrt_box(x):
    return Box(isqrt(x.lo*SCALE), isqrt(x.hi*SCALE)+1)


def sqrt_series(x):
    b = [sqrt_box(x[0])]
    for n in range(1, len(x)):
        s = sum((b[i]*b[n-i] for i in range(1, n)), Z)
        b.append((x[n]-s).positive_div(b[0].scaled(2)))
    return b


def divide_series(x, y):
    v = []
    for n in range(len(x)):
        s = sum((y[i]*v[n-i] for i in range(1,n+1)), Z)
        v.append((x[n]-s).positive_div(y[0]))
    return v


def dyadic(x):
    value = ((x.lo+x.hi)*COEFF)//(2*SCALE)
    assert max(abs(value*SCALE-x.lo*COEFF),abs(value*SCALE-x.hi*COEFF)) <= 2*SCALE
    return value


def odd_projector():
    """Return integer coefficients of -[H F(W)+(H^3-4H)G(W)]/4."""
    unit = [ONE]+[Z]*ORDER
    s = sqrt_series([ONE.scaled(12), ONE]+[Z]*(ORDER-1))
    outer = sqrt_series([s[0]+ONE.scaled(4)]+s[1:])
    f = divide_series(unit, outer)
    g = divide_series(f, s)
    d = 4*ORDER+3
    coeff = [0]*(d+1)
    power = [1]
    for n in range(ORDER+1):
        fn, gn = dyadic(f[n]), dyadic(g[n])
        for degree, value in enumerate(power):
            coeff[degree+1] += (-fn+4*gn)*value
            coeff[degree+3] -= gn*value
        nxt = [0]*(len(power)+4)
        for k,v in enumerate(power):
            nxt[k] += 4*v
            nxt[k+2] -= 8*v
            nxt[k+4] += v
        power = nxt
    return coeff, 4*COEFF


def walk_table(d):
    """Positive-quadrant columns of H^n. Reflections conjugate the entries."""
    # The power only contributes when two walks reach the marked edges.
    limit = d//2+2
    saved = {(x,y): [] for x in range(limit+1) for y in range(limit+1-x)}
    re, im = {(0,0):1}, {}
    for n in range(d):
        for (x,y),row in saved.items():
            if x+y<=n and (n-x-y)%2==0:
                row.append((n, re.get((x,y),0), im.get((x,y),0)))
        if n+1 == d: break
        nr, ni = {}, {}
        for x in range(n+2):
            phase=x%4
            for y in range((n+1-x)%2,n+2-x,2):
                xp,xm,yp,ym=(x+1,y),(abs(x-1),y),(x,y+1),(x,abs(y-1))
                hr=re.get(xp,0)+re.get(xm,0)
                hi=im.get(xp,0)+(1 if x else -1)*im.get(xm,0)
                up,down=re.get(yp,0),re.get(ym,0)
                ui,di=im.get(yp,0),(1 if y else -1)*im.get(ym,0)
                if phase==0: vr,vi=up+down,ui+di
                elif phase==1: vr,vi=-ui+di,up-down
                elif phase==2: vr,vi=-up-down,-ui-di
                else: vr,vi=ui-di,-up+down
                if hr+vr: nr[x,y]=hr+vr
                if hi+vi: ni[x,y]=hi+vi
        re,im=nr,ni
    return saved


def contract(a, b, coeff, phase, conjugate_b=False):
    """Real part of i^x times a Hankel contraction of magnetic walks."""
    high=len(coeff)-1
    total=0
    for n, ar, ai in a:
        if not (ar or ai): continue
        if phase==0: u,v=ar,ai
        elif phase==1: u,v=-ai,ar
        elif phase==2: u,v=-ar,-ai
        else: u,v=ai,-ar
        if conjugate_b: v=-v
        for m,br,bi in b:
            k=n+m+1
            if k>high: break
            total+=coeff[k]*(u*br+v*bi)
    return total


def physical_kernel(coeff, denom):
    d=len(coeff)-1
    cols=walk_table(d)
    # K_yy(x,y) for x>0 has no diamagnetic contact term.
    # Divide its symbol by 2-2*cos(k_x) using finite second differences.
    result={}
    for y in range(d//2+1):
        slope=cur=0
        for x in range(d//2+1,0,-1):
            if x+y>d//2: continue
            mid=cols[x,y]
            h=2*(contract(mid,mid,coeff,x%4)-
                 contract(cols[x,y+1],cols[x,abs(y-1)],coeff,x%4,conjugate_b=(y==0)))
            slope-=h
            cur+=slope
            result[x-1,y]=cur
    # The rows above omit x+y>floor(d/2). The offsite term at y=0 also
    # has distance 2x+2 for its shifted pair, so the same cutoff applies.
    return result


def lower_symbol(kernel, denom):
    # Round Fourier weights into fixed-point integers. Retain the total error.
    weights = {}
    rounding = F(0)
    for (x,y),w in kernel.items():
        w*= (2 if x else 1)*(2 if y else 1)
        a=(w*KERNEL)//denom
        rounding+=F(abs(a*denom-w*KERNEL),denom*KERNEL)
        if a: weights[x,y]=a
    maxfreq=max(max(x,y) for x,y in weights)
    def cosine(j):
        j=j%(2*GRID)
        v=cospi(F(min(j,2*GRID-j),GRID))
        t=max(-TRIG,min(TRIG,((v.lo+v.hi)*TRIG)//(2*SCALE)))
        assert v.hi*TRIG-t*SCALE<=2*SCALE and t*SCALE-v.lo*TRIG<=2*SCALE
        assert abs(t)<=TRIG
        return t
    trig=[cosine(j) for j in range(2*GRID)]
    nodes=[[trig[(j*x)%(2*GRID)] for x in range(maxfreq+1)] for j in range(GRID+1)]
    rows=[]
    for row in nodes:
        partial=[0]*(maxfreq+1)
        for (x,y),w in weights.items():
            partial[y]+=row[x]*w
        rows.append(partial)
    minimum=min(sum(a*b for a,b in zip(row,node)) for row in rows for node in nodes)
    grid=F(minimum,KERNEL*TRIG**2)
    norm=F(sum(abs(w) for w in weights.values()),KERNEL)
    moment=F(sum((x*x+y*y)*abs(w) for (x,y),w in weights.items()),KERNEL)
    interpolation=F(22,7)**2*moment/(8*GRID**2)
    estimate=grid-4*norm/TRIG-interpolation-rounding
    return grid,interpolation,rounding,estimate


def tail_bound():
    # Each positive n contributes <= 5/4 (4n+4)^2 (100+6720n)(2/5)^n.
    n=ORDER+1
    first=F(5,4)*(4*n+4)**2*(100+6720*n)*F(2,5)**n
    assert F(2,5)*(F(n+1,n))**3 < F(1,2)
    truncation=2*first
    # Each coefficient approximation of F and G has error <=2/COEFF.
    arithmetic=sum(F(5,4)*(4*j+4)**2*(100+6720*j)*4**j*4/COEFF
                   for j in range(ORDER+1))
    return truncation,arithmetic


if __name__=="__main__":
    poly,denom=odd_projector()
    kernel=physical_kernel(poly,denom)
    grid,mesh,rounding,polynomial=lower_symbol(kernel,denom)
    tail,coeff_error=tail_bound()
    lower=polynomial-tail-coeff_error
    print("exact-rational checks; order",ORDER,"angle intervals per axis",GRID)
    for title,value in [("minimum on rounded cosine grid",grid),("interpolation cost",mesh),
                        ("kernel rounding cost",rounding),("spectral tail allowance",tail),
                        ("coefficient rounding allowance",coeff_error),("final lower bound",lower)]:
        print(title, f"{float(value):.12g}")
    assert lower > F(1,200), "Continuum Hessian certificate did not reach 1/200"
    print("Certified: transverse bulk energy Hessian per squared plaquette variation > 1/200.")

