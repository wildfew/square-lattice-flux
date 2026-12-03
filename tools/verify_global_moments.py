"""Exact spectral envelopes and signed lattice-walk coefficients for the quarter-filled torus."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb


def bernstein_positive(power):
    """Certify P>=0 on [0,1] by rational de Casteljau bisection."""
    n = len(power)-1
    coefficients = [sum(power[i]*F(comb(k,i),comb(n,i)) for i in range(k+1))
                    for k in range(n+1)]

    def check(row, depth):
        if min(row) >= 0:
            return depth
        if min(row[0],row[-1]) < 0 or depth == 24:
            raise ValueError(f"Uncertified polynomial at subdivision depth {depth}")
        left, right = [row[0]], [row[-1]]
        while len(row) > 1:
            row = [(a+b)/2 for a,b in zip(row,row[1:])]
            left.append(row[0]); right.append(row[-1])
        return max(check(left,depth+1), check(right[::-1],depth+1))

    return check(coefficients,0)


def pair_envelope(poly, top, bottom):
    p = list(poly)
    p[0] += bottom
    bottom_depth = bernstein_positive(p)
    p[0] += top-bottom
    p[1] -= 2
    top_depth = bernstein_positive(p)
    return max(top_depth,bottom_depth)


def conv(a,b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return out


def uniform_reference():
    # p((cos u+cos v)/2) lies below the magnitude of the per-site band energy.
    coeff = [F(x,10**6) for x in (683007,26409,-2710,500,-109)]
    # Substitute T=2y-1 for the Bernstein interval y in [0,1].
    p = [sum(coeff[i]*comb(i,j)*2**j*(-1)**(i-j) for i in range(j,len(coeff)))
         for j in range(len(coeff))]
    bernstein_positive(p)
    b = [16*v for v in conv(p,p)]
    b[0] -= 4
    bernstein_positive(b)
    rem = [-v for v in conv(b,b)]
    rem[0] += 8; rem[1] += 8
    bernstein_positive(rem)
    lower = coeff[0]+coeff[2]/4+9*coeff[4]/64
    assert lower > F("0.68231")
    return lower


def continuous_envelopes():
    # y is a singular value divided by 4, hence the occupied objective is 2y.
    c0 = F("0.545445")
    w, z = F("0.00050113"), F("0.079398")
    top, bottom, lin = F("1.27718"),F("0.34514"),F("-0.00579083")
    p = [F(0)]*49
    p[0] = -w*(144+96*c0)*F(7,2)
    p[2] = 16*lin
    p[4] = w*(144+96*c0)*32
    p[6] = -4096*w
    p[48] = z
    depth = pair_envelope(p,top,bottom)
    bound = (top+bottom)/2+4*lin+w*(-208+48*c0*c0)+z*F(comb(48,24),4**24)**2
    assert bound < F("0.692")
    # A low-degree envelope retaining the two flux observables.
    top, bottom = F("1.20981"), F("0.23719")
    lin, ccoef, dcoef = F("-0.01286618"),F("0.03108423"),F("-0.01101860")
    p = [F(0)]*7
    # C=(s^4-28)/8 and D=(s^6-232-144C)/24.
    p[0] = -F(7,2)*ccoef+F(272,24)*dcoef
    p[2] = 16*lin
    p[4] = 32*(ccoef-6*dcoef)
    p[6] = F(4096,24)*dcoef
    depth2 = pair_envelope(p,top,bottom)
    intercept = (top+bottom)/2+4*lin
    return bound, intercept, ccoef, dcoef, (depth,depth2)


def normalize(points):
    if not points:
        return ()
    x = min(i for i,j in points)
    y = min(j for i,j in points)
    return tuple(sorted((i-x,j-y) for i,j in points))


@lru_cache(None)
def canonical(shape):
    return min(normalize([(a*(j if sw else i),b*(i if sw else j)) for i,j in shape])
               for a,b,sw in product((-1,1),(-1,1),(False,True)))


@lru_cache(None)
def pairing_length(shape):
    if not shape:
        return 0
    p,*other = shape
    return min(abs(p[0]-q[0])+abs(p[1]-q[1])
               +pairing_length(tuple(x for x in other if x!=q)) for q in other)


def walk_table(length, quarter=True):
    """Count closed oriented walks, face windings, and the sign at quarter flux."""
    table = Counter()
    absolute_area = walks = 0

    def visit(x,y,winding,remaining):
        nonlocal absolute_area,walks
        if abs(x)+abs(y) > remaining:
            return
        if remaining == 0:
            walks += 1
            absolute_area += sum(abs(v) for v in winding.values())
            area = sum(winding.values())
            if not quarter or area % 2 == 0:
                odd = [k for k,w in winding.items() if w%2]
                table[canonical(normalize(odd))] += 1 if not quarter or area%4==0 else -1
            return
        visit(x+1,y,winding,remaining-1)
        visit(x-1,y,winding,remaining-1)
        for dy in (1,-1):
            change = dy if x>=0 else -dy
            keys = [(xx,y+min(dy,0)) for xx in range(min(0,x),max(0,x))]
            for key in keys:
                winding[key]=winding.get(key,0)+change
            visit(x,y+dy,winding,remaining-1)
            for key in keys:
                winding[key]=winding.get(key,0)-change
                if winding[key]==0: del winding[key]

    visit(0,0,{},length)
    assert walks==comb(length,length//2)**2
    return table,absolute_area


def domain_envelope():
    coeff = [F(x) for x in ("0.0278425685","-1.38347478","18.5803042",
                              "-34.7482948","19.8885817")]
    top,bottom = F("0.974086"),F("0.000002")
    p=[F(0)]*11
    for k,num in enumerate(coeff,1):
        p[2*k]=num
    depth=pair_envelope(p,top,bottom)
    table=Counter(); angular=F(0)
    for k,num in enumerate(coeff,1):
        moments,absolute_area=walk_table(2*k)
        scale=num/16**k
        for key,val in moments.items():
            table[key]+=scale*val
        angular+=abs(scale)*absolute_area
    baseline=(top+bottom)/2+sum(table.values())
    edge=canonical(((0,0),(1,0)))
    slope=-2*table[edge]
    for key,num in table.items():
        if key and key!=edge and num<0:
            slope-=2*num*pairing_length(key)
    assert slope < -F("0.022")
    assert baseline + F("0.006")*slope < F("0.68231")
    return baseline,slope,angular,depth


def real_flux_envelope():
    # The real (0 or pi on each plaquette) sector. All coefficients are exact.
    coeff = [F(x) for x in ("0.10081437","-3.47132865","34.46242141",
                              "-80.37425512","77.59748764","-27.26457349")]
    top,bottom = F("0.94946"),F("0.00001")
    p = [F(0)]*13
    for k,val in enumerate(coeff,1):
        p[2*k] = val
    depth = pair_envelope(p,top,bottom)
    table = Counter()
    angular = F(0)
    for k,val in enumerate(coeff,1):
        counts,area = walk_table(2*k,quarter=False)
        for key,count in counts.items():
            table[key] += val*count/16**k
        angular += abs(val)*area/16**k

    constant = (top+bottom)/2+table.pop(())
    terms = Counter()
    rod = tuple((0,i) for i in range(5))
    constant += abs(table.pop(rod))
    for key,val in table.items():
        shapes = {normalize([(a*(j if sw else i),b*(i if sw else j)) for i,j in key])
                  for a,b,sw in product((-1,1),(-1,1),(False,True))}
        for shape in shapes:
            positions_x=4-max(i for i,j in shape)
            positions_y=4-max(j for i,j in shape)
            assert positions_x>0 and positions_y>0
            for i,j in product(range(positions_x),range(positions_y)):
                mask=sum(1<<(4*(i+x)+j+y) for x,y in shape)
                terms[mask] += val/(len(shapes)*positions_x*positions_y)
    # Exact Walsh–Hadamard transform evaluates every local plaquette pattern.
    from math import lcm
    denominator=lcm(*(v.denominator for v in terms.values()))
    arr=[0]*(2**16)
    for mask,val in terms.items():
        arr[mask]=int(val*denominator)
    length=1
    while length<len(arr):
        for start in range(0,len(arr),2*length):
            for i in range(start,start+length):
                a,b=arr[i],arr[i+length]
                arr[i],arr[i+length]=a+b,a-b
        length*=2
    bound=constant+F(max(arr),denominator)
    assert bound < F("0.6801")
    return bound,angular,depth


if __name__=="__main__":
    ref=uniform_reference()
    u,h,c,d,depths=continuous_envelopes()
    print("Uniform reference |e| >=",ref, ">",0.68231)
    print("Unrestricted |e| upper bound:",float(u),"< 0.692; Bernstein depths",depths)
    print("Correlated-flux envelope:",h,"+",c,"C +",d,"D")
    a,b,h,depth=domain_envelope()
    print("Wall envelope constants A, -B, H (rational):",a,b,h)
    print("Decimal diagnostics:",float(a),float(b),float(h),"; Bernstein depth",depth)
    print("A - .006 B <",float(ref), "verified by exact comparison.")
    real,lip,depth=real_flux_envelope()
    print("Real-flux envelope (intercept, angular slope):",real,lip)
    print("Decimal diagnostics:",float(real),float(lip),"; Bernstein depth",depth)

