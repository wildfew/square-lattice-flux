"""Independent ordinary-series and walk-count checks for the one-third bound."""
from fractions import Fraction as F
from math import comb, isqrt

N = 146
slopes = F("1.30170167"), F("1.30170168")


def convolution():
    # Y^3-Y=s and Y(0)=1, with Z=Y^2. Solve the coefficient of s^j.
    Y, Z = [F(1)], [F(1)]
    for j in range(1,N+3):
        a = sum(Y[h]*Y[j-h] for h in range(1,j))
        b = sum(Z[h]*Y[j-h] for h in range(1,j))
        Y.append(F(int(j == 1)-a-b,2))
        Z.append(2*Y[-1]+a)
    return Y,Z


def cores(j):
    # Fix the first step east. Scan each horizontal strip between vertical
    # crossings to integrate the absolute winding, including self-intersections.
    count = area = 0
    lines = [[] for _ in range(j+1)]
    def visit(x,y,p,q,n):
        nonlocal count,area
        if not n:
            if p == -1:
                return
            assert not x and not y
            count += 4
            a = 0
            for row in lines:
                level = left = 0
                for right,sign in sorted(row):
                    a += abs(level)*(right-left)
                    level += sign
                    left = right
                assert not level
            area += 4*a*a
            return
        for u,v in ((p,q),(-q,p),(q,-p)):
            if abs(x+u)+abs(y+v) > n-1:
                continue
            s = min(y,y+v)+j//2
            if v:
                lines[s].append((x,v))
            visit(x+u,y+v,u,v,n-1)
            if v:
                lines[s].pop()
    visit(1,0,1,0,j-1)
    return count,area


def walks():
    # M_j=P*u^j*(1-u^2)/(1-3u^2) = (x/j) d(u^j)/dx,
    # since x=u/(1+3u^2) and P=1/(1-4xu). Use Lagrange inversion.
    count,area,J,Q = {},{},{},{}
    P = {0:1}
    for n in range(2,N+1,2):
        P[n] = sum(4*P[n-2-2*i]*(comb(2*i,i)//(i+1))*3**i for i in range(n//2))
        J[n] = comb(n,n//2)**2-P[n]
        M = {j:comb(n,(n-j)//2)*3**((n-j)//2) for j in range(4,n+1,2)}
        if n == 2:
            assert J[n] == 0
            continue
        count[n] = J[n]-sum(M[j]*count[j] for j in count)
        assert count[n] > 0
        if n <= 14:
            c,area[n] = cores(n)
            assert c == count[n]
            print("core length, count, squared area:",n,c,area[n])
        else:
            area[n] = count[n]*(n*n//16)**2
        Q[n] = sum(M[j]*area[j] for j in M)
    return J,Q


def coeff(a,g,Y,Z):
    def power(j):
        return 6**(j//2) * (g if j%2 else 1) if j>=0 else F(1,6**(-(j//2)))*(g if j%2 else 1)
    y = [power(1-i)*v/6**i for i,v in enumerate(Y)]
    z = [power(2-i)*v/6**i for i,v in enumerate(Z)]
    # Differentiate the two combinations twice.
    k = [(i+1)*(i+2)*(2*y[i+2]-a*z[i+2]/2) for i in range(N+1)]
    b = [(i+1)*(i+2)*(z[i+2]/2-a*y[i+2]) for i in range(N+1)]
    return y,z,k,b


def main():
    Y,Z = convolution()
    J,Q = walks()
    eps = F(1,10**12)
    den = 10**36
    assert F(N+1,2*N)*F(N+2,N)**4 < F(3,5)
    for a in slopes:
        for side in (0,1):
            g = F(isqrt(6*den**2)+side,den)
            y,z,k,b = coeff(a,g,Y,Z)
            assert z[N+1]*(1-F(1,N)) > 2*a*y[N+1] > 0
            assert all(b[n-1] > 0 for n in Q)
            scale = max(abs(y[N]),(N+1)*(N+2)*(2*abs(y[N+2])+abs(z[N+2])),
                        N*(N+1)*(abs(z[N+1])+2*abs(y[N+1])))
            assert 2*scale*4**N*N**4 < eps
            v = sum(comb(n,n//2)**2*k[n] for n in range(0,N+1,2))
            e = sum(comb(n,n//2)**2*b[n-1]/4 for n in range(2,N+1,2))
            assert (1 if a==slopes[1] else -1)*(v-e) > 2*eps
            assert 8*(e-eps)*10**6 > 6457 and 16*(e+eps)*10**6 < 12916
            totals = [sum(row[i] for row in (
                (Q[n]*abs(y[n])/3,Q[n]*abs(k[n]),Q[n]*b[n-1],
                 J[n]*abs(k[n]),J[n]*b[n-1]) for n in Q)) for i in range(5)]
            assert all((x+eps)*10**6 < limit for x,limit in zip(totals,(230,128,772,54,378)))
        print("Slope",a,"passed both radical endpoints and all five budgets.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
