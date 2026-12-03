"""Numerical full-matrix and Harper-block audit at several occupied bands."""

from math import gcd, pi, sin

import numpy as np


def optimal_twists(q, b, a, n):
    sigma = (-1)**(q-b)
    alpha = 0 if -sigma**a == 1 else pi
    phi = 0 if -sigma**n == 1 else pi
    beta = max(((phi+2*pi*k)/q for k in range(q)), key=sin)
    return alpha, beta


def hopping_pair(q, p, a, n, alpha, beta, epsilon):
    # Put both twists on seams. The Harper routine spreads the vertical one.
    nx = q*a
    h = np.zeros((nx*n, nx*n), dtype=complex)
    dh = np.zeros_like(h)
    for x in range(nx):
        for y in range(n):
            i = x*n+y
            j = ((x+1) % nx)*n+y
            t = np.exp(1j*alpha) if x+1 == nx else 1
            h[i,j], h[j,i] = t, np.conj(t)
            j = x*n+(y+1) % n
            phase = 2*pi*p*x/q + (beta if y+1 == n else 0)
            t = np.exp(1j*(phase + epsilon*(x % q == 0)))
            h[i,j], h[j,i] = t, t.conjugate()
            if x % q == 0:
                dh[i,j], dh[j,i] = 1j*t, (1j*t).conjugate()
    return h, dh


def direct(q, p, b, a, n, alpha, beta, epsilon=0):
    h, dh = hopping_pair(q,p,a,n,alpha,beta,epsilon)
    eig, vectors = np.linalg.eigh(h)
    count = b*a*n
    occ = vectors[:,:count]
    current = np.vdot(occ, dh @ occ).real/h.shape[0]
    return eig[:count].sum()/h.shape[0], current


def band_sum(q, p, b, a, n, alpha, beta, epsilon=0):
    sites = q*a*n
    e, j = 0., 0.
    highest, next_lowest = -np.inf, np.inf
    for ka in range(a):
        u = (2*pi*ka+alpha)/a
        for kn in range(n):
            v = (2*pi*kn+beta)/n
            angles = v+2*pi*p*np.arange(q)/q
            angles[0] += epsilon
            h = np.diag(2*np.cos(angles)).astype(complex)
            h += np.diag(np.ones(q-1),1) + np.diag(np.ones(q-1),-1)
            h[-1,0] = np.exp(1j*u)
            h[0,-1] = h[-1,0].conjugate()
            eig, vec = np.linalg.eigh(h)
            e += eig[:b].sum()
            j -= 2*sin(angles[0])*np.sum(abs(vec[0,:b])**2)
            highest = max(highest, eig[b-1])
            next_lowest = min(next_lowest, eig[b])
    if highest >= next_lowest:
        raise ArithmeticError("sampled Fermi gap closed")
    return e/sites, j/sites


def check(q, p, b, a):
    sides = []
    for n in (q*a-1, q*a+1):
        if n < 3:
            continue
        alpha, beta = optimal_twists(q,b,a,n)
        e, j = band_sum(q,p,b,a,n,alpha,beta)
        d, jj = direct(q,p,b,a,n,alpha,beta)
        energy_error, current_error = abs(e-d), abs(j-jj)
        if max(energy_error,current_error) > 1.e-13:
            raise ArithmeticError("site and magnetic representations disagree")
        # Deliberately use off-grid twists as independent competitors.
        for aa in (0., .37*pi, .79*pi, pi):
            for bb in (.11*pi/q, .53*pi/q, .94*pi/q):
                candidate, _ = band_sum(q,p,b,a,n,aa,bb)
                if candidate < e-2.e-13:
                    raise ArithmeticError("a sampled twist beats the asserted optimum")
        eps = -q*j/(2*b)
        trial, _ = direct(q,p,b,a,n,alpha,beta,eps)
        guaranteed = q*j*j/(4*b)
        if d-trial < guaranteed-2.e-13:
            raise ArithmeticError("site-basis energies violate the variational gain")
        sides.append((n,j,d-trial,energy_error,current_error))
    return sides


def main():
    print("Every row compares both admissible adjacent circumferences. Values shown "
          "are for the one with larger sampled |current|.")
    print("p/q   b  a  Ly       current/site       direct gain/site")
    max_e, max_j, checks = 0., 0., 0
    for q in range(3,10):
        for p in range(1,(q+1)//2):
            if gcd(p,q) != 1:
                continue
            for b in range(1,q):
                if 2*b == q:
                    continue
                for a in ((1,2) if (q,p,b) in ((5,2,2),(6,1,4),(7,2,3)) else (1,)):
                    rows = check(q,p,b,a)
                    for _, _, _, e, j in rows:
                        max_e, max_j = max(max_e,e), max(max_j,j)
                    n, current, gain, _, _ = max(rows, key=lambda row: abs(row[1]))
                    if gain <= 0 or abs(current) < 3.e-10:
                        raise ArithmeticError("sampled pair does not resolve an instability")
                    checks += len(rows)
                    print(f"{p}/{q}  {b:2d} {a:2d} {n:3d}   {current:+.8e}   {gain:.8e}")
    print(f"{checks} torus/filling comparisons; maximum representation mismatch:")
    print(f"energy/site {max_e:.3e}; current/site {max_j:.3e}")


if __name__ == "__main__":
    main()
