"""Floating-point checks for the fixed-filling strip-current argument."""

from math import pi, sin

import numpy as np


def twists(q, a, n):
    alpha = 0 if -(-1)**((q - 1) * a) == 1 else pi
    offset = 0 if -(-1)**((q - 1) * n) == 1 else pi
    beta = max(((offset + 2*pi*k) / q for k in range(q)), key=sin)
    return alpha, beta


def bloch_result(q, a, n, epsilon=0):
    alpha, beta = twists(q, a, n)
    levels = []
    derivative = 0.0
    for k in range(a):
        u = (alpha + 2*pi*k) / a
        for j in range(n):
            v = (beta + 2*pi*j) / n
            angles = v + 2*pi*np.arange(q)/q
            angles[0] += epsilon
            h = np.diag(2*np.cos(angles)).astype(complex)
            for x in range(q - 1):
                h[x, x+1] = h[x+1, x] = 1
            h[-1, 0], h[0, -1] = np.exp(1j*u), np.exp(-1j*u)
            vals, vec = np.linalg.eigh(h)
            levels.append(vals)
            derivative -= 2*sin(angles[0])*abs(vec[0, 0])**2
    levels = np.array(levels)
    sites = q*a*n
    if levels[:, 0].max() >= levels[:, 1].min():
        raise ArithmeticError("First band intersects the second in this diagnostic")
    return levels[:, 0].sum()/sites, derivative/sites


def real_space(q, a, n, epsilon):
    lx = q*a
    alpha, beta = twists(q, a, n)
    sites = lx*n
    h = np.zeros((sites, sites), dtype=complex)
    for x in range(lx):
        for y in range(n):
            i = x*n + y
            links = [(((x+1) % lx)*n+y, alpha if x+1 == lx else 0),
                     (x*n+(y+1) % n, 2*pi*x/q + beta/n + epsilon*(x % q == 0))]
            for j, phase in links:
                h[i, j], h[j, i] = np.exp(1j*phase), np.exp(-1j*phase)
    return np.linalg.eigvalsh(h)[:sites//q].sum()/sites


def main():
    print("q  Lx  Ly    beta/pi    current/site   predicted minimum gain/site")
    for q in (3, 4, 5, 6, 7, 8, 9):
        for a in (1, 2, 3):
            for n in (q*a - 1, q*a + 1):
                if n < 3:
                    continue
                uniform, j = bloch_result(q, a, n)
                _, beta = twists(q, a, n)
                epsilon = -q*j/2
                trial = bloch_result(q, a, n, epsilon)[0]
                predicted = q*j*j/4
                # Allow for floating-point subtraction of two close total energies.
                if uniform - trial < predicted - 5e-14:
                    raise ArithmeticError("Computed energy gain violates the variational estimate")
                if a == 1 or (q == 3 and a == 2):
                    # A separate site-basis Hamiltonian checks both energies and the sign.
                    for amp, val in ((0, uniform), (epsilon, trial)):
                        if abs(real_space(q, a, n, amp) - val) > 3e-14:
                            raise ArithmeticError("Bloch and site-basis energies disagree")
                    step = 1e-4
                    difference = (real_space(q, a, n, step)-real_space(q, a, n, -step))/(2*step)
                    if abs(difference - j) > 1.5e-8:
                        raise ArithmeticError("Site-basis finite difference disagrees with the current")
                if q == 3 and j <= 0:
                    raise ArithmeticError("Expected the explicit q=3 positive-current sign")
                print(f"{q:1d} {q*a:3d} {n:3d} {beta/pi:10.5f}  {j:+.8e}   {predicted:.8e}")


if __name__ == "__main__":
    main()
