"""Finite numerical checks of twist conventions, symmetries and full band formula."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
import numpy as np
from math import pi


def sites(m, alpha, beta, x, y, theta):
    L = 2*m
    H = np.zeros((L*L, L*L), dtype=complex)
    for i in range(L):
        for j in range(L):
            u = i*L+j
            px = alpha/L + (-1)**j*x + (-1)**(i+j)*theta + pi*(i % 2)*(j % 2)
            py = beta/L + (-1)**i*y + pi/2*(i % 2)
            H[u, ((i+1) % L)*L+j] = np.exp(1j*px)
            H[u, i*L+(j+1) % L] = np.exp(1j*py)
    return np.linalg.eigvalsh(H+H.conj().T)


def bands(m, alpha, beta, x, y, theta):
    k = 2*pi*np.arange(m)
    sx = np.sin((k[:, None]+alpha)/m)
    sy = np.sin((k[None, :]+beta)/m)
    dx, dy, eta = np.sin(2*np.array([x, y, theta]))
    t = 4-2*(dx*sx+dy*sy)
    b = 4*((sx-dx)**2+(sy-dy)**2+2*eta*(sx-dx)*(sy-dy))
    w = np.sqrt(t*t-b)
    hi, lo = np.sqrt(t+w), np.sqrt(b/(t+w))
    return np.sort(np.stack([-hi, -lo, lo, hi]).ravel())


def check():
    rng = np.random.default_rng(71045)
    for m in range(3, 10):
        errors = []
        for _ in range(3):
            a, b = rng.uniform(-pi, pi, 2)
            x, y, t = rng.uniform(-.035, .035, 3)
            ref = sites(m, a, b, x, y, t)
            cases = [(a, b, x, y, t), (b, a, y, x, t),
                     (a+m*pi, b, -x, y, -t), (a, b+m*pi, x, -y, -t),
                     (m*pi-a, b, x, y, t), (a, m*pi-b, x, y, t)]
            for c in cases:
                errors.append(np.max(abs(ref-bands(m, *c))))
        assert max(errors) < 1e-11
        print('L=%2d, %d full spectra, maximum discrepancy %.2e' % (2*m, len(errors), max(errors)))
        if m % 2 == 0:
            opt = pi if (m//2) % 2 == 0 else 0.
            def energy(a, b):
                return sites(m, a, b, 0., 0., 0.)[:m*m].sum()
            best = energy(opt, opt)
            assert all(best < energy(a, b) for a, b in [(opt+pi, opt), (opt, opt+pi), (.81, .42)])
    print('Numerical consistency checks only. The size-asymptotic argument is analytic.')


if __name__ == '__main__':
    check()
