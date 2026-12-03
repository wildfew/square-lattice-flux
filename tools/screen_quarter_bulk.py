"""Optional searches for bulk competitors and negative stiffness. NumPy required."""
from math import gcd, pi

import numpy as np


def angle_grid(n, offset):
    k = 2*pi*(np.arange(n)+offset)/n
    u, v = np.meshgrid(k, k)
    return u.ravel(), v.ravel()


def harper_spectrum(column_phases, angle_x, angle_y):
    q = len(column_phases)
    n = np.arange(q)
    h = np.zeros((len(angle_x), q, q), complex)
    h[:, n, n] = 2*np.cos(angle_y[:, None]+column_phases)
    for i in n:
        phase = np.exp(1j*angle_x) if i+1 == q else 1
        h[:, i, (i+1) % q] += phase
        h[:, (i+1) % q, i] += np.conj(phase)
    return np.sort(np.linalg.eigvalsh(h).ravel())


def common_tangent():
    u, v = angle_grid(18, .317)
    vals = harper_spectrum(np.arange(4)*pi/2, u, v/4)
    reference = vals[:len(vals)//4].sum()/len(vals)
    lower = (-np.inf, None)
    upper = (np.inf, None)
    quarter_cost = (np.inf, None)
    for q in range(1, 20):
        for p in ((0,) if q == 1 else range(1, q//2+1)):
            if gcd(p, q) != 1:
                continue
            # At coprime flux p/q the uniform-field spectrum repeats in v with period 2π/q.
            values = harper_spectrum(np.arange(q)*2*pi*p/q, u, v/q)
            energy = np.r_[0., np.cumsum(values)]/len(values)
            density = np.linspace(0, 1, len(values)+1)
            if (p,q) != (1,4):
                quarter_cost = min(quarter_cost, (energy[len(values)//4]-reference, (p,q)))
            for left in (True, False):
                mask = density < .25-1e-8 if left else density > .25+1e-8
                slopes = (energy[mask]-reference)/(density[mask]-.25)
                idx = slopes.argmax() if left else slopes.argmin()
                val = (slopes[idx], (p, q, density[mask][idx]))
                if left and val[0] > lower[0]:
                    lower = val
                if not left and val[0] < upper[0]:
                    upper = val
    print("Uniform rational-flux phase mixtures, q <= 19, 18x18 twists")
    print(f"Sampled supporting interval [{lower[0]:.9f}, {upper[0]:.9f}]")
    print(f"Endpoints touched by (p,q,density) = {lower[1]}, {upper[1]}")
    print(f"Smallest non-reference quarter-filled excess {quarter_cost[0]:.9f} at {quarter_cost[1]}")


def opposite_flux_domains():
    u, v = angle_grid(32, .29)

    def occupied_mean(column_phases):
        vals = harper_spectrum(column_phases, u, v)
        return vals[:len(vals)//4].sum()/len(vals)

    ref = occupied_mean(np.arange(4)*pi/2)
    print("Equal-width domains of opposite quarter flux at 32x32 twists")
    print("width  energy cost/site   width times cost")
    for width in (1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 18, 20):
        signs = np.r_[np.ones(width), -np.ones(width)]
        column_phases = pi/2*np.r_[0, np.cumsum(signs[:-1])]
        cost = occupied_mean(column_phases)-ref
        print(f"{width:5d}  {cost:.9f}       {width*cost:.9f}")


def static_response(mesh):
    a, b = angle_grid(mesh, .213)
    a /= 4
    sites = np.arange(4)
    phi = pi/2*sites

    def magnetic_bands(k, l):
        h = np.zeros((len(k), 4, 4), complex)
        h[:, sites, sites] = 2*np.cos(l[:, None]+phi)
        for i in sites:
            h[:, i, (i+1) % 4] += np.exp(1j*k)
            h[:, (i+1) % 4, i] += np.exp(-1j*k)
        return np.linalg.eigh(h)

    vals, vecs = magnetic_bands(a, b)
    occupied = vecs[:, :, 0]
    dia = -np.mean(np.sum(2*np.cos(b[:, None]+phi)*abs(occupied)**2, axis=1))/4

    def hessian(qx, qy):
        response = dia
        for sign in (-1, 1):
            dx, dy = sign*qx, sign*qy
            spectrum, states = magnetic_bands(a+dx, b+dy)
            current = -2*np.sin(b[:, None]+dy/2+phi)*occupied
            elements = np.einsum('ki,kij->kj', current, np.conj(states[:, :, 1:]))
            response += np.mean(np.sum(abs(elements)**2/(vals[:, 0, None]-spectrum[:, 1:]), axis=1))/4
        return response

    modes = [(hessian(pi*i/16, pi*j/16)/(2*np.sin(pi*i/32))**2, i, j)
             for i in range(1, 17) for j in range(17)]
    smallest, i, j = min(modes)
    print(f"{mesh}x{mesh} magnetic k grid, 16x17 nonzero probe momenta")
    print(f"Minimum plaquette curvature {smallest:.10f} at ({i}pi/16,{j}pi/16)")
    print(f"Kyy(0,0) = {hessian(0,0):+.3e}, Kyy(pi,0) = {hessian(pi,0):.10f}")
    print(f"Kyy(.03,0)/.03^2 = {hessian(.03,0)/.03**2:.9f}")


if __name__ == '__main__':
    common_tangent()
    opposite_flux_domains()
    static_response(40)
    static_response(56)
