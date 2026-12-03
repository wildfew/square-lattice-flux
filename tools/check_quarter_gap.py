"""Numerical replay of the alternating-column stiffness and optimum (stdlib only)."""
from decimal import Decimal, localcontext
from math import cos, fsum, pi, sin, sqrt

from check_square_rate import atan_inverse


def bulk_stiffness(n):
    def curvature(u, t):
        s = sin(t)
        w = sqrt(14 + 2 * cos(u) - 4 * s * s)
        q = 4 + w
        q1 = -2 * s - 4 * s / w
        q2 = -4 * (1 - s * s) / w - 16 * s * s / w**3
        return (q1*q1 / (4*q) - q2 / 2) / sqrt(q)

    angles = [2*pi*i/n for i in range(n)]
    return fsum(curvature(u, t) for u in angles for t in angles)/(4*n*n)


def cosine_decimal(x):
    term = value = Decimal(1)
    for n in range(1, 10000):
        term *= -x*x/((2*n)*(2*n-1))
        updated = value + term
        if updated == value:
            return value
        value = updated
    raise ArithmeticError("Cosine series failed to converge")


def fixed_twist_diagnostic(m, digits, both=False):
    with localcontext() as ctx:
        ctx.prec = digits
        pi_d = 16*atan_inverse(5) - 4*atan_inverse(239)

        def cosine_node(k):
            k %= 4*m
            return cosine_decimal(pi_d * min(k, 4*m-k) / (2*m))

        def nodes(twist):
            sines = [cosine_node(m-4*l-twist) for l in range(m)]
            if both:
                return [(s+t, 2-(s+t)**2, 16-4*(s*s+t*t)) for s in sines for t in sines]
            centers = [14 + 2*cosine_node(4*k) for k in range(m)]
            return [(s, 1-s*s, center-4*s*s) for center in centers for s in sines]

        def energy_jet(grid, d):
            e = b = k = Decimal(0)
            for s, c, w in grid:
                root = (w-8*s*d-4*c*d*d).sqrt()
                q = 4-2*s*d+root
                z = -q.sqrt()
                q1 = -2*s-4*(s+c*d)/root
                q2 = -4*c/root-16*(s+c*d)**2/root**3
                e += z
                b += q1/(2*z)
                k -= (q1*q1/(4*q)-q2/2)/z
            return tuple(x/(4*m*m) for x in (e, b, k))

        ref = energy_jet(nodes(0), Decimal(0))[0]
        grid = nodes(1)
        base, b, k = energy_jet(grid, Decimal(0))
        d = -b/k
        for _ in range(8):
            e, slope, curvature = energy_jet(grid, d)
            if abs(slope) < Decimal(10)**(-digits+8):
                break
            d -= slope/curvature
        else:
            raise ArithmeticError("Newton minimizer did not converge")
        if not (-1 < d < 1 and e < ref < base):
            raise ArithmeticError("Interior descent check failed")
        return (ref-e)/(base-ref), d, -d/(2*b), (ref-e)


def stationary_cell(m):
    """Check both stationarity equations at the symmetric twists on small tori."""
    sines = [sin((2*pi*i+pi/2)/m) for i in range(m)]
    nodes = [(s+t, 2-(s+t)**2, s*t, 16-4*(s*s+t*t)) for s in sines for t in sines]
    unshifted = [sin(2*pi*i/m) for i in range(m)]
    ref = -fsum(sqrt(4+sqrt(16-4*(s*s+t*t))) for s in unshifted for t in unshifted)/(4*m*m)
    d = eta = 0.
    for _ in range(12):
        energy = gx = gy = hxx = hxy = hyy = 0.
        for a, c, product, w in nodes:
            paired = product-a*d+d*d
            root = sqrt(w-8*a*d-4*c*d*d-8*eta*paired)
            q = 4-2*a*d+root
            z = -sqrt(q)
            wx = -8*a-8*c*d+8*eta*(a-2*d)
            wy = -8*paired
            qx = -2*a+wx/(2*root)
            qy = wy/(2*root)
            wxx, wxy = -8*c-16*eta, 8*(a-2*d)

            def second(ui, uj, qi, qj, wij):
                qij = wij/(2*root)-ui*uj/(4*root**3)
                return (qij/2-qi*qj/(4*q))/z

            energy += z
            gx += qx/(2*z)
            gy += qy/(2*z)
            hxx += second(wx, wx, qx, qx, wxx)
            hxy += second(wx, wy, qx, qy, wxy)
            hyy += second(wy, wy, qy, qy, 0)
        if max(abs(gx), abs(gy))/(4*m*m) < 2e-15:
            return 4*m*m*ref-energy, d, eta
        det = hxx*hyy-hxy*hxy
        if hxx <= 0 or det <= 0:
            raise ArithmeticError("Expected a positive cell Hessian")
        d -= (hyy*gx-hxy*gy)/det
        eta -= (hxx*gy-hxy*gx)/det
    raise ArithmeticError("Cell stationarity equations did not converge")


if __name__ == '__main__':
    stiffness = bulk_stiffness(128)
    if abs(stiffness-bulk_stiffness(64)) > 1e-13:
        raise ArithmeticError("Stiffness quadratures disagree")
    print(f"Bulk d-stiffness = {stiffness:.12f}")
    print(f"Limiting optimized gain / twist cost = {2*sqrt(6)/(pi*8*stiffness)-1:.12f}")
    print(f"Limiting -d / j = {1/(2*stiffness):.12f}")
    print("side   gain / twist cost   optimum d at (0,pi/2)    -d / j")
    for m in (3, 5, 9, 15, 25, 41, 63):
        result = fixed_twist_diagnostic(m, m+40)
        replay = fixed_twist_diagnostic(m, m+52)
        if any(abs(x/y-1) > Decimal('1e-12') for x, y in zip(result, replay)):
            raise ArithmeticError("Precision replay disagreed")
        gain_ratio, amplitude, scaled_amplitude, gain = replay
        print(f"{2*m:4d}   {gain_ratio:17.10f}   {amplitude:+19.8E}   {scaled_amplitude:11.8f}")

    print("side   two-direction gain / one-direction gain at the respective best limiting twists")
    for m in (3, 5, 9, 15, 25, 41, 63):
        one = fixed_twist_diagnostic(m, m+52)[3]
        two = fixed_twist_diagnostic(m, m+52, both=True)[3]
        two_again = fixed_twist_diagnostic(m, m+40, both=True)[3]
        if abs(two/two_again-1) > Decimal('1e-12'):
            raise ArithmeticError("Two-mode precision replay disagreed")
        print(f"{2*m:4d}   {two/one:17.10f}")

    print("side   stationary cell total gain      stripe d      checkerboard eta")
    for m in (3, 5, 7):
        gain, d, eta = stationary_cell(m)
        print(f"{2*m:4d}   {gain:23.12g}   {d:+13.6e}   {eta:+13.6e}")
