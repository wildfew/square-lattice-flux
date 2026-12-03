"""Exact comparison of quarter-filled hopping energies on the six-square torus."""

import argparse
import json
from fractions import Fraction
from functools import lru_cache
from math import comb


def times_i(re, im, power):
    return ((re, im), (-im, re), (-re, -im), (im, -re))[power % 4]


def scaled_hoppings(h, seam):
    """Use tan(epsilon/2)=1/h, h=0 denoting epsilon=0; seam is a power of i."""
    size = 6
    d = 1 + h*h if h else 1
    edges = [[] for _ in range(size*size)]
    for x in range(size):
        for y in range(size):
            a = size*x+y
            for target, (re, im) in [
                (size*((x+1) % size)+y, ((-1)**y*d if x == 5 else d, 0)),
                (size*x+(y+1) % size, times_i(h*h-1 if h else 1, 2*h*(-1)**x,
                                              x + (seam if y == 5 else 0))),
            ]:
                edges[a].append((target, re, im))
                edges[target].append((a, re, -im))
    return d, edges


def characteristic(edges):
    """Newton identities with traces of integer Hermitian powers, low coefficient first."""
    n = len(edges)
    real = [[int(i == j) for j in range(n)] for i in range(n)]
    imag = [[0]*n for _ in range(n)]
    traces = [0]
    coeff = [1]
    for k in range(1, n+1):
        rr = [[0]*n for _ in range(n)]
        ii = [[0]*n for _ in range(n)]
        for a in range(n):
            for b, re, im in edges[a]:
                for j in range(n):
                    rr[a][j] += re*real[b][j] - im*imag[b][j]
                    ii[a][j] += re*imag[b][j] + im*real[b][j]
        real, imag = rr, ii
        if sum(imag[j][j] for j in range(n)):
            raise ArithmeticError("Non-real trace")
        traces.append(sum(real[j][j] for j in range(n)))
        numerator = -sum(coeff[k-j]*traces[j] for j in range(1, k+1))
        ck, remainder = divmod(numerator, k)
        if remainder:
            raise ArithmeticError("Non-integral characteristic coefficient")
        coeff.append(ck)
    return coeff[::-1]


def compare_magnetic_blocks(coeff, h, seam, scale):
    """Independently expand the nine Harper quartics at the specified twists."""
    if (h == 0 and seam != 0) or (h != 0 and seam != 1):
        raise ValueError("This cross-check applies only to the three tabulated configurations")
    delta = Fraction(4*h*(h*h-1), scale**2)
    three_quarters = Fraction(3, 4)
    product_poly = [1]
    for uu in (0, three_quarters, three_quarters):
        for j in range(3):
            v = (Fraction(1, 2), Fraction(1, 2), -1)[j] if h else 0
            vv = (v - delta)**2 if h else (0, three_quarters, three_quarters)[j]
            quadratic = scale**2 * (4*v*delta - 8)
            constant = 4 * scale**4 * (uu + vv)
            result = [0]*(len(product_poly) + 4)
            for i, term in enumerate(product_poly):
                result[i] += term*constant
                result[i+2] += term*quadratic
                result[i+4] += term
            product_poly = result
    if product_poly != coeff:
        raise ArithmeticError("Magnetic block spectrum differs from direct characteristic polynomial")


def isolate_energies(h, seam, precision=24):
    scale, edges = scaled_hoppings(h, seam)
    coeff = characteristic(edges)
    compare_magnetic_blocks(coeff, h, seam, scale)
    n = len(edges)
    occupancy = n // 4

    @lru_cache(None)
    def count_leq(p):
        # Count roots <= p/2^precision for the physical hopping Hamiltonian.
        # After translating the characteristic polynomial of scale*H, all roots
        # are real. Descartes' sign rule is then exact, counting multiplicity.
        top = p * scale
        q = 1 << precision
        powers = [top**j for j in range(n+1)]
        weighted = [coeff[j]*q**(n-j) for j in range(n+1)]
        signs = []
        for k in range(n, -1, -1):
            value = sum(weighted[j]*comb(j, k)*powers[j-k] for j in range(k, n+1))
            if value:
                signs.append(value > 0)
        return n - sum(a != b for a,b in zip(signs, signs[1:]))

    lower = []
    q = 1 << precision
    for rank in range(1, occupancy+1):
        left, right = -4*q-1, 4*q+1
        while right-left > 1:
            mid = (left+right)//2
            if count_leq(mid) >= rank:
                right = mid
            else:
                left = mid
        lower.append(left)
    record = {
        "h": h, "seam_power_of_i": seam, "integer_hamiltonian_scale": scale,
        "scaled_characteristic_coefficients_low_to_high": coeff,
        "physical_root_interval_denominator": q,
        "occupied_physical_root_numerators_lo_hi": [[i, i+1] for i in lower],
        "counts_leq_endpoint_lo_hi": [[count_leq(i), count_leq(i+1)] for i in lower],
    }
    bounds = Fraction(sum(lower), q*n), Fraction(sum(lower)+occupancy, q*n)
    return bounds, record


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", action="store_true", help="print the complete integer certificates")
    args = parser.parse_args()
    base, uniform_record = isolate_energies(0, 0)
    records = [uniform_record]
    if not args.json:
        print("uniform (0, 0) per-site energy in", base)
    for h in (128, 64):
        alternative, entry = isolate_energies(h, 1)
        records.append(entry)
        lo, hi = base[0]-alternative[1], base[1]-alternative[0]
        if lo <= 0:
            raise ArithmeticError("A strict gain was not certified")
        if not args.json:
            print(f"tan(epsilon/2)=1/{h}; modulated per-site energy in", alternative)
            print("strict gain per site in", (lo, hi), "approx", float(lo), float(hi))
    if args.json:
        print(json.dumps(records, indent=2))
