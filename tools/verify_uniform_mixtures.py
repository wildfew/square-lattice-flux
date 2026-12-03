"""Integer certificate for a common supporting line over all uniform fluxes.

No numerical solver is used here. A candidate degree-52 polynomial is supplied
in a Chebyshev basis and checked on the whole spectral and flux intervals.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

from verify_bulk_stiffness import COEFF
from verify_flux_magnetization import grand_polynomial

ORDER = 30
A_MIN = F("1.7558798")
A_MAX = F("1.7558800")
BASE_REWARD = F("0.2433499")
# Coefficients of T_(2j)(x/4) times 10^12. The constant includes a safety margin.
ENVELOPE = [
    719029711977, 1006189479372, 401028035480, 313895524908, 386026167430,
    334322911528, 311619674297, 310099332929, 275785244563, 257338255569,
    241360274366, 213394666099, 193709774836, 173362189309, 150084218165,
    131494520355, 111670686584, 91521667287, 74759758310, 58921074769,
    44286657925, 31416864483, 19648977022, 10363274034, 4467259118,
    1357010267, 200636425,
]


def area_moments(length):
    """Store the counts for all integer signed areas as digits of one integer."""
    bits = 2 * length + 2
    offset = length**2 // 8 + length
    mask = (1 << bits) - 1
    paths = {(0, 0): 1 << (bits * offset)}
    moments = [[1]]
    for step in range(1, length + 1):
        current = {}
        radius = min(step, length - step)
        for x in range(radius + 1):
            for y in range(x - radius, radius - x + 1, 2):
                # A half-turn preserves area, so only x >= 0 needs storing.
                west = (x - 1, y) if x else (1, -y)
                horizontal = paths.get(west, 0) + paths.get((x + 1, y), 0)
                up = paths.get((x, y - 1), 0) << (bits * x)
                down = paths.get((x, y + 1), 0) >> (bits * x)
                current[x, y] = horizontal + up + down
        paths = current
        if step % 2:
            continue
        limit = step**2 // 16
        packed = paths[0, 0] >> ((offset - limit) * bits)
        raw = packed.to_bytes(((2 * limit + 1) * bits + 7) // 8, "little")
        counts = []
        for j in range(2 * limit + 1):
            chunk = raw[j * bits // 8 : ((j + 1) * bits + 7) // 8]
            counts.append((int.from_bytes(chunk, "little") >> (j * bits % 8)) & mask)
        assert sum(counts) == comb(step, step // 2)**2
        assert counts == counts[::-1]
        moments.append(counts[limit:])
    return moments


def cheb_power(coefficients):
    """Integer power coefficients of the sum of c_j T_j(x)."""
    powers = [0] * len(coefficients)
    older, previous = [1], [0, 1]
    for degree, weight in enumerate(coefficients):
        if degree == 0:
            term = older
        elif degree == 1:
            term = previous
        else:
            term = [0] + [2 * a for a in previous]
            for j, a in enumerate(older):
                term[j] -= a
            older, previous = previous, term
        if weight:
            for j, a in enumerate(term):
                powers[j] += weight * a
    return powers


def angular_trace(coefficients, moments):
    """Origin trace, as coefficients of cos(k B), for an even polynomial."""
    assert not any(coefficients[1::2])
    angular = [0] * len(moments[len(coefficients) // 2])
    for row, weight in zip(moments, coefficients[::2]):
        for k, value in enumerate(row):
            angular[k] += weight * value * (2 if k else 1)
    return angular


def certify_nonnegative(power, left, right, denominator):
    """Exact Bernstein subdivision on [left/denominator,right/denominator]."""
    degree = len(power) - 1
    shifted = [0] * (degree + 1)
    for i, coeff in enumerate(power):
        scaled = coeff * denominator**(degree - i)
        for j in range(i + 1):
            shifted[j] += scaled * comb(i, j) * left**(i - j) * (right - left)**j
    common = factorial(degree)
    scaled = [v * (common // comb(degree, j)) for j, v in enumerate(shifted)]
    initial = [sum(scaled[j] * comb(i, j) for j in range(i + 1))
               for i in range(degree + 1)]

    def check(row, depth):
        if min(row) >= 0:
            return depth
        if depth >= 32 or min(row[0], row[-1]) < 0:
            raise ArithmeticError(f"Nonnegativity not certified at depth {depth}")
        a, b = [], []
        while row:
            # Multiply every output by the same 2^degree, avoiding division.
            a.append(row[0] << (len(row) - 1))
            b.append(row[-1] << (len(row) - 1))
            row = [x + y for x, y in zip(row, row[1:])]
        return max(check(a, depth + 1), check(b[::-1], depth + 1))

    return check(initial, 0)


def far_flux(moments):
    """Global scalar envelope and its signed-area trace away from quarter flux."""
    scale = 10**12
    cheb = [0] * (2 * len(ENVELOPE) - 1)
    cheb[::2] = ENVELOPE
    poly = cheb_power(cheb)  # variable x/4
    empty = certify_nonnegative(poly, 0, 1, 1)
    filled_poly = poly.copy()
    filled_poly[0] += int(A_MIN * scale / 2)
    filled_poly[1] -= 2 * scale
    filled = certify_nonnegative(filled_poly, 0, 1, 1)
    print("Scalar envelope Bernstein depths:", empty, filled)

    degree = len(poly) - 1
    coefficients = [v * 4**(degree - j) for j, v in enumerate(poly)]
    denominator = scale * 4**degree
    trace = cheb_power(angular_trace(coefficients, moments))
    # BASE_REWARD - cos(B)^2 / 200 - trace(Q) >= 0.
    bound = [-v for v in trace]
    bound[0] += int(BASE_REWARD * denominator)
    bound[2] -= denominator // 200
    for left, right in [(-250, -1), (1, 250)]:
        depth = certify_nonnegative(bound, left, right, 250)
        print("Far-flux Bernstein interval and depth:", left, right, "/ 250,", depth)


def check_walk_constants():
    # Each open walk has symmetric-gauge phase exp(i B * twice_area / 2).
    counts = Counter()
    steps = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    for length, weight in [(4, 1), (2, -8), (0, 4)]:
        for walk in product(steps, repeat=length):
            x = y = twice_area = 0
            for dx, dy in walk:
                twice_area += x * dy - y * dx
                x += dx
                y += dy
            counts[x, y, twice_area] += weight
    assert sum(abs(v * k) for (_, _, k), v in counts.items()) == 2 * 128
    assert sum(abs(v * k**2) for (_, _, k), v in counts.items()) == 4 * 176


def angular_derivative_bound(n):
    return 4 * (n + 1)**2 + 40 * (n + 1)


def series_error(derivative, norm):
    start = ORDER + 1
    ratio = norm / F(23, 2)
    assert ratio * F(start + 2, start + 1)**(2 * derivative) < F(1, 2)
    tail = 120 * ratio**start * angular_derivative_bound(start)**derivative
    rounding = sum(60 * norm**n * angular_derivative_bound(n)**derivative
                   for n in range(start)) / F(COEFF)
    return tail + rounding


def local_flux(moments):
    check_walk_constants()
    for a in [A_MIN, A_MAX, F(13, 10), F(12, 5)]:
        coefficients = grand_polynomial(-a, ORDER)
        angular = angular_trace(coefficients, moments)
        denominator = 4 * COEFF
        slope = F(sum(k * v * (0, -1, 0, 1)[k % 4]
                      for k, v in enumerate(angular)), denominator)
        error = series_error(1, F(4))
        margin = F(1, 20) if a in (F(13, 10), F(12, 5)) else 0
        assert (slope if a > F("1.7558799") else -slope) > error + margin
        grand = F(sum(v * (1, 0, -1, 0)[k % 4]
                      for k, v in enumerate(angular)), denominator)
        if a == A_MAX:
            assert -grand - series_error(0, F(4)) > BASE_REWARD
        curvature = cheb_power([-k*k*v for k, v in enumerate(angular)])
        # Absolute bound on every nonconstant term for |cos B| <= 1/250.
        residual = 0
        for v in reversed(curvature[1:]):
            residual = (residual + abs(v) + 249) // 250
        lower = F(curvature[0] - residual, denominator) - series_error(2, F(23, 5))
        print("a", a, "slope interval", float(slope - error), float(slope + error),
              "curvature floor", float(lower), "reference reward", float(-grand))
        assert lower > F(1, 10)


if __name__ == "__main__":
    data = area_moments(4 * ORDER + 2)
    far_flux(data)
    local_flux(data)
    print("Certified common tangent for every uniform magnetic flux and every filling.")
