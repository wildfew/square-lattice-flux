"""Integer enclosure of the full continuous two-period-cell phase space.

NumPy int64 vectors accelerate independent integer operations. Every vector
square root is checked with integer squares; floating-point proposals never
enter a bound unchecked. Angles at rational multiples of pi use rational
Taylor remainders and Machin's formula from the ninth-flux certificate.
"""
from fractions import Fraction as F
from itertools import product

import numpy as np

from verify_ninth_flux import SCALE, sinpi

S = 1 << 23
MESH = 64
PARTS = 24
MU = F(9, 5)


def sin_node(numerator, denominator):
    box = sinpi(F(numerator, denominator))
    value = (box.lo*S)//SCALE
    if box.hi*S > (value+2)*SCALE:
        raise ArithmeticError("sine node enclosure too wide")
    return max(-S, min(S, value+1))  # error at most one unit


def sqrt_upper(value):
    if value.min() < 0 or value.max() > 200*S*S:
        raise ArithmeticError("radicand outside certified int64 range")
    root = np.sqrt(value).astype(np.int64) + 1
    lower = np.maximum(0, root-2)
    if np.any(root*root < value) or np.any(lower*lower > value):
        raise ArithmeticError("integer square-root enclosure failed")
    return root


def invariants(x, y, d, e, h):
    # All five sine inputs have error <= 1/S and absolute value <= 1.
    t = 4*S - (2*(x*d+y*e))//S
    u, v = x-d, y-e
    cross = (u*v)//S
    det = (4*(u*u+v*v+2*h*cross))//S
    # True T and squared determinant differ by at most 9/S and 170/S.
    return t, det


def grand_upper(x, y, d, e, h, reward_interval):
    t, det = invariants(x, y, d, e, h)
    tmax = t+9
    gmax = np.maximum(det+170, 0)
    gmin = np.maximum(det-170, 0)
    wmax = sqrt_upper(np.maximum(0, tmax*tmax-gmin*S))
    largest = sqrt_upper(np.maximum(0, (tmax+wmax)*S))
    both = sqrt_upper(np.maximum(0, (2*tmax+2*sqrt_upper(gmax*S))*S))
    low, high = reward_interval
    lower = (low.numerator * S) // low.denominator
    upper = -((-high.numerator * S) // high.denominator)
    return np.maximum.reduce((np.full_like(tmax, upper), largest, both-lower))


def separator_ok(d, e, h, thresholds):
    # p(mu) <= 0 at the four extreme transverse and longitudinal sines.
    for i, j in product((-S, S), repeat=2):
        t, det = invariants(i, j, d, e, h)
        for mu in thresholds:
            if mu**4 - 2*mu**2*F(t-9,S) + F(det+170,S) > 0:
                return False
    return True


def verify_partition(thresholds, reward_interval=(MU, MU)):
    # Symmetry reduction of duplicate sine values with their exact multiplicities:
    # use representatives on [-pi/2,pi/2], with unit weights at its ends.
    m = MESH//4
    a = np.array([sin_node(2*j,MESH) for j in range(-m,m+1)], dtype=np.int64)
    w = np.full(len(a),2,dtype=np.int64)
    w[[0,-1]] = 1
    if int(w.sum()) != MESH:
        raise ArithmeticError("momentum multiplicities do not sum to the mesh size")
    x, y = np.meshgrid(a,a)
    weights = np.outer(w,w)
    x, y, weights = x.ravel(), y.ravel(), weights.ravel()
    ds = [sin_node(j,2*PARTS) for j in range(PARTS+1)]
    hs = [sin_node(j,2*PARTS) for j in range(-PARTS,PARTS+1)]
    grand = {}
    gap = {}

    def check(key):
        if key not in gap:
            i,j,k = key
            gap[key] = separator_ok(ds[i],ds[j],hs[k],thresholds)
        return gap[key]

    def upper(key):
        if key not in grand:
            i,j,k = key
            result = grand_upper(x,y,ds[i],ds[j],hs[k],reward_interval)
            grand[key] = int(result@weights)
        return grand[key]

    separated = 0
    disputed = 0
    largest = -1
    for i in range(PARTS):
        for j in range(i,PARTS):
            for k in range(2*PARTS):
                keys = [(i+ii,j+jj,k+kk) for ii,jj,kk in product((0,1),repeat=3)]
                if all(check(key) for key in keys):
                    separated += 1
                else:
                    disputed += 1
                    largest = max(largest, *(upper(key) for key in keys))
    pi_upper = F(22,7)
    interpolation = pi_upper**2/F(MESH**2) + 3*pi_upper**2/F(32*PARTS**2)
    pooled_upper = F(largest,MESH*MESH*S)+interpolation

    # In each little momentum square, averaging the uniform-field Hamiltonian
    # in equally distributed gauge attenuates every hopping by sinc(pi/(2M)).
    # Each central top eigenspace is an admissible trial for that integral.
    g = np.maximum(0,(16*S*S-4*(x*x+y*y))-20*S)
    inner_lower = np.maximum(0, sqrt_upper(g)-2)
    top_lower = np.maximum(0,sqrt_upper((4*S+inner_lower)*S)-2)
    reference = F(int(top_lower@weights),MESH*MESH*S)*(1-pi_upper**2/F(24*MESH**2))
    print("separator thresholds: " + ", ".join(map(str, thresholds)))
    print(f"momentum mesh {MESH} x {MESH}, angle partition {PARTS} per pi/4")
    print(f"ordered amplitude boxes: {separated} band-separated; {disputed} grand-potential bound")
    print(f"upper bound on grand reward in remaining boxes: {pooled_upper} = {float(pooled_upper):.10f}")
    print(f"lower bound on uniform occupied reward per cell: {reference} = {float(reference):.10f}")
    if not reference > pooled_upper:
        raise ArithmeticError("Unseparated boxes have not been excluded")
    print(f"strict margin greater than {int((reference-pooled_upper)*10**6)}/1000000 per cell")


if __name__ == "__main__":
    verify_partition((MU,))
    verify_partition((F(17,10), F(19,10)))
    common_slope = (F("1.7558798"), F("1.7558800"))
    verify_partition(common_slope, common_slope)

