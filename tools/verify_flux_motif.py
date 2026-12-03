"""Evaluate the short closed-walk test on a four-plaquette pattern of arbitrary mean."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from math import lcm
from verify_short_polynomial import WEIGHTS, Poly

DIRECTIONS = ((1, 0), (-1, 0), (0, 1), (0, -1))


def trace_poly():
    h2, t = Poly({(1, 0): 1}), Poly({(0, 1): 1})
    u, v = (h2-8)*F(1, 8), t*F(1, 4)
    p = sum(F(n, 100)*u**i*v**j for j, row in enumerate(WEIGHTS)
            for i, n in enumerate(row))
    return p*((h2-4)**2-12-t)**2


@lru_cache(None)
def inc(x, y, dy):
    row = min(y, y+dy) % 2
    w = [0]*4
    for j in range(min(x, 0), max(x, 0)):
        w[2*(j % 2)+row] += dy if x > 0 else -dy
    return tuple(w)


def step(paths, stride, radius):
    out = Counter()
    for (x, y, a, b, c, d), v in paths.items():
        for dx, dy in DIRECTIONS:
            xx, yy = x+stride*dx, y+stride*dy
            if abs(xx)+abs(yy) > radius:
                continue
            if dy and x:
                i, j, k, l = inc(x, y, dy)
                if stride == 4:
                    i, j, k, l = 2*(i+j), 2*(i+j), 2*(k+l), 2*(k+l)
                out[xx, yy, a+i, b+j, c+k, d+l] += v
            else:
                out[xx, yy, a, b, c, d] += v
    return out


def walk_terms():
    pol = trace_poly()
    den = lcm(*(v.denominator for v in pol.values()))
    out = Counter()
    base = {(0, 0, 0, 0, 0, 0): 1}
    for j in range(5):
        if j:
            base = step(base, 4, 16)
        current = base
        end = 2*max(i for i, k in pol if k == j)
        for n in range(end+1):
            if n:
                current = step(current, 1, end-n)
            if n % 2 or (n//2, j) not in pol:
                continue
            weight = int(pol[n//2, j]*den)
            for (x, y, *w), count in current.items():
                if x == y == 0:
                    for shift in range(4):
                        out[tuple(w[k ^ shift] for k in range(4))] += count*weight
    return {w: v for w, v in out.items() if v}, 4*den


def objective():
    terms, den = walk_terms()
    # 16150 h - <P> - 500 (G+h), as a real cosine sum.
    w = Counter({k: -v for k, v in terms.items()})
    w[(0,)*4] += den*15400
    for i in range(4):
        a = [0]*4
        a[i] = 2
        w[tuple(a)] -= den*500//8
        for j in range(i+1, 4):
            if (i ^ j) in [1, 2]:
                a = [0]*4
                a[i] = a[j] = 1
                w[tuple(a)] += den*15650//4
    return w, den


def transfer_error():
    from itertools import product
    from math import comb
    def count(i, j):
        # Ordinary steps have independent signs in coordinates x+y and x-y.
        total = 0
        for seq in product(DIRECTIONS, repeat=j):
            x, y = map(sum, zip(*seq)) if j else (0, 0)
            a, b = i-2*(x+y), i-2*(x-y)
            if min(a, b) >= 0:
                total += comb(2*i, a)*comb(2*i, b)
        return total

    bound = F(0)
    for (i, j), v in trace_poly().items():
        n = 2*i+4*j
        assert n <= 24
        k, b = n*n//16, n//8+1
        bound += abs(v)*count(i, j)*k*(k-1)*(b*b+b)
    assert bound == F(13143828770643, 160) < 83*10**9
    print("Two-step variation cost in millionths:", bound)


def center_test(w, den):
    from itertools import product
    # Exact value and derivative tensor at the common positive orientation.
    def entry(indices):
        from math import prod
        return sum(v*(1, 0, -1, 0)[(sum(k)+len(indices)) % 4]*
                   prod(k[j] for j in indices) for k, v in w.items())
    assert entry(()) == 0 and all(entry((j,)) == 0 for j in range(4))
    hess = [[entry((i, j)) for j in range(4)] for i in range(4)]
    for a, b in product((1, -1), repeat=2):
        char = (1, a, b, a*b)
        vals = [sum(x*y for x, y in zip(row, char))*z for row, z in zip(hess, char)]
        assert len(set(vals)) == 1 and vals[0] > 750*den
    assert sum(entry(ijk)**2 for ijk in product(range(4), repeat=3)) < (13500*den)**2
    assert sum(abs(v)*sum(i*i for i in k)**2 for k, v in w.items()) < 4700000*den
    r = F(7, 200)
    assert 375-13500*r/6-4700000*r**2/24 > 50
    print("Both centers: zero value and gradient, Hessian > 750, radius 7/200 in Euclidean norm.")


# All phase factors are enclosed by integers in units of 2^-40.
BASE = 1 << 20


def trig_table(n):
    from math import isqrt
    # Endpoints rounded outwards in the first quadrant by half angles.
    assert n >= 4 and n & (n-1) == 0
    scale = 1 << 128
    cosines = [(scale, scale), (0, 0)]
    while len(cosines) < n//4+1:
        extended = []
        for i in range(len(cosines)-1):
            extended.append(cosines[i])
            j = 2*i+1
            lo, hi = (cosines[j] if j < len(cosines) else
                      tuple(-u for u in reversed(cosines[2*(len(cosines)-1)-j])))
            extended.append((isqrt((scale+lo)*scale//2),
                             isqrt((scale+hi)*scale//2)+1))
        cosines = extended+[cosines[-1]]
    q = n//4
    vals = []
    for lo, hi in cosines:
        a = (lo*BASE**2+scale//2)//scale
        assert a*scale-scale <= lo*BASE**2 <= hi*BASE**2 <= a*scale+scale
        vals.append(a)
    return vals[:q]+[-a for a in vals[:0:-1]]+[-a for a in vals[:q]]+vals[:0:-1]


def fft_grid(w, den, n, radius):
    # Separable exact-integer contractions with one rounding per axis.
    import numpy as np
    cos = trig_table(n)
    modes = range(-12, 13)
    nodes = range(n) if radius is None else range(n//4-radius, n//4+radius+1)
    c = np.array([[cos[(i*j) % n] for j in nodes] for i in modes], dtype=np.int64)
    s = np.array([[cos[(i*j-n//4) % n] for j in nodes] for i in modes], dtype=np.int64)
    size = len(nodes)
    real = np.zeros((25,)*4, dtype=np.int64)
    imag = np.zeros_like(real)
    for k, v in w.items():
        assert all(abs(i) <= 12 for i in k)
        real[tuple(i+12 for i in k)] = v
    def multiply(a, b):
        # v=BASE*hi+lo. Split before multiplying and carry only after summing.
        v = np.concatenate((a, b), axis=0)
        hi = (v+BASE//2)//BASE
        return hi, v-hi*BASE
    ch, cl = multiply(c, -s)
    sh, sl = multiply(s, c)
    for axis in range(4):
        src = np.concatenate((real.reshape(25, -1).T, imag.reshape(25, -1).T), axis=1)
        assert int(np.abs(src).max())*50 < 2**63
        assert int(np.abs(src).sum(axis=1).max())*BASE < 2**62
        def apply(hi, lo):
            data = (src@hi + ((src@lo+BASE//2)//BASE))//BASE
            return data.reshape((25,)*(3-axis)+(size,)*(axis+1))
        real, imag = apply(ch, cl), apply(sh, sl)
    return real


def grid_check(w, den):
    import numpy as np
    assert den == 3276800 and sum(abs(v) for v in w.values()) < 71000*den
    assert sum(abs(v)*sum(i*i for i in k) for k, v in w.items()) < 232000*den
    # Each complex exponential differs by <= 2/BASE^2. Each split integer
    # contraction differs by < 2 units in complex norm with unequal rounding.
    err = F(0)
    for _ in range(4):
        err = 25*err*(1+F(2, BASE**2))+F(2*71000, BASE**2)+F(2, den)
    assert err < F(1, 50)
    n, radius = 32, None
    while True:
        assert n <= 65536
        values = fft_grid(w, den, n, radius)
        step = F(44, 7*n)
        tol = F(1, 50)+232000*step**2/8
        bad = np.argwhere(values <= (den*tol).__ceil__())
        assert len(bad)
        if radius is None:
            dist = np.minimum.reduce([np.max(np.abs((bad-j+n//2) % n-n//2), axis=1)
                                      for j in (n//4, 3*n//4)])
            rem = int(dist.max())+1
            assert 2*rem < n//2
        else:
            rem = int(np.abs(bad-radius).max())+1
        print("N", n, "side", values.shape[0], "unresolved nodes", len(bad),
              "remaining radius in steps", rem)
        if 2*rem*step <= F(7, 200):
            break
        radius = 2*rem
        n *= 2


if __name__ == "__main__":
    w, den = objective()
    print("Angular frequencies:", len(w), "common denominator:", den)
    transfer_error()
    center_test(w, den)
    grid_check(w, den)
    print("Certified margin 500 (G+h) in millionths for all four-angle patterns.")
