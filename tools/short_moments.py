"""Local plane moments for periodic plaquette patterns, even at irrational mean flux."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

# The longest component is a path of length 12.
RADIUS = 12


def lifted(angles, origins):
    m, n = angles.shape
    r = RADIUS
    coords = np.arange(-r, r+1)
    ix = (origins[:, 0, None, None]+coords[None, :, None]) % m
    iy = (origins[:, 1, None, None]+coords[None, None, :]) % n
    # Centered axial gauge. Vertical bonds are products across columns.
    gauge = np.zeros((len(origins), len(coords), len(coords)))
    gauge[:, 1:] = np.cumsum(angles[ix, iy][:, :-1], axis=1)
    gauge -= gauge[:, r:r+1].copy()
    vertical = np.exp(1j*gauge)
    coarse = vertical[:, :, :-4]*vertical[:, :, 1:-3]*vertical[:, :, 2:-2]*vertical[:, :, 3:-1]

    def h(u):
        out = np.zeros_like(u)
        out[:, :-1] += u[:, 1:]
        out[:, 1:] += u[:, :-1]
        out[:, :, :-1] += vertical[:, :, :-1]*u[:, :, 1:]
        out[:, :, 1:] += vertical[:, :, :-1].conj()*u[:, :, :-1]
        return out

    def k(u):
        return h(h(u))-4*u

    def t(u):
        out = np.zeros_like(u)
        out[:, :-4] += u[:, 4:]
        out[:, 4:] += u[:, :-4]
        out[:, :, :-4] += coarse*u[:, :, 4:]
        out[:, :, 4:] += coarse.conj()*u[:, :, :-4]
        return out

    def residual(u):
        return k(k(u))-12*u-t(u)

    unit = np.zeros_like(vertical)
    unit[:, r, r] = 1
    cols = {}
    for j, u in enumerate([unit, t(unit)/4]):
        v = residual(u)
        for i in range(3):
            cols[i, j] = v.reshape(len(origins), -1)
            if i < 2:
                v = (k(v)-4*v)/8
    ans = np.zeros((len(origins), 3, 5))
    for j in range(3):
        for i in range(5):
            v = cols[i//2, j//2]
            w = cols[i-i//2, j-j//2]
            ans[:, j, i] = (v.conj()*w).real.sum(axis=1)
    return ans


def measures(angles):
    angles = np.asarray(angles)
    origins = np.array(list(np.ndindex(angles.shape)))
    data = np.concatenate([lifted(angles, origins[start:start+64])
                           for start in range(0, len(origins), 64)])
    c = np.cos(angles).mean()
    g = np.mean(np.cos(angles)**2)
    h = sum(np.mean(2*np.cos((angles+np.roll(angles, 1, k))/2)**2)
            for k in (0, 1))/2
    return c, g, h, data.mean(axis=0)


def catalog():
    for a in np.linspace(0, np.pi, 101):
        yield "uniform", np.array([[a]])
    for a in np.linspace(.001, np.pi/2, 30):
        yield "checker", np.pi/2+a*np.array([[1, -1], [-1, 1]])
        yield "column", np.pi/2+a*np.array([[1, -1]])
    for a in np.linspace(-np.pi, np.pi, 19):
        yield "stripe", np.array([[a, 0.]])
        yield "wall", np.array([[a, np.pi/2, -np.pi/2]])
        yield "stagger", np.array([[a, -a]])
        yield "island", np.array([[a, np.pi/2], [np.pi/2, np.pi/2]])
    rng = np.random.default_rng(26041)
    for j in range(240):
        shape = ((2, 2), (3, 3), (3, 4), (4, 4))[j % 4]
        yield "random", rng.uniform(-np.pi, np.pi, shape)
        yield "near", np.pi/2+rng.normal(size=shape)*10**rng.uniform(-3., 0.)
        yield "signed", np.pi/2*rng.choice([1., -1.], size=shape)+rng.normal(size=shape)*.15
