"""Independent site-matrix diagnostics of the four-step and charge formulas."""
from check_flux_defects import orientation_field
from check_unrestricted_flux import np


def finite_matrices(phi, rng):
    side = len(phi)
    volume = side**2
    angles = orientation_field(phi).reshape(side, side, 2)
    angles += rng.uniform(-np.pi, np.pi, 2)/side
    x, y = angles.transpose(2, 0, 1)
    curl = x + np.roll(y, -1, 0) - np.roll(x, -1, 1) - y
    assert np.max(abs(np.exp(1j*curl) - np.exp(1j*phi))) < 1e-9
    sites = np.arange(volume).reshape(side, side)
    h = np.zeros((volume, volume), dtype=complex)
    t = np.zeros_like(h)
    for axis in (0, 1):
        phase = angles[:, :, axis]
        h[sites, np.roll(sites, -1, axis)] = np.exp(1j*phase)
        transport = sum(np.roll(phase, -i, axis) for i in range(4))
        t[sites, np.roll(sites, -4, axis)] = np.exp(1j*transport)
    return h + h.T.conj(), t + t.T.conj()


def fields(side, rng):
    yield "uniform", np.full((side, side), np.pi/2)
    for k in (-1, 1):
        u = rng.uniform(-1, 1, (side, side))
        u = (u - u.mean()) * .0002
        yield f"charge{k:+d}", np.pi/2 + k*2*np.pi/side**2 + u
    for count in (2, side, side**2 // 2):
        phi = np.full((side, side), np.pi/2)
        phi.ravel()[rng.choice(side**2, count, replace=False)] *= -1
        yield f"signed{count}", phi
    g = rng.uniform(-np.pi, np.pi, (side, side))
    yield "rough", g - g.mean()
    z = np.indices((side, side)).sum(axis=0)
    yield "checker", np.pi/2 + (-1.)**z * .83


def eight_steps(phi):
    c = np.cos(phi)
    dx, dy = np.roll(phi, -1, 0), np.roll(phi, -1, 1)
    near = (c*(np.cos(dx)+np.cos(dy))).mean()/2
    diagonal = (c*(np.cos(np.roll(dx, 1, 1))+np.cos(np.roll(dx, -1, 1)))).mean()/2
    square = np.cos(phi+dx+dy+np.roll(dx, -1, 1)).mean()

    def triple(a, b):
        return (np.cos(a+phi+b)+c+np.cos(a)+np.cos(b)).mean()
    line = sum(triple(np.roll(phi, 1, i), np.roll(phi, -1, i)) for i in (0, 1))/2
    bend = sum(triple(np.roll(phi, i, 0), np.roll(phi, j, 1))
               for i in (-1, 1) for j in (-1, 1))/4
    pair = 1 + (np.cos(phi+dx)+np.cos(phi+dy)).mean()/2
    return (160*pair + 16*(c*c).mean() + 64*(near+diagonal)
            + 32*line + 64*bend - 16*(1-square))


def run(side, rng):
    print("L field          C          h       rank    excess/site   trace margin    residual")
    for name, phi in fields(side, rng):
        volume = side**2
        h, t = finite_matrices(phi, rng)
        k = h @ h - 4*np.eye(volume)
        r = k @ k - 12*np.eye(volume) - t
        norm2 = (abs(r)**2).sum()/volume
        levels = np.linalg.eigvalsh(h)
        rank = int((levels < -2).sum())
        pair = 1 + sum(np.cos(phi + np.roll(phi, 1, j)).mean() for j in (0, 1))/2
        c = np.cos(phi).mean()
        g = np.mean(np.cos(phi)**2)
        assert norm2 + 1.e-8 >= 4*g-96*pair
        assert abs(norm2 - eight_steps(phi)) < 1.e-8
        assert norm2 < 352*pair + 144*g + 1.e-8
        assert abs((k @ k @ k).trace()/volume - 48*c - 24*pair) < 1.e-8
        if name.startswith("signed"):
            sign = np.sign(phi)
            square = sign*np.roll(sign, 1, 0)*np.roll(sign, 1, 1)*np.roll(sign, (1, 1), (0, 1))
            assert abs(norm2 - 160*pair + 16*(1-square.mean())) < 1.e-8
        if name.startswith("charge") or name == "uniform":
            assert np.max(abs(phi-np.pi/2)) <= .02
            assert rank == round(phi.sum()/(2*np.pi))
            assert np.min(abs(levels+2)) > .4
        uniform = -0.6823199886826275
        excess = levels[:volume//4].sum()/volume - uniform
        margin = np.minimum(levels+2, 0).mean() - (uniform+.5)
        margin += .03885292205895734*c - .004*pair - 1e-5*norm2
        # Small sizes retain winding walks. Only the large-size theorem
        # suppresses them. The calculated margin is reported without padding.
        print(f"{side} {name:10s} {c:+.6f}  {pair:.6f}   {rank:4d}  {excess:+.7e}  "
              f"{margin:+.7e}  {norm2:.6f}", flush=True)


if __name__ == "__main__":
    rng = np.random.default_rng(103948)
    for size in (18, 22, 26):
        run(size, rng)
