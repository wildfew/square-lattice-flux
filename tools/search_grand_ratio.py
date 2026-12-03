"""Stress-test the grand coercivity ratio in periodic cells, all phases free."""
from search_grand_cells import MU, starts, sample, MagneticCell, np, minimize


def defect(cell, angles):
    phi = cell.fluxes(angles)
    bonds = np.zeros((*cell.shape, 2))
    total = np.cos(phi)**2
    derivative = -np.sin(2*phi)
    for axis in (0, 1):
        pair = phi + np.roll(phi, -1, axis)
        total += (1 + np.cos(pair)) / 2
        derivative -= (np.sin(pair) + np.roll(np.sin(pair), 1, axis)) / 2
    bonds[:, :, 0] = derivative - np.roll(derivative, 1, axis=1)
    bonds[:, :, 1] = np.roll(derivative, 1, axis=0) - derivative
    return total.mean(), bonds.ravel() / cell.n


def stress(cell, angles, coefficient):
    omega, grad = cell.energy(angles, MU)
    d, dd = defect(cell, angles)
    return omega - coefficient*d, grad - coefficient*dd


def run(shape, uniform):
    train = MagneticCell(*shape, 5, .277)
    first = MagneticCell(*shape, 11, .691)
    final = MagneticCell(*shape, 19, .119)
    rng = np.random.default_rng(7136 + train.n)
    phases = rng.normal(size=2*train.n)
    direction = rng.normal(size=2*train.n)
    step = 1.e-6
    fd = (defect(train, phases+step*direction)[0] - defect(train, phases-step*direction)[0])/(2*step)
    assert abs(fd - defect(train, phases)[1] @ direction) < 1e-7
    print(f"Cell {shape}, stress optimization, 12 starts")
    print("start       density      d        ratio11       ratio19        final excess")
    for label, seed in starts(train):
        # Start from a stronger incentive to keep nonuniform structures, then
        # lower the coefficient using the independently sampled ratio.
        coefficient = .009
        ratios = []
        for _ in range(5):
            fit = minimize(lambda a: stress(train, a, coefficient), seed, jac=True,
                           method="L-BFGS-B", options={"maxiter":100, "ftol":1e-14, "gtol":5e-9})
            seed = fit.x
            d = defect(train, seed)[0]
            if d < 1.e-5:
                break
            omega = sample(first, seed)[0]
            ratio = (omega-uniform)/d
            ratios.append((ratio, d, seed))
            if abs(coefficient-ratio) < 1.e-7:
                break
            coefficient = ratio
        if not ratios:
            print(f"{label:10s} d below cutoff")
            continue
        ratio, d, best = min(ratios, key=lambda item: item[0])
        value, rho = sample(final, best)
        print(f"{label:10s} {rho:.7f}  {d:.6f}  {ratio:+.8f}  {(value-uniform)/d:+.8f}  "
              f"{value-uniform:+.7e}", flush=True)


if __name__ == "__main__":
    reference = MagneticCell(4, 4, 32, .407)
    uniform = sample(reference, reference.uniform())[0]
    print(f"Mu {MU}, uniform grand reference {uniform}.")
    for shape in [(4, 3), (4, 4), (5, 4), (6, 4), (5, 5), (6, 6), (7, 6)]:
        run(shape, uniform)
