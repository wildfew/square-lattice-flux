"""Grand-potential counterexample search over flux cells at unrestricted filling."""
import os
os.environ["OMP_NUM_THREADS"] = "1"

from flux_search import MagneticCell, np, minimize

MU = -1.7558798909781655


def starts(cell):
    rng = np.random.default_rng(420900 + 113 * cell.n + cell.shape[0])
    quarter = cell.uniform()
    for flux_count in range(round(cell.n/4)-2, round(cell.n/4)+2):
        base = quarter * (4*flux_count / cell.n)
        yield f"flux{flux_count}", base + rng.normal(0, .12, quarter.size)
    for label, deviation in [("low", .45), ("strong", 1.35)]:
        seed = quarter * (4*round(cell.n/4) / cell.n)
        phases = seed.reshape(*cell.shape, 2).copy()
        for x, y in np.ndindex(cell.shape):
            phases[x, y, 0] += (-1)**(x+y) * deviation / 2
        yield label, phases.ravel() + rng.normal(0, .12, quarter.size)
    for i in range(6):
        yield f"random{i}", rng.uniform(-np.pi, np.pi, quarter.size)


def sample(cell, phases):
    _, values, _ = cell.spectrum(phases)
    return np.minimum(values - MU, 0).mean(), (values < MU).mean()


def run(shape, reference):
    train_size = 6 if np.prod(shape) < 27 else 4
    cell = MagneticCell(*shape, train_size, .219)
    check = MagneticCell(*shape, 11, .607)
    final = MagneticCell(*shape, 17, .383)
    print(f"Cell {shape} training mesh {train_size}")
    print("initial    steps  train excess    mesh11 excess   mesh17 excess    filling       C          h")
    for label, base in starts(cell):
        fit = minimize(cell.energy, base, args=(MU,), jac=True, method="L-BFGS-B",
                       options={"maxiter": 175, "ftol": 1e-15, "gtol": 2e-9, "maxls": 45})
        first, _ = sample(check, fit.x)
        second, filling = sample(final, fit.x)
        phi = cell.fluxes(fit.x)
        cosine = np.cos(phi).mean()
        pair = sum(np.cos(phi + np.roll(phi, 1, ax)).mean() for ax in (0, 1))/2 + 1
        print(f"{label:10s} {fit.nit:3d}  {fit.fun-reference:+.7e}  {first-reference:+.7e}  "
              f"{second-reference:+.7e}  {filling:.8f}  {cosine:+.6f}  {pair:.6f}", flush=True)


if __name__ == "__main__":
    base = MagneticCell(4, 4, 32, .407)
    reference, occupation = sample(base, base.uniform())
    assert occupation == .25
    assert abs(base.energy(base.uniform())[0] - MU*.25 - reference) < 1e-12
    print(f"Grand chemical potential {MU}, uniform reference {reference}")
    test = MagneticCell(5, 3, 7, .261)
    rng = np.random.default_rng(20261203)
    phases, direction = rng.normal(size=(2, 2*test.n))
    derivative = test.energy(phases, MU)[1] @ direction
    step = 1e-6
    diff = (sample(test, phases+step*direction)[0] - sample(test, phases-step*direction)[0])/(2*step)
    assert abs(derivative-diff) < 1e-7
    print("Gradient finite difference error", abs(derivative-diff))
    for dims in [(3, 3), (4, 3), (5, 3), (5, 4), (5, 5), (7, 4), (6, 5),
                 (6, 6), (7, 5), (8, 5), (7, 7), (8, 6)]:
        run(dims, reference)
