"""Compare two alternating trial directions with a finite all-bond relaxation.

Floating-point stationary values are diagnostics. They give no certificate of global minimality.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy.optimize import minimize


def model(side):
    x, y = np.indices((side, side))
    site = (side * x + y).ravel()
    start = np.repeat(site, 2)
    end = np.column_stack((np.roll(site.reshape(x.shape), -1, axis=0).ravel(),
                           np.roll(site.reshape(y.shape), -1, axis=1).ravel())).ravel()
    base = np.stack((np.where(x == side - 1, np.pi * y, 0.0), np.pi * x / 2), axis=-1).ravel()
    directions = np.zeros((side * side, 2, 4))
    directions[:, 0, 0] = 1 / side
    directions[:, 1, 1] = 1 / side
    directions[:, 0, 2] = (-1.0) ** y.ravel()
    directions[:, 1, 3] = (-1.0) ** x.ravel()
    directions = directions.reshape(-1, 4)

    def evaluate(phase):
        h = np.zeros((side * side, side * side), dtype=complex)
        values = np.exp(1j * phase)
        h[start, end], h[end, start] = values, values.conj()
        energies, eig = np.linalg.eigh(h)
        count = side * side // 4
        occupied = eig[:, :count]
        correlations = np.einsum("ij,ij->i", occupied[end], occupied[start].conj())
        return energies[:count].sum(), -2 * np.imag(values * correlations)

    return base, directions, evaluate


def run(side):
    base, directions, evaluate = model(side)
    uniform, _ = evaluate(base)
    def trial(v):
        energy, grad = evaluate(base + directions @ v)
        return energy, directions.T @ grad

    initial = np.array([np.pi / 2, np.pi / 2, 0., 0.])
    restricted = minimize(trial, initial, method="BFGS", jac=True,
                          options={"gtol": 1e-11, "maxiter": 200})
    trial_phase = base + directions @ restricted.x
    trial_energy, trial_grad = evaluate(trial_phase)
    best = trial_energy
    best_residual = np.max(np.abs(trial_grad))
    rng = np.random.default_rng(24031 + side)
    for amplitude in (0.02, 0.15, 0.7, 2.0):
        perturbation = rng.normal(0, amplitude, size=base.size)
        fit = minimize(evaluate, trial_phase + perturbation, method="L-BFGS-B", jac=True,
                       options={"gtol": 1e-10, "ftol": 1e-15, "maxiter": 250, "maxls": 40})
        residual = max(abs(fit.jac))
        if fit.fun < best:
            best, best_residual = fit.fun, residual
    print(f"{side:2d}  {uniform-trial_energy: .9e}  {uniform-best: .9e}  "
          f"{max(abs(trial_grad)): .3e}  {best_residual: .3e}", flush=True)


if __name__ == "__main__":
    print("L   total gain two modes   best tested all bonds   trial gradient   best gradient")
    for size in (6, 10, 14):
        run(size)

