"""Variational search over periodic magnetic phases for the free square lattice."""

import argparse
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from scipy.optimize import minimize


class MagneticCell:
    def __init__(self, nx, ny, mesh, offset=0.5):
        self.n = nx * ny
        self.shape = (nx, ny)
        self.mesh = mesh
        k = 2 * np.pi * (np.arange(mesh) + offset) / mesh
        kx, ky = np.meshgrid(k, k)
        self.src, self.dst, shifts = [], [], []
        for x in range(nx):
            for y in range(ny):
                for dx, dy in ((1, 0), (0, 1)):
                    self.src.append(x * ny + y)
                    self.dst.append(((x + dx) % nx) * ny + (y + dy) % ny)
                    shifts.append(((x + dx) // nx, (y + dy) // ny))
        self.src = np.array(self.src)
        self.dst = np.array(self.dst)
        self.twist = np.exp(1j * (kx.ravel()[:, None] * np.array(shifts)[:, 0]
                                   + ky.ravel()[:, None] * np.array(shifts)[:, 1]))

    def uniform(self):
        nx, ny = self.shape
        result = np.zeros((nx, ny, 2))
        for x in range(nx):
            for y in range(ny):
                result[x, y, 1] = x * np.pi / 2
                if x == nx - 1:
                    result[x, y, 0] = -nx * y * np.pi / 2
        return result.ravel()

    def spectrum(self, phase):
        h = np.zeros((len(self.twist), self.n, self.n), dtype=complex)
        entries = self.twist * np.exp(1j * phase)
        for i, (a, b) in enumerate(zip(self.src, self.dst)):
            h[:, a, b] += entries[:, i]
            h[:, b, a] += entries[:, i].conj()
        w, v = np.linalg.eigh(h)
        return entries, w, v

    def energy(self, phase, chemical_potential=None):
        entries, w, v = self.spectrum(phase)
        size = w.size
        if chemical_potential is None:
            nocc = size // 4
            occupied = np.argpartition(w.ravel(), nocc - 1)[:nocc]
            mask = np.zeros(size, dtype=bool)
            mask[occupied] = True
            e = np.sum(w.ravel()[occupied]) / size
        else:
            mask = w < chemical_potential
            e = (w[mask] - chemical_potential).sum() / size
        proj = (v * mask.reshape(w.shape)[:, None, :]) @ v.conj().swapaxes(1, 2)
        grad = -2 * np.imag(entries * proj[:, self.dst, self.src]).sum(axis=0) / size
        return e, grad

    def fluxes(self, phase):
        bonds = phase.reshape(*self.shape, 2)
        x, y = bonds[:, :, 0], bonds[:, :, 1]
        return np.angle(np.exp(1j * (x + np.roll(y, -1, 0) - np.roll(x, -1, 1) - y)))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--nx", type=int, default=4)
    p.add_argument("--ny", type=int, default=2)
    p.add_argument("--mesh", type=int, default=6)
    p.add_argument("--seeds", type=int, default=8)
    p.add_argument("--validate", type=int, default=22)
    p.add_argument("--iterations", type=int, default=120)
    opts = p.parse_args()
    assert opts.nx * opts.ny % 4 == 0
    cell = MagneticCell(opts.nx, opts.ny, opts.mesh)
    finer = MagneticCell(opts.nx, opts.ny, opts.validate)
    unif = cell.uniform()
    print("uniform", cell.energy(unif)[0], finer.energy(unif)[0], flush=True)
    rng = np.random.default_rng(92835)
    for seed in range(opts.seeds):
        if seed == 0:
            init = unif + rng.normal(0, 0.1, len(unif))
        else:
            init = rng.uniform(-np.pi, np.pi, len(unif))
        fit = minimize(cell.energy, init, jac=True, method="L-BFGS-B",
                       options={"ftol": 1e-15, "gtol": 1e-8, "maxiter": opts.iterations})
        print(seed, fit.nit, fit.fun, finer.energy(fit.x)[0],
              np.round(cell.fluxes(fit.x).ravel() / np.pi, 4).tolist(), flush=True)


if __name__ == "__main__":
    main()
