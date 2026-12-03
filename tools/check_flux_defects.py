"""Finite all-bond relaxation from flux-sector and nonlocal defect seeds.

The winding is the sum of each oriented principal plaquette angle. It can
change when a principal angle crosses pi during minimization.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy.optimize import minimize
from check_unrestricted_flux import model


def orientation_field(deviation):
    values = deviation.copy()
    # Remove the integer multiple of 2*pi from the real lift, preserving holonomies.
    values[0,0] -= values.sum()
    row_means = values.mean(axis=0)
    side = len(values)
    bonds = np.zeros((side,side,2))
    bonds[:,1:,0] = -np.cumsum(row_means)[:-1]
    bonds[1:,:,1] = np.cumsum(values-row_means, axis=0)[:-1]
    return bonds.ravel()


def observables(phases, side):
    horizontal, vertical = phases.reshape(side,side,2).transpose(2,0,1)
    flux = horizontal+np.roll(vertical,-1,axis=0)-np.roll(horizontal,-1,axis=1)-vertical
    principal = np.angle(np.exp(1j*flux))
    return int(np.rint(principal.sum()/(2*np.pi)))-side**2//4


def seeds(side):
    coords = np.arange(side)
    delta = np.minimum(coords, side-coords)
    x, y = np.meshgrid(delta, delta, indexing="ij")
    cloud = np.exp(-(x*x+y*y)/(2*1.15**2))
    cloud *= 2*np.pi/cloud.sum()
    dipole = np.zeros_like(cloud)
    dipole[0,0], dipole[side//2,side//2] = 2.3, -2.3
    return {"spread +1": np.full_like(cloud,2*np.pi/side**2),
            "spread -1": np.full_like(cloud,-2*np.pi/side**2),
            "local +1": cloud, "local -1": -cloud,
            "remote pair": dipole,
            "cloud pair": cloud-np.roll(cloud,(side//2,side//2),axis=(0,1))}


def run():
    print("Canonical total energies in hopping units. Q is relative to uniform +pi/2.")
    print(" L  seed           initial excess    relaxed excess     Q0 Qend    max bond gradient")
    for side in (6,10,14):
        base, directions, evaluate = model(side)
        reference = evaluate(base)[0]
        random = np.random.default_rng(1519+side)
        for name, flux in seeds(side).items():
            seed = base+orientation_field(flux)
            seed += directions[:,0] * .87 + directions[:,1] * .91
            seed += random.normal(0, .012, len(seed))
            q0 = observables(seed, side)
            initial = evaluate(seed)[0]-reference
            fit = minimize(evaluate, seed, jac=True, method="L-BFGS-B",
                           options={"maxiter":450,"ftol":2.3e-16,"gtol":2e-10,"maxls":50})
            print(f"{side:2d}  {name:12s} {initial: .9e}  {fit.fun-reference: .9e}  "
                  f"{q0:3d} {observables(fit.x, side):3d}   {np.max(np.abs(fit.jac)):.3e}",
                  flush=True)


if __name__ == "__main__":
    run()

