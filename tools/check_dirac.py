"""Optional Bloch checks on the uniform half-filled cusp. Requires NumPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
from math import pi, sqrt, fsum
import numpy as np


def zeta32():
    n = 100000
    return (fsum(k**-1.5 for k in range(1,n))
            +2/sqrt(n)+.5*n**-1.5+.125*n**-2.5)


def reference(n):
    # Positive quadrant with endpoints excluded, averaging over half a period.
    c = np.cos((np.arange(n)+.5)*(.5*pi/n))**2
    return -fsum(np.sqrt(c[j:j+64,None]+c[None,:]).sum()
                 for j in range(0,n,64))/(n*n)


def sample(q, mesh):
    # Flux pi + pi/q with q even has magnetic denominator 2q.
    size = 2*q
    b = pi/q
    eye = np.arange(size)
    base = np.zeros((size,size),complex)
    base[eye[:-1],eye[1:]] = base[eye[1:],eye[:-1]] = 1.
    energy = heat = 0.
    for i in range(mesh):
        u = 2*pi*(i+.31)/mesh
        base[0,-1] = np.exp(1j*u)
        base[-1,0] = np.exp(-1j*u)
        for j in range(mesh):
            v = 2*pi*(j+.43)/(mesh*size)
            base[eye,eye] = 2*np.cos(v+(pi+b)*eye)
            eig = np.linalg.eigvalsh(base)
            assert abs(eig.sum()) < 1.e-10
            energy -= .5*np.mean(abs(eig))
            heat += np.mean(np.exp(-.5*eig**2/b))
    return energy/mesh**2,heat/mesh**2/b


def main():
    c = zeta32()/(sqrt(2)*pi**2)
    ref = reference(4096)
    assert abs(ref-reference(2048)) < 1.e-10
    limit = 1/(pi*np.tanh(2.))
    print("Target coefficient %.11f. Scaled heat at u=1/2 tends to %.11f." % (c,limit))
    print("Reference energy density %.12f." % ref)
    print("q    b=pi/q     Delta/b^1.5     Delta/(1-cos b)    heat/b       mesh difference")
    for q in (8,16,32,64,128,256):
        b = pi/q
        e,h = sample(q,4)
        e2,_ = sample(q,3)
        ratio = (e-ref)/b**1.5
        print("%3d  %.7f   %.10f    %12.7f       %.9f   %.3g" %
              (q,b,ratio,(e-ref)/(1-np.cos(b)),h,abs(e-e2)))
    assert abs(ratio-c)<.006 and abs(h-limit)<.006
    print("Two small shifted momentum meshes. These are diagnostics, with no certified errors.")


if __name__ == "__main__":
    main()
