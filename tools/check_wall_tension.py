"""Evaluate the finite eight-site formula for straight-wall line tension (NumPy)."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np


def bands(columns,nmesh):
    angles=2*np.pi*(np.arange(nmesh)+.371)/nmesh
    sites=np.arange(8)
    H=np.zeros((nmesh,8,8))
    H[:,sites,sites]=2*np.cos(angles[:,None]+np.pi/2*np.array(columns))
    H[:,sites,(sites+1)%8]=1
    H[:,(sites+1)%8,sites]=1
    return np.sort(np.linalg.eigvalsh(H).ravel())


def evaluate(nmesh):
    wall=bands([0,1,2,3,0,-1,-2,-3],nmesh)
    uniform=bands(list(range(8)),nmesh)
    occ=2*nmesh
    mu=(wall[occ]+wall[occ-1])/2
    assert -2.61<mu<-1.09
    tau=(wall[:occ].sum()-uniform[:occ].sum())/nmesh
    return mu,tau


if __name__=="__main__":
    print("angular samples, optimizing chemical potential, cost of both walls, cost per wall")
    for n in [1024,4096,16384,65536]:
        mu,tau=evaluate(n)
        print(f"{n:6d}  {mu:+.9f}  {tau:.10f}  {tau/2:.10f}")

