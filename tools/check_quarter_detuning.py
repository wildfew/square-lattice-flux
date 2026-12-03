"""Bloch diagnostic at rational mean fields, separate from the rigorous walk bound."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np

a = 1.755879890978165
ref = .24335001593808608


def ratio(p,q,t,N):
    # j=x+y, m=y. Both positive hops increase j, with m increasing on vertical hops.
    B = 2*np.pi*p/q
    if q%2:
        q *= 2
    j = np.arange(q)
    v = 4*np.pi/q*(np.arange(N)+.237)/N
    w = 2*np.pi*(np.arange(N)+.133)/N
    z = 1+np.exp(1j*(v[:,None]+B*j-t/2*(-1.)**j))
    s = q//2
    A = np.zeros((N,N,s,s),complex)
    i = np.arange(s)
    A[:,:,i,i] = z[:,None,::2]
    A[:,:,(i+1)%s,i] += z[:,None,1::2].conj()
    A[:,:,0,-1] *= np.exp(1j*w[None,:])
    val = np.linalg.svd(A,compute_uv=False)
    g = .5*(1+np.cos(2*B)*np.cos(2*t))
    h = 1+np.cos(2*B)
    return (ref-np.maximum(val-a,0).sum(-1).mean()/q)/(g+h)


if __name__ == '__main__':
    print("p/q   t     two angular meshes")
    for p,q,t in [(1,4,.72),(8,33,.72),(7,27,.81),(8,31,.76),(9,35,.72),(10,39,.68)]:
        x,y = [ratio(p,q,t,n) for n in ((64,96) if q==4 else (7,13))]
        print("%d/%d %.3f %.11f %.11f"%(p,q,t,x,y))
        assert abs(x-y)<1.e-6
        if q==35:
            assert .003609<y<.003610
    print("Rational examples only. The rigorous witness uses different, exact phases.")
