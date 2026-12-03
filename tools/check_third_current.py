"""One-third column currents and curvatures. Optional numerical diagnostics."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

R = 2/(4*np.sqrt(2)-2+np.sqrt((4*np.sqrt(2)-2)**2-4))
A = [0, 2, 2*np.sqrt(2)]


def test(k, r, alpha, beta):
    a, n = k+2, 3*k+r
    u = (2*np.pi*np.arange(a)+alpha)/a
    v = (2*np.pi*np.arange(n)+beta)/n
    t = v[:, None]+2*np.pi*np.arange(3)/3
    h = np.zeros((a,n,3,3), complex)
    h[:,:,range(3),range(3)] = 2*np.cos(t)
    h[:,:,0,1] = h[:,:,1,2] = h[:,:,1,0] = h[:,:,2,1] = 1
    h[:,:,2,0] = np.exp(1j*u[:, None])
    h[:,:,0,2] = h[:,:,2,0].conj()
    val, vec = np.linalg.eigh(h)
    z = val[:,:,0]
    D = 3*z*z-6
    assert (z < -1.99).all() and (val[:,:,1] > -.74).all()
    np.testing.assert_allclose(z**3-6*z, 2*np.cos(u[:,None])+2*np.cos(3*v), atol=1.e-12)
    # Compare the cofactor formula to independent spectral projections.
    C = z[:,:,None]**2+2*z[:,:,None]*np.cos(t)+2*np.cos(2*t)-2
    proj = abs(vec[:,:,:,0])**2
    np.testing.assert_allclose(proj,C/D[:,:,None],atol=1.e-12)
    g = np.mean(-2*np.sin(t)*proj,axis=(0,1))/3
    g -= g.mean()
    lead = (A[r]-R*A[3-r])/(12*np.pi*np.sqrt(3*np.sqrt(2)))
    g0 = lead*R**k/k*np.sin(beta+2*np.pi*r*np.arange(3)/3)
    # Second perturbation formula on the two-dimensional mean-zero space.
    def Hess(w):
        first = -2*np.sin(t)*w
        second = -2*np.cos(t)*w**2
        trans = np.einsum("anij,ani,ni->anj", vec[:,:,:,1:].conj(),vec[:,:,:,0],first)
        return np.mean(np.sum(proj*second,axis=2)+2*np.sum(
            abs(trans)**2/(z[:,:,None]-val[:,:,1:]), axis=2))/3
    H = [Hess(np.array([1,-1,0])/np.sqrt(2)),Hess(np.array([1,1,-2])/np.sqrt(6))]
    return g@g0/(g0@g0),np.linalg.norm(g-g0)/np.linalg.norm(g0),min(H),max(H)


if __name__ == "__main__":
    print('k  r    amplitude ratio    relative error   two curvatures')
    for r in (1,2):
        for k in (4,8,12,16,19):
            out = test(k,r,1.11,.73)
            print('%2d %2d   %12.7f      %12.7f    %.9f %.9f' % (k,r,*out))
            assert out[2] > 0
    print('Small currents lose relative accuracy to roundoff. Diagnostic only.')
