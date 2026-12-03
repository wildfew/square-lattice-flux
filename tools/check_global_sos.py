"""Numerical consistency test of the analytic chain on finite site matrices."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
from check_coarse_trace import finite_matrices, fields, np


def compare(phi, rng):
    n = phi.size
    H, T = finite_matrices(phi, rng)
    I = np.eye(n)
    K = H@H-4*I
    R = K@K-12*I-T
    a = 1.7558798909781655
    q, v = np.linalg.eigh(K)
    z, w = np.linalg.eigh(12*I+T)
    prob = abs(v.conj().T@w)**2/n
    q = q[:, None]
    t = np.sqrt(z)
    s = np.sqrt(4+t)
    c = 1/(16*t*s)
    b = (c-(s-a)/(8*z))/t
    P = (q+t)**2*(c+b*(q-2*t))
    cubic = (prob*P).sum()
    reward = np.maximum(np.sqrt(np.maximum(0, q+4))-a, 0).mean()/2
    actual = -np.minimum(np.linalg.eigvalsh(H)+a, 0).mean()
    assert abs(reward-actual) < 1.e-10
    u, v = (q-4)/8, (z-12)/4
    poly = 32.55+78.02*u-116.76*u**2+55.43*u**3-40.44*v+38.1*v**2
    assert (P+1.e-6*poly*(q*q-z)**2-np.maximum(np.sqrt(np.maximum(0, q+4))-a, 0)/2).min() > -1.e-10
    paired = (prob*poly*(q*q-z)**2).sum()
    U = (K-4*I)/8
    Y = U@R
    M = np.vdot(R, R).real/n
    V = T@R/4
    base = 32.55*M+(78.02*np.vdot(R, Y)-116.76*np.vdot(Y, Y)
                     +55.43*np.vdot(Y, U@Y)-40.44*np.vdot(R, V)).real/n
    err = abs(paired-base-38.1*np.vdot(V, V).real/n)
    assert err < 1.e-7
    L = len(phi)
    sites = np.indices(phi.shape).reshape(2, -1)
    dist = abs((sites[:, :, None]-sites[:, None, :]+L//2) % L-L//2).sum(axis=0)
    outer = (abs(R[dist == 4])**2).sum()/n
    cap = base+38.1*(M/4+outer/8)
    assert cap+1.e-7 >= paired
    h = sum(np.mean(1+np.cos(phi+np.roll(phi, 1, i)))/2 for i in (0, 1))
    ti = sum(np.mean(3*np.cos(phi)+np.cos(phi+np.roll(phi, 1, i)+np.roll(phi, -1, i)))/2
             for i in (0, 1))
    d = h+np.mean(np.cos(phi)**2)
    grain = 18300*h+1920*(2*h-ti)
    assert grain-cap-500*d > -1.e-7
    angles = 2*np.pi*np.arange(128)/128
    cos = 2*np.cos(angles)
    ref = np.mean(np.sqrt(4+np.sqrt(12+cos[:, None]+cos)) - a)/4
    xi = 1.e5*(4/11)**((L-6+3)//4)
    assert ref-cubic+xi >= grain/1.e6-1.e-9
    return err, ref-actual, d, (grain-cap-500*d)/1.e6, ref-cubic-grain/1.e6


if __name__ == '__main__':
    rng = np.random.default_rng(762603)
    L = 26
    group = [('flat', np.zeros((L, L)))]+list(fields(L, rng))
    for name, phi in group:
        err, drift, d, slack, curved = compare(phi, rng)
        print(name, 'paired error %.2e, finite grand excess %+.8e, d %.7f, Gram slack %.8f, cubic slack %+.7g'
              % (err, drift, d, slack, curved))
    print('Finite values include twist errors. This diagnostic does not prove the inequalities.')
