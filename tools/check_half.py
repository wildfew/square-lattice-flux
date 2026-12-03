"""Stress-test the half-filled reflection proof on finite site matrices.

Uses NumPy only. No random sample or floating-point result is a proof step.
Run from the project root with python -B tools/check_half.py.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
from itertools import product
from math import pi, sqrt
import numpy as np

C = (9*pi-28)/(15*sqrt(5)*pi)


def adj(a):
    return a.conj().swapaxes(-1, -2)


def sq(a):
    return float(np.vdot(a, a).real)


def fro(a):
    return sqrt(sq(a))


def add(x, j, shape):
    y = list(x)
    y[j] = (y[j]+1) % shape[j]
    return tuple(y)


class Lattice:
    def __init__(self, shape, r, hopping):
        self.shape, self.r, self.a = shape, r, hopping
        self.sites = list(product(*(range(m) for m in shape)))
        self.nu = len(shape)
        self.ids = {x: np.arange(i*r, (i+1)*r) for i, x in enumerate(self.sites)}
        self.size = len(self.sites)*r
        self.eye = np.eye(r)
        self.scale = sum(hopping)-min(hopping)
        self.ref = self.reference()

    def reference(self):
        links = {}
        for x in self.sites:
            for j, length in enumerate(self.shape):
                sign = (-1)**sum(x[:j])
                if x[j] == length-1:
                    sign *= (-1)**(length//2-1)
                links[x, j] = sign*self.eye.astype(complex)
        return links

    def matrix(self, a):
        H = np.zeros((self.size, self.size), complex)
        for (x, j), v in a.items():
            y = add(x, j, self.shape)
            H[np.ix_(self.ids[x], self.ids[y])] = self.a[j]*v
        return H+H.conj().T

    def defects(self, a):
        S = [np.zeros(n) for n in self.shape]
        total = 0.
        for x in self.sites:
            for j in range(self.nu):
                for k in range(j):
                    p = a[x,j] @ a[add(x,j,self.shape),k]
                    q = a[x,k] @ a[add(x,k,self.shape),j]
                    # Equivalent to half ||I+W||_F^2, stable close to -I.
                    val = sq(p+q)*(self.a[j]*self.a[k])**2/2
                    S[j][x[j]] += val
                    S[k][x[k]] += val
                    total += val
        return total, S

    def fold(self, H, j, c):
        m = self.shape[j]//2
        layer = lambda i: np.concatenate([self.ids[x] for x in self.sites
                                          if x[j] == i % (2*m)])
        left = np.concatenate([layer(c-k) for k in range(m)])
        right = np.concatenate([layer(c+1+k) for k in range(m)])
        h = len(left)//m
        border = np.r_[0:h, (m-1)*h:m*h]
        A, B = H[np.ix_(left,left)], H[np.ix_(right,right)]
        cross = H[np.ix_(left,right)]
        U = np.eye(len(left), dtype=complex)
        U[np.ix_(border,border)] = cross[np.ix_(border,border)]/self.a[j]
        B = U @ B @ adj(U)
        P = np.zeros_like(cross)
        P[border,border] = self.a[j]
        assert fro(cross @ adj(U)-P) < 1.e-10
        return A, B, P, border, h, np.r_[left,right]

    def extract(self, H, perm):
        inverse = np.argsort(perm)
        h = H[np.ix_(inverse,inverse)]
        return {(x,j): h[np.ix_(self.ids[x],self.ids[add(x,j,self.shape)])]/self.a[j]
                for x,j in self.ref}

    def boundary(self, H, j, c, S, total, t, value):
        A, B, P, bd, h, perm = self.fold(H, j, c)
        minus = np.block([[A, P], [P, -A]])
        plus = np.block([[-B, P], [P, B]])
        children = [self.defects(self.extract(child, perm))[0] for child in (minus, plus)]
        m = self.shape[j]//2
        selected = S[c]+S[c+m]
        assert abs(total-selected-sum(children)/2) < 1.e-8
        gap = (logdet(minus,t)+logdet(plus,t))/2-value
        I = np.eye(len(A))
        X = self.a[j]*np.linalg.inv(t*I+1j*A)[np.ix_(bd,bd)]
        Y = self.a[j]*np.linalg.inv(t*I-1j*B)[np.ix_(bd,bd)]
        J = np.eye(len(X))
        graphs = (np.linalg.slogdet(J+adj(X)@X)[1]+np.linalg.slogdet(J+adj(Y)@Y)[1])/2
        graphs -= np.linalg.slogdet(J+adj(Y)@X)[1]
        assert abs(gap-graphs) < 2.e-9
        assert gap+2.e-9 >= sq(X-Y)/(2*(1+(self.a[j]/t)**2)**2)
        e = (X-Y)/self.a[j]
        d0 = sqrt(sq(e[:h,:h])+sq(e[h:,h:]))
        s = (self.scale/t)**2
        if s <= .2000000001:
            eta0 = 2*sqrt(selected)/self.a[j]
            beta = (1-5*s+2*s*s)/(1-s)**2
            assert d0*t*t*(1+3*s)**2+1.e-8 >= beta*eta0
            assert gap+2.e-9 >= kernel(t,self.scale)*selected
        return abs(gap-graphs)


def kernel(t, scale):
    v = 5*(scale/t)**2
    return 0. if v >= 1 else 2*((1-v)/(1+v))**2/t**4


def logdet(H,t):
    return np.linalg.slogdet(t*np.eye(len(H))+1j*H)[1]


def field(L, name, rng):
    def unitary():
        if L.r == 1:
            return np.array([[np.exp(1j*rng.uniform(-pi,pi))]])
        z = rng.normal(size=(L.r,L.r))+1j*rng.normal(size=(L.r,L.r))
        q,r = np.linalg.qr(z)
        return q @ np.diag(np.diag(r)/abs(np.diag(r)))
    data = {key:u.copy() for key,u in L.ref.items()}
    if name == "flat":
        return {key:L.eye.copy() for key in data}
    if name == "noise":
        return {key:u*np.exp(1.e-3j*rng.normal()) for key,u in data.items()}
    if name == "pair":
        data[next(iter(data))] = unitary()
    if name == "twist":
        for x,j in data:
            if x[j] == L.shape[j]-1 and j == 0:
                data[x,j] *= np.exp(.6j)
    if name == "haar":
        return {key:unitary() for key in data}
    if name == "gauge":
        g = {x:unitary() for x in L.sites}
        return {(x,j):g[x]@u@adj(g[add(x,j,L.shape)]) for (x,j),u in data.items()}
    if name == "stripe":
        for x,j in data:
            if j == 1:
                data[x,j] *= np.exp(.47j*(-1)**x[0])
    return data


def run():
    rng = np.random.default_rng(214002)
    tests = [((4,4),1,(1.,1.)), ((6,8),1,(1.,.41)), ((8,10),1,(1.,1.)),
             ((4,6),2,(.7,1.3)), ((6,6),3,(1.,1.)),
             ((4,4,4),1,(1.,.75,.5)), ((4,4,4),2,(.3,.7,1.2))]
    count = cuts = 0
    maxerr = 0.
    for shape, r, hopping in tests:
        L = Lattice(shape,r,hopping)
        HU = L.matrix(L.ref)
        ref = np.linalg.eigvalsh(HU)
        V = len(ref)
        records = []
        freqs = [w*L.scale for w in (.12,1.7,sqrt(5),2.5,3.3,6.)]
        for name in ("flat","gauge","noise","pair","twist","stripe","haar"):
            a = field(L,name,rng)
            H = L.matrix(a)
            val = np.linalg.eigvalsh(H)
            diff = (val[:V//2]-ref[:V//2]).sum()
            defect, seams = L.defects(a)
            assert abs(diff-.5*(abs(ref)-abs(val)).sum()) < 1.e-9
            assert diff+1.e-9 >= C*defect/L.scale**3
            if name == "gauge":
                assert abs(diff)<1.e-9 and defect<1.e-16
            elif name == "twist":
                assert diff > 1.e-9 and defect<1.e-16
            elif defect>1.e-10:
                records.append(L.scale**3*diff/defect)
            for t in freqs:
                value = logdet(H,t)
                assert logdet(HU,t)-value+1.e-9 >= kernel(t,L.scale)*defect
                for j,n in enumerate(shape):
                    m = n//2
                    c = int(np.argmax(seams[j][:m]+seams[j][m:]))
                    err = L.boundary(H,j,c,seams[j],defect,t,value)
                    maxerr = max(maxerr,err)
                    cuts += 1
            for beta in (.17,1.3,12.):
                free = (np.logaddexp(0.,-beta*ref)-np.logaddexp(0.,-beta*val)).sum()/beta
                rhs = 2*sum(kernel((2*l+1)*pi/beta,L.scale) for l in range(80))/beta
                assert free+1.e-9 >= rhs*defect
            count += 1
        print("shape",shape,"rank",r,"hopping",hopping,
              "minimum sampled scaled energy ratio %.9f" % min(records))
    print(count, "fields,", cuts, "cut-frequency checks.")
    print("Maximum direct reflection vs graph logdet discrepancy %.3g." % maxerr)
    print("Tested reference gauges, twists, single-bond changes, stripes, weak noise and Haar links.")
    print("Thermal tests use 80 positive frequencies for a partial lower bound.")
    print("Finite diagnostics only. No numerical diagonalization enters the proof.")


if __name__ == "__main__":
    run()
