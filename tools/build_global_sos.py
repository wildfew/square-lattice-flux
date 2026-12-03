"""Reconstruct a rational Gram certificate using NumPy, then replay with integers.

Usage: python -B tools/build_global_sos.py output.json
The checked-in certificate needs only verify_global_sos.py. Different floating
backends can select different valid Gram matrices. No file is overwritten.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
from collections import Counter
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import json
import sys
import numpy as np
from verify_global_sos import blocks, difference, replay, target, BASE


def tables():
    d, cs = {}, []
    for z in blocks():
        index = np.array([[d.setdefault(difference(a, b), len(d)) for b in z] for a in z])
        k = np.array([sum(w for p, w in a) for a in z]) % 4
        u = np.stack([1-k % 2, k % 2], axis=1)*(1-2*(k//2))[:, None]
        cs.append((index, u))
    return d, cs


def solve(d, cs, t, margin=.05):
    # Orthogonal projections on the complements of the two common null vectors.
    us = [u/np.sqrt((u*u).sum(axis=0)) for ix, u in cs]
    ids = np.concatenate([ix.ravel() for ix, u in cs])

    def image(y):
        return np.bincount(ids, np.concatenate([a.ravel() for a in y]), minlength=len(d))

    def project(a, u):
        b = a-u@(u.T@a)
        return b-(b@u)@u.T

    pp = [np.eye(len(u))-u@u.T for u in us]
    # Form A P A* without materializing the rectangular operator A.
    L = np.diag(np.bincount(ids).astype(float))
    for (ix, _), u in zip(cs, us):
        e = np.zeros((len(d), len(ix), 2))
        for k in range(2):
            np.add.at(e[:, :, k], (ix, np.arange(len(ix))[:, None]), u[:, k][None, :])
        E = e.reshape(len(d), -1)
        D = (u.T@e).reshape(len(d), -1)
        L += D@D.T-2*(E@E.T)
    w, v = np.linalg.eigh(L)
    f = v[:, w > 1.e-7]
    pinv = (f/w[w > 1.e-7])@f.T

    def lift(rhs):
        r = pinv@rhs
        return [project(r[ix], u) for (ix, _), u in zip(cs, us)]

    # Douglas-Rachford steps between the PSD cone and coefficient constraints.
    rhs = np.array([t.get(k, 0)/BASE for k in d])-margin*image(pp)
    g = lift(rhs)
    for i in range(2000):
        y = []
        for a in g:
            vals, e = np.linalg.eigh(a)
            pos = vals > 0
            y.append((e[:, pos]*vals[pos])@e[:, pos].T)
        ry = rhs-image(y)
        if i % 10 == 0:
            h = [a+b for a, b in zip(y, lift(ry))]
            if min(np.linalg.eigvalsh(a)[0] for a in h) > -.85*margin:
                print('Floating projection steps', i+1)
                return [a+margin*p for a, p in zip(h, pp)]
        delta = lift(2*ry+image(g)-rhs)
        g = [a+b for a, b in zip(y, delta)]
    raise ArithmeticError('Projection iteration did not reach the requested tolerance.')


def pivots(u):
    r, s = (np.flatnonzero(u[:, j])[0] for j in range(2))
    indices = [i for i in range(len(u)) if i not in (r, s)]
    reps = [(int(r if a else s), int(a*u[r, 0]+b*u[s, 1])) for a, b in u]
    return indices, reps


def triangular(cs, rank=466):
    # Record a sparse exact right inverse by column elimination.
    basis, cols = {}, {}
    for k, (ix, u) in enumerate(cs):
        ns, ps = pivots(u)
        for a, i in enumerate(ns):
            p, si = ps[i]
            for b, j in enumerate(ns[:a+1]):
                z, sj = ps[j]
                col = Counter()
                for h, l in [(ix[i, j], 1), (ix[i, z], -sj), (ix[p, j], -si), (ix[p, z], si*sj)]:
                    col[int(h)] += l
                d = {l: v for l, v in col.items() if v}
                rem = {}
                while d:
                    ip = max(d)
                    if ip not in basis:
                        v = d[ip]
                        basis[ip] = {j: F(t, v) if abs(v) != 1 else t*v for j, t in d.items()}
                        cols[ip] = ((k, a, b), v, rem)
                        break
                    v = d[ip]
                    rem[ip] = v
                    for j0, w in basis[ip].items():
                        t = d.get(j0, 0)-w*v
                        if t:
                            d[j0] = t
                        else:
                            d.pop(j0, None)
    assert len(basis) == rank
    return basis, cols


def exact(cs, d, t, y, scale=10**5):
    basis, cols = triangular(cs, len(d)-2)
    den = BASE*scale
    rhs = [int(t.get(z, 0))*scale for z in d]
    matrices = []
    for (ix, u), gg in zip(cs, y):
        ns, ps = pivots(u)
        a = np.rint(gg[np.ix_(ns, ns)]*den).astype(np.int64)
        a = np.tril(a)+np.tril(a, -1).T
        matrices.append(a.tolist())
        for ai, i in enumerate(ns):
            p, si = ps[i]
            for aj, j in enumerate(ns):
                z, sj = ps[j]
                v = int(a[ai, aj])
                rhs[ix[i, j]] -= v
                rhs[ix[i, z]] += sj*v
                rhs[ix[p, j]] += si*v
                rhs[ix[p, z]] -= si*sj*v
    coeff = {}
    for i in sorted(basis, reverse=True):
        v = rhs[i]
        coeff[i] = v
        for j, w in basis[i].items():
            rhs[j] -= v*w
    assert not any(rhs)
    fac = 1
    for i in reversed(cols):
        (k, a, b), v, rem = cols[i]
        val = F(coeff[i], v)
        for j, w in rem.items():
            coeff[j] -= val*w
        if a != b:
            val /= 2
        fac = lcm(fac, val.denominator)
        matrices[k][a][b] += val
        matrices[k][b][a] = matrices[k][a][b]
    return {'denominator': den*fac,
            'blocks': [[[int(c*fac) for c in r[:i+1]] for i, r in enumerate(a)] for a in matrices]}


if __name__ == '__main__':
    if len(sys.argv) != 2 or not __debug__:
        raise SystemExit('Usage: python -B tools/build_global_sos.py new-output.json')
    d, cs = tables()
    t = target()
    data = exact(cs, d, t, solve(d, cs, t))
    replay(data)
    with Path(sys.argv[1]).open('x', encoding='utf8') as f:
        json.dump(data, f, separators=(',', ':'))
        f.write('\n')
