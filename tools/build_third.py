"""Reconstruct a rational Gram certificate using NumPy, then replay with integers.

Usage: python -B tools/build_third.py output.json
The checked-in certificate needs only verify_third.py. Different floating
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
from verify_third import constraints, reduction, target, edge_target, replay

def tables(edge):
    d,cs={},[]
    for table,u in constraints(edge):
        ix=np.array([[d.setdefault(k,len(d)) for k in row] for row in table])
        cs.append((ix,np.array(u)))
    return d,cs

def prep(d,cs):
    us=[np.linalg.qr(u*1.)[0] for ix,u in cs]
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
    def tryit(t,margin=.1,ntry=500,verbose=False):
        assert set(t)<=set(d)
        rhs=np.array([float(t.get(k,0)) for k in d])-margin*image(pp)
        g=lift(rhs)
        assert np.linalg.norm(rhs-image(g))<1.e-4
        for i in range(ntry):
            y=[]
            for a in g:
                vals,e=np.linalg.eigh(a)
                pos=vals>0
                y.append((e[:,pos]*vals[pos])@e[:,pos].T)
            ry=rhs-image(y)
            if i%10==0:
                h=[a+b for a,b in zip(y,lift(ry))]
                m=min(np.linalg.eigvalsh(a)[0] for a in h)
                if verbose and (i%100==0 or i==ntry-10):print(i,m,np.linalg.norm(ry))
                if m>-.85*margin:
                    print('PASS',i+1,'margin',margin,'worst',m)
                    return [a+margin*p for a,p in zip(h,pp)]
            delta=lift(2*ry+image(g)-rhs)
            g=[a+b for a,b in zip(y,delta)]
        raise ArithmeticError('No interior Gram matrix located.')
    return tryit

def rows(u):
    return reduction(list(map(tuple,u.tolist())))

def column(ix,f,g):
    a=Counter()
    for i,x in f:
        for j,y in g:a[int(ix[i,j])]+=x*y
    return {i:v for i,v in a.items() if v}

def triangular(cs):
    basis,cols={},{}
    for k,(ix,u) in enumerate(cs):
        red=rows(u)
        for a,f in enumerate(red):
            for b,g in enumerate(red[:a+1]):
                d=column(ix,f,g)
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

    return basis,cols

def exact(cs,d,t,y):
    basis,cols=triangular(cs)
    den=lcm(*(F(v).denominator for v in t.values()))*10**9
    rhs=[int(den*t.get(z,0)) for z in d]
    matrices=[]
    for (ix,u),a in zip(cs,y):
        red=rows(u)
        sel=[r[0][0] for r in red]
        r=np.rint(a[np.ix_(sel,sel)]*den).astype(np.int64)
        p=(np.tril(r)+np.tril(r,-1).T).tolist()
        matrices.append(p)
        for i,f in enumerate(red):
            for j,g in enumerate(red):
                for k,val in column(ix,f,g).items():rhs[k]-=val*p[i][j]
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



def generate():
    result={}
    for name,edge,margin in [('edge',True,.00015),('short',False,.2)]:
        d,cs=tables(edge)
        t=edge_target() if edge else target()
        y=prep(d,cs)(t,margin,2000)
        result[name]=exact(cs,d,t,y)
    replay(result)
    return result


if __name__=='__main__':
    if len(sys.argv)!=2 or not __debug__:
        raise SystemExit('Use python -B tools/build_third.py new-output.json')
    data=generate()
    with Path(sys.argv[1]).open('x',encoding='utf8') as f:
        json.dump(data,f,separators=(',',':'))
        f.write('\n')
