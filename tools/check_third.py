"""Bloch-free site diagnostics at one third.  Does not establish a universal bound."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np

A=1.3017016744010421


def matrices(phi, rng):
    n=len(phi)
    raw=phi.copy()
    raw[0,0]-=raw.sum()
    row=raw.mean(axis=0)
    x=np.zeros_like(raw)
    y=x.copy()
    x[:,1:]=-np.cumsum(row)[:-1]
    y[1:,:]=np.cumsum(raw-row,axis=0)[:-1]
    x+=rng.uniform(-np.pi,np.pi)/n
    y+=rng.uniform(-np.pi,np.pi)/n
    assert np.max(abs(np.exp(1j*(x+np.roll(y,-1,0)-np.roll(x,-1,1)-y-phi))-1))<1.e-9
    h=np.zeros((n*n,n*n),complex)
    t=h.copy()
    u=np.arange(n*n).reshape(n,n)
    for axis,phase in enumerate([x,y]):
        h[u,np.roll(u,-1,axis)]=np.exp(1j*phase)
        t[u,np.roll(u,-3,axis)]=np.exp(1j*sum(np.roll(phase,-k,axis) for k in range(3)))
    return h+h.conj().T,t+t.conj().T


def components(x,t):
    y=2*np.sqrt(2)*np.cos(np.arccos(t/np.sqrt(32))/3)
    d=3*y*y-6
    c=(y-A)/d**2
    b=(1-6*y*(y-A)/d)/d**2
    return (x*x+y*x+y*y-6)**2*(c+b*(x-y)),(y-A)/3,c+y*b,b


def check(phi,rng):
    n=phi.size
    z=np.exp(1j*phi)
    h=sum(np.mean(abs(1+z+np.roll(z,1,j).conj())**2) for j in (0,1))/4
    delta=sum(np.mean(1-(z*np.roll(z,1,j)*np.roll(z,-1,j)).real) for j in (0,1))/2
    big=np.mean(1-np.cos(sum(np.roll(phi,(i,j),(0,1)) for i,j in np.ndindex((3,3)))))
    H,T=matrices(phi,rng)
    eig,V=np.linalg.eigh(H)
    t,U=np.linalg.eigh(T)
    x=eig[:,None]
    weights=abs(V.conj().T@U)**2/n
    k=H@H@H-6*H-T
    assert abs(np.vdot(k,k).real/n-24*h)<1.e-9
    p,s,c,b=components(x,t)
    u,v=x/4,t/4
    P=-2474+6980*u**2-7254*u**4+2681*u**6-1439*u*v+611*u**3*v+165*v**2
    e=(x**3-6*x-t)**2*P
    assert ((p+components(-x,-t)[0]+2*e*1.e-6-np.maximum(abs(x)-A,0))).min()>-1.e-9
    paired=np.sum(weights*e)
    # The two mixed monomials require the order H^i R T R.
    r0=k
    r1=H@k/4
    r2=H@r1/4
    r3=H@r2/4
    rt=k@T/4
    direct=(-2474*np.vdot(k,k)+6980*np.vdot(r1,r1)-7254*np.vdot(r2,r2)
            +2681*np.vdot(r3,r3)-1439*np.vdot(r1,rt)+611*np.vdot(r3,rt)+165*np.vdot(rt,rt)).real/n
    assert abs(direct-paired)<2.e-8
    residual=(5606*delta-15201*h-950*big-paired)*1.e-6
    assert residual>-1.e-10
    # Displacement reduction of the full interpolant.
    val=np.sum(weights*p)
    h4=H@H@H@H
    diag=np.real(h4.diagonal())-24
    shift=(h4@H-10*T)*(abs(T)>.5)
    alt=s.mean()+(diag@((abs(U)**2)@c)+np.vdot((U*b)@U.conj().T,shift).real)/n
    assert abs(alt-val)<1.e-10
    cost=-np.minimum(eig+A,0).mean()
    assert cost<=val+1.e-6*paired+1.e-10
    return h,abs(paired-direct),abs(alt-val),residual,.3762807619287562-cost


if __name__=='__main__':
    n=18
    rng=np.random.default_rng(350642)
    base=np.full((n,n),2*np.pi/3)
    r=rng.normal(size=base.shape)
    patch=base.copy()
    patch[:6]*=-1
    tests=[('uniform',base),('flat',base*0),('pi',base*1.5),('walls',patch),
           ('half-step',base+.4*(-1.)**np.indices(base.shape).sum(axis=0))]
    tests+=[('noise-%g'%s,base+s*(r-r.mean())) for s in (.0001,.01,.1,1.,3.)]
    print('L=18   field      h          mixed error    trace error    Gram slack     finite excess')
    for name,phi in tests:
        print('%12s  %.6e   %.2e       %.2e       %+.7e   %+.7e'%(name,*check(phi,rng)))
    print('The last column includes winding corrections. Numerical diagnostics only.')
