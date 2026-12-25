"""First harmonic ratios allowing non-coaxial zones or angular offsets.
Exact determinant certificate for independent errors at selected angles.
"""
import numpy as np
from itertools import product
from scipy.optimize import linprog,brentq
from twist_pair import points,trig
A=np.arange(-90.,90.,15)

def trig3(ang):
    s,c=trig(ang)
    return np.stack([np.ones_like(s),s,c],-1)

def table(y,ang,k,t):
    H=trig3(ang)
    b=np.r_[y+t,-y+t]
    return np.c_[np.r_[H,-H][:,k:],-b[:,None]*np.tile(H[:,1:],(2,1))],b

def ratio(j,angles):
    a=trig3(angles)
    return a@j[:3]/(1+a[...,1:]@j[3:])

def error(j,y,angles):
    return np.asarray(ratio(j,angles))-y

def optimum(y,ang,k):
    lo=0.;hi=1.
    for _ in range(37):
        t=(lo+hi)/2
        M,b=table(y,ang,k,t)
        q=linprog(np.zeros(5-k),A_ub=M,b_ub=b,bounds=[(-1.,1.)]*(5-k),
          options=dict(primal_feasibility_tolerance=1.e-10,dual_feasibility_tolerance=1.e-10))
        if q.success:hi=t;j=np.r_[np.zeros(k),q.x]
        else:lo=t
    assert abs(abs(error(j,y,ang)).max()-hi)<1e-8
    assert all(a[0]-np.linalg.norm(a[1:])>0 for a in [np.r_[1,j[3:]]+s*j[:3] for s in [-1,1]])
    return hi,j

def move(j,y,ang,e):
    # For every row independently choose a best displacement at the current coefficients.
    o=ang.copy()
    a,b,c,d,f=j
    # derivative numerator = b*c_theta - c*s_theta + b*f-c*d - a*(d*c_theta - f*s_theta)
    phi=np.arctan2(a*f-c,b-a*d)
    delta=np.arccos(np.clip((c*d-b*f)/np.hypot(b-a*d,a*f-c),-1,1))
    for i,h in enumerate(ang):
        test=[h-e,h+e]
        for u in [phi-delta,phi+delta]:
            z=(np.rad2deg(u)*.5-h+90)%180-90
            if abs(z)<e:test.append(h+z)
        r=error(j,y[i],test)
        if r.min()<0<r.max():
            o[i]=brentq(lambda t:error(j,y[i],t),*sorted([test[r.argmin()],test[r.argmax()]]))
        else:o[i]=test[np.argmin(abs(r))]
    return o

def try_shift(y,ang,k,e):
    o=ang.copy()
    best=10
    for i in range(8):
        hi,j=optimum(y,o,k)
        new=move(j,y,ang,e)
        t=max(abs(error(j,y,new)))
        if t<best:best=t;bestj=j;bestang=new
        if max(abs(new-o))<1e-6:break
        o=new
    r=error(bestj,y,bestang)
    active=np.flatnonzero(abs(r)>best-1.e-6)
    return best,bestj,bestang,active,np.sign(r[active])

def supports(z,y,k,e):
    t,j,ang,idx,signs=z
    u=trig3(A[idx])
    E=np.stack([trig3(A[idx]-e),trig3(A[idx]+e),u/np.array([1,np.cos(np.deg2rad(2*e)),np.cos(np.deg2rad(2*e))])],1)
    N=len(signs)
    assert N==6-k
    H=E[np.arange(N),np.array(list(product(range(3 if e else 1),repeat=N)))]
    def check(t):
        b=(signs*y[idx]+t)*np.ones_like(H[:,:,0])
        M=np.concatenate([H[:,:,k:]*signs[None,:,None],-H[:,:,1:]*b[:,:,None],b[:,:,None]],-1)
        v=np.stack([(-1)**i*np.linalg.det(np.delete(M[:,:,:-1],i,axis=1)) for i in range(N)],-1)
        c=np.sign(v[0,0])
        return (v*c).min(),float((-c*np.sum(v*b,-1)).min())
    lo=0.;hi=t
    for _ in range(34):
        u=(lo+hi)/2
        if min(check(u))>0:lo=u
        else:hi=u
    return lo,check(lo)
