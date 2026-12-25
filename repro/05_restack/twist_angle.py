"""Normalized circular contrast versus twist for two fixed linear frames.
Minimax fits are bounded by closed inequalities. Rows are wavelengths.
"""
import numpy as np

def trig(ang):
    s=np.sin(np.deg2rad(2*np.asarray(ang,float)))
    c=np.cos(np.deg2rad(2*np.asarray(ang,float)))
    return np.where(abs(s)<1.e-14,0,s),c

def curve(a,b,ang):
    s,c=trig(ang)
    return np.asarray(a)[...,None]*s/(1+np.asarray(b)[...,None]*c)

def angular_range(y,ang,t,return_interval=False):
    # shape last dimension angles; allow multiple faces via caller.
    s,c=trig(ang)
    h=np.sign(s);zero=h==0
    s=np.where(zero,1.,abs(s))
    t=np.broadcast_to(np.asarray(t),y.shape[:-1])
    v=y*h
    lb=(v-t[...,None])/s
    ub=(v+t[...,None])/s
    # For each pair the lower on a cannot exceed the upper.
    # The admissible beta is an interval. Rows with sin=0 are
    # checked separately; y=0 there is compulsory.
    lb=lb[...,~zero];ub=ub[...,~zero];c=c[~zero];s=s[~zero]
    good=(abs(y[...,zero])<=t[...,None]).all(-1)
    m=(lb*c)[...,None]-(ub*c)[...,None,:]
    z=ub[...,None,:]-lb[...,None]
    w=z/np.where(m==0,1,m)
    low=np.max(np.where(m<0,w,-1.),axis=(-2,-1))
    high=np.min(np.where(m>0,w,1.),axis=(-2,-1))
    good&=~np.any((m==0)&(z<0),axis=(-2,-1))
    # All lower/upper intervals must also intersect the unit disk.
    u=np.maximum(0,np.maximum(lb,-ub))
    q=1-(u*s)**2
    good&=np.all(q>=0,axis=-1)
    r=np.sqrt(np.maximum(q,0.))
    low=np.maximum(low,np.max((-u*u*c-r)/(1+u*u*c*c),axis=-1))
    high=np.minimum(high,np.min((-u*u*c+r)/(1+u*u*c*c),axis=-1))
    ok=good&(high>=low)
    if return_interval:return ok,low,high
    return ok

def minimax(y,angles,steps=46):
    y=np.asarray(y,float)
    assert np.isfinite(y).all()
    lo=np.zeros(y.shape[:-1]);hi=np.max(abs(y),axis=-1)
    for _ in range(steps):
        t=(lo+hi)/2
        ok=angular_range(y,angles,t)
        lo=np.where(ok,lo,t);hi=np.where(ok,t,hi)
    ok,b0,b1=angular_range(y,angles,hi+1e-12,True)
    assert np.all(ok)
    b=(b0+b1)/2
    s,c=trig(angles);nz=s!=0
    g=(1+b[...,None]*c[nz])/abs(s[nz])
    vp=y[...,nz]*np.sign(s[nz])
    u=np.sqrt(np.maximum(0,1-b*b))
    a0=np.maximum(-u,np.max((vp-hi[...,None])*g,axis=-1))
    a1=np.minimum(u,np.min((vp+hi[...,None])*g,axis=-1))
    a=(a0+a1)/2
    fit=curve(a,b,angles)
    assert np.max(abs(fit-y)-hi[...,None])<1e-8
    return hi,a,b
