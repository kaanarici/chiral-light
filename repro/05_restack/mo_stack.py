"""Two layers modelled with diagonal in-plane permittivity, variable scalar spacer, normal incidence."""
import numpy as np
from moo_data import load_mo,ANG
tensor=load_mo()['fig1B']
def dielectric(w):
    w=np.asarray(w)
    assert np.all(w>=tensor[0,0]) and np.all(w<=tensor[-1,0])
    return np.stack([np.interp(w,tensor[:,0],tensor[:,k]+1j*tensor[:,k+1]) for k in [1,3]],-1)
def slab(w,d,n):
    x=(2*np.pi*np.asarray(d)/w)[...,None]*n
    return np.cos(x),-1j*np.sin(x)
def joined(w,d1=55.,d2=165.,gap=0.,ng=1.,ni=1.,no=1.45,n1=None,n2=None,left=False):
    n=np.sqrt(dielectric(w)) if n1 is None else n1
    m=n if n2 is None else n2
    a,f=slab(w,d1,n);c,h=slab(w,d2,m)
    L=ni*a+n*f;B=a+ni*f/n
    C=c+no*h/m;D=no*c+m*h
    if gap is not None:
        x=2*np.pi*np.asarray(gap)*ng/w
        u,v=np.cos(x)[...,None],np.asarray(-1j*np.sin(x))[...,None]
        C,D=u*C+v*D/ng,u*D+v*C*ng
    coef=(L[...,None]*C[...,None,:]+B[...,None]*D[...,None,:])/(2*np.sqrt(ni*no))
    if left:return L,B,C,D,coef
    return coef

def field(U,theta):
    q=np.deg2rad(theta)
    c=np.cos(q);s=np.sin(q)
    p,q,r,t=[U[...,i,j] for i in range(2) for j in range(2)]
    h=p*t*c**2+r*q*s**2
    return np.stack([c*t,s*q,-s*r,c*p],-1).reshape((*h.shape,2,2))/h[...,None,None]
def layers(w,theta,*args,**kw):
    return field(joined(w,*args,**kw),theta)
H=np.array([[1.,1.],[1j,-1j]])/np.sqrt(2)
def powers(T):
    f=(abs(T@H)**2).sum(-2)
    b=(abs(T.swapaxes(-1,-2)@H.conj())**2).sum(-2)
    return np.stack([f,b],-2)
def zcd(T):
    P=powers(T)
    return (P[...,0]-P[...,1])/P.sum(-1)
