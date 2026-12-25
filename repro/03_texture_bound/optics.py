"""Normal incidence, exp(-i omega t). E and impedance-scaled H. Vacuum wavelength in nm."""
import numpy as np
THETA = np.arange(.5, 90.)
J=np.array([[0.,-1],[1,0]])
I=np.eye(2)
Q=np.block([[0*I,-J],[J,0*I]])
C=np.array([[1,1],[1j,-1j]])/np.sqrt(2)
R=np.array([0,1,3,4])
Z=np.array([2,5])
AIR=1.
SUPPORT=1.52
HOST=2.2

def inv2(a):
    b,c,d,e=(a[...,j,k] for j,k in ((0,0),(0,1),(1,0),(1,1)))
    return np.stack((e,-c,-d,b),axis=-1).reshape(a.shape)/(b*e-c*d)[...,None,None]

def rotation(chi,phi=0.,roll=0.):
    # Rz(phi) Ry(chi) Rz(roll). chi in degrees, other angles in radians.
    t,p,r=np.broadcast_arrays(np.radians(chi),phi,roll)
    a,b=np.cos(t),np.sin(t)
    c,d=np.cos(p),np.sin(p)
    e,f=np.cos(r),np.sin(r)
    return np.stack((c*a*e-d*f,-c*a*f-d*e,c*b,
                     d*a*e+c*f,-d*a*f+c*e,d*b,-b*e,b*f,a),-1).reshape(t.shape+(3,3))

def medium(indices,K,rot):
    """Reciprocal Pasteur tensors. Minimum positive magnetic completion for each loss block."""
    ep=indices**2
    if np.any(ep.imag<0) or np.any((ep.imag==0)&(K.imag!=0)): raise ValueError('nonpassive input')
    mu=1+1j*np.divide(K.imag**2,ep.imag,out=np.zeros_like(K.imag),where=ep.imag!=0)
    def turn(diag):return (rot*diag[...,None,:])@rot.swapaxes(-1,-2)
    e,m,k=map(turn,(ep,mu,1j*K))
    return np.concatenate([np.concatenate([e,k],-1),np.concatenate([-k,m],-1)],-2)

def schur(mat):
    tt=mat[...,R[:,None],R]
    tz=mat[...,R[:,None],Z]
    zt=mat[...,Z[:,None],R]
    zz=mat[...,Z[:,None],Z]
    return Q@(tt-tz@inv2(zz)@zt)

def generator(no,ne,kp,ka,chi,phi=0.,roll=0.,biax=(0,0)):
    """kp is the in-plane Pasteur coefficient, ka is along the layer normal."""
    dn,dk=biax
    n=np.stack(np.broadcast_arrays(no+dn,no-dn,ne),-1)
    k=np.stack(np.broadcast_arrays(kp+dk,kp-dk,ka),-1)
    return schur(medium(n,k,rotation(chi,phi,roll)))

def propagate(m,q):
    """Right-to-left transfer exp(-i q M), by Cayley-Hamilton with paired +/- roots."""
    m2=m@m
    tr=lambda x:np.trace(x,axis1=-2,axis2=-1)
    mean=tr(m2)/4
    gap=np.sqrt(tr(m2@m2)/4-mean**2+0j)
    z,w=mean+gap,mean-gap
    a,b=np.sqrt(z),np.sqrt(w)
    ca,cb=np.cos(q*a),np.cos(q*b)
    sa,sb=-1j*np.sin(q*a)/a,-1j*np.sin(q*b)/b
    small=abs(gap)<1.e-5
    denom=2*np.where(small,1,gap)
    s=np.sqrt(mean)
    dc=np.where(small,-q*np.sin(q*s)/(2*s),(ca-cb)/denom)
    ds=np.where(small,-1j*(q*s*np.cos(q*s)-np.sin(q*s))/(2*s**3),(sa-sb)/denom)
    expand=lambda x:x[...,None,None]
    diff=m2-expand(mean)*np.eye(4)
    return (expand((ca+cb)/2)*np.eye(4)+expand(dc)*diff+
            expand((sa+sb)/2)*m+expand(ds)*(diff@m))

def channels(f,left,right):
    # Flux normalized. Forward and reverse input/output bases share lab x,y.
    e,h=f[...,:2,:], f[...,2:,:]
    a,b=(e-J@h/left)*.5,(e+J@h/left)*.5
    A=a[...,:2]+a[...,2:]@(right*J)
    B=a[...,:2]-a[...,2:]@(right*J)
    D=b[...,:2]+b[...,2:]@(right*J)
    t=inv2(A)
    return t*np.sqrt(right/left),D@t,-t@B

def helicity(f,left,right):
    """Power blocks T+, R+, R-, T-. Azimuthal average closes on the (I,V) Mueller sector."""
    t,r,s=channels(f,left,right)
    tf=abs(C.conj().T@t@C)**2
    rf=abs(C.T@r@C)**2
    rb=abs(C.conj().T@s@C.conj())**2
    return np.stack([tf,rf,rb,tf.swapaxes(-1,-2)],axis=-3)

def join(a,b):
    """Incoherent adding with geometric sum of all return trips in the intervening medium."""
    t,r,s,u=np.moveaxis(a,-3,0)
    T,Rr,S,U=np.moveaxis(b,-3,0)
    # Sum the two paths with identical rounding under helicity exchange.
    # BLAS fused multiply-add otherwise breaks the symmetry at about 1 ulp per join.
    def mm(l,r):
        return l[..., :,0:1]*r[...,0:1,:]+l[..., :,1:]*r[...,1:,:]
    x=mm(inv2(I-mm(s,Rr)),t)
    y=mm(inv2(I-mm(Rr,s)),U)
    return np.stack([mm(T,x),r+mm(mm(u,Rr),x),S+mm(mm(T,s),y),mm(u,y)],-3)

def average(f,p,N,sub=SUPPORT,host=HOST):
    # f has axes (..., angle, 4,4), p has (...,sample,angle)
    def layer(l,r):
        h=helicity(f,l,r)
        return (p@h.reshape(h.shape[:-3]+(16,))).reshape(np.broadcast_shapes(p.shape[:-2],h.shape[:-4])+(p.shape[-2],4,2,2))
    if N==1: return layer(AIR,sub)
    a=layer(AIR,host)
    if N>2:
        mid=layer(host,host)
        for _ in range(N-2): a=join(a,mid)
    return join(a,layer(host,sub))

def observe(power,sub=SUPPORT):
    ref=4*AIR*sub/(AIR+sub)**2
    tr=power[...,[0,3],:,:].sum(-2)/ref
    A=-np.log10(tr.mean(-1))
    delta=np.log10(tr[...,1]/tr[...,0])
    od=A.mean(-1)
    cd=delta.mean(-1)
    return dict(OD=od,deltaOD=cd,CD_mdeg=32980*cd,g=1000*cd/od,
                front_back=32980*delta,T_over_blank=tr)

def simulate(p,N,d,no,ne,kp,ka,wl=500.,sub=SUPPORT,host=HOST,angles=THETA,roll=0.,biax=(0,0)):
    # Batch scalars over all angles. Input scale may be complex.
    d,no,ne,kp,ka,wl=[np.asarray(v)[...,None] for v in (d,no,ne,kp,ka,wl)]
    m=generator(no,ne,kp,ka,angles,roll=roll,biax=biax)
    f=propagate(m,2*np.pi*d/(N*wl))
    return observe(average(f,p,N,sub,host),sub)

def individual(d,no,ne,kp,ka,wl=500.,sub=SUPPORT,angles=THETA):
    f=propagate(generator(no,ne,kp,ka,angles),2*np.pi*d/wl)
    return observe(helicity(f,AIR,sub),sub)

