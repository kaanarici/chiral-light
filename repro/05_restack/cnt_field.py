"""Reconstruct ordered carbon nanotube stacks. The input is the fitted permittivity
of Fig. 3d. Polarization amplitudes normalized to unit normal power."""
from cnt_data import *
from polarization import I,J,mueller,project
from scipy.linalg import expm,logm
from numpy.linalg import norm
from scipy.optimize import least_squares
hc=1239.8419843320026
mdeg=180000/np.pi

def silica(E):
    w=hc/E*.001
    assert w.min()>.21 and w.max()<3.71
    return np.sqrt(1+sum(b*w*w/(w*w-c*c) for b,c in zip([.6961663,.4079426,.8974794],[.0684043,.1162414,9.896161])))
def tensor(data):
    E,p,q,g,h=data['eps'].T
    return E,np.column_stack([p+1j*g,q+1j*h])

def medium(b,E):
    if isinstance(b,str):
        if b=='silica':return silica(E)
        raise ValueError(b)
    return np.ones_like(E)*b

def rot(a):return np.cos(a)*I+np.sin(a)*J

def transmit(E,eps,count=1,step=30.,h=14.,glass='silica',wl0=hc,base=0.,out_full=False):
    ng=medium(glass,E)
    ns=np.sqrt(eps)
    if np.isscalar(h):h=[h]*count
    # Propagate left boundary row [I I] through the reciprocal characteristic
    # matrices and contract with right column [I; ng I].
    A=np.broadcast_to(I,(len(E),2,2));B=A
    if out_full:C=A;D=-B
    for j in range(count):
        a=np.deg2rad(base+j*step)
        r=rot(a)
        x=2*np.pi*h[j]*E[:,None]*ns/wl0
        c=np.cos(x);s=-1j*np.sin(x)
        c,f,g=[(r*z[:,None,:])@r.T for z in (c,s/ns,s*ns)]
        A,B=A@c+B@g,A@f+B@c
        if out_full:C,D=C@c+D@g,C@f+D@c
    z=ng[:,None,None]
    inv=np.linalg.inv(A+B*z)
    T=2*np.sqrt(z)*inv
    if out_full:
        RR=-inv@(A-B*z)
        RL=(C+D*z)@inv
        S=np.concatenate([np.concatenate([RL,T.swapaxes(1,2)],2),np.concatenate([T,RR],2)],1)
        assert np.linalg.svd(S,compute_uv=False).max()<1+1e-12
        return T,S
    return T

def reallog(M):
    r=np.max(np.abs(np.linalg.eigvals(M-np.eye(4))))
    if r<.90:
        z=M-np.eye(4)
        n=int(np.ceil(np.log(1.e-17*(1-r))/np.log(r)))+3
        Q=z/n
        for j in range(n-1,0,-1):Q=z/j-z@Q
        assert np.max(abs(expm(Q)-M))<1.e-12
        return Q
    a=np.array([logm(m) for m in M])
    assert abs(a.imag).max()<1e-9
    return a.real

def values(T,d,ng=1.,want_log=True):
    M=mueller(T)
    F=M[:,0,3]/M[:,0,0];B=M[:,3,0]/M[:,0,0]
    def cd(z):
        return np.arctan(np.tanh(np.arctanh(z)/2))*mdeg/d
    def small(z):
        return np.arctanh(z)*mdeg/(2*d)
    u=-np.log10(M[:,0,0])
    a0=-np.log10(4*ng/(1+ng)**2)
    ret=dict(para=-np.log10(M[:,0,0]+M[:,0,1])-a0,
        perp=-np.log10(M[:,0,0]-M[:,0,1])-a0,unpol=u-a0,raw=u,
        front=cd(F),back=cd(B),mean=(cd(F)+cd(B))/2,
        front0=small(F),back0=small(B),mean0=(small(F)+small(B))/2,
        log_front=2*np.arctanh(F)/np.log(10)*32980/d,
        log_mean=(np.arctanh(F)+np.arctanh(B))/np.log(10)*32980/d)
    if want_log:
        L=reallog(M/M[:,0:1,0:1])
        vals=project(L)
        ret.update(log=vals[:,0]*mdeg/(2*d),ld=vals[:,2],ldp=vals[:,3],lb=vals[:,4],
                       lbp=vals[:,5],b=vals[:,1],c=vals[:,0])
    return ret

def spectrum(data,count,angle=30.,h=14.,glass='silica',wl0=hc,want_log=True):
    E,e=tensor(data)
    T=transmit(E,e,count,angle,h,glass,wl0)
    return values(T,count*h,medium(glass,E),want_log=want_log)

def score(u,z):
    p=int(abs(u).argmax());q=int(abs(z).argmax())
    return dict(relative=norm(u-z)/norm(z),correlation=np.corrcoef(u,z)[0,1],peak=u[p],sample=z[q],
        imax=p,jmax=q,maxabs=np.max(abs(u-z)),rms=norm(u-z)/np.sqrt(len(z)))

def replay(v):
    print('common grid',*[abs(v[k][:,0]-v['eps'][:,0]).max() for k in ['a','cd','loss']])
    for g in ('silica',1.,1.45,1.5):
        x=spectrum(v,1,glass=g)
        print(g,'perp,para rel',*[round(score(x[p],v['a'][:,j])['relative'],4) for p,j in [('perp',2),('para',4)]])
        for j in [2,3]:
            q=spectrum(v,j,glass=g)
            a=v['cd'][:,2*(j-1)]
            s=(-1 if a@q['mean']<0 else 1)
            print(j,'att rel',*[round(score(q[p],v['loss'][:,2*(j-1)])['relative'],4) for p in ('unpol','raw')],
                  'sign',s,'CD rel',*[round(score(s*q[p],a)['relative'],4) for p in ('front','back','mean','log')])
            if g=='silica':print('peak',q['mean'][abs(a).argmax()],np.max(abs(a)))
if __name__=='__main__':replay(load())
