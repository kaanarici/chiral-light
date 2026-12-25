"""Independent electrodynamics and input corruption checks."""
import numpy as np
from optics import (generator,rotation,medium,propagate,simulate,
     individual,helicity,channels,average,join,C,J,Q,SUPPORT,THETA,observe)
from scipy.linalg import expm,expm_frechet
U = np.cos(np.deg2rad(THETA))**2

def affine(u,g):
    t=(u[0]-u[1])/(u[0]-u[2])
    return g[0]+(g[2]-g[0])*t*np.array([u[2]/u[1],1,(1-u[2])/(1-u[1])])

def frechet_isotropic(p,obs):
    # Exact derivative at zero chirality. In isotropic material only transverse K enters at O(K).
    n=2.3+.56j
    q=np.pi
    def ports(n):
        return np.block([[np.eye(2), np.eye(2)],[n*J,-n*J]])/np.sqrt(n)
    a=np.linalg.inv(ports(1.))
    b=ports(SUPPORT)
    h=Q@np.diag([n**2,n**2,1,1])
    u=p@U
    g0,_,g2=obs['g500_mean']/1000
    k=np.linalg.solve([[1,u[0]],[1,u[2]]],[g0,g2])
    kp=k.sum()
    ka=k[0]-k[1]
    y=[]
    for theta in THETA:
        rot=rotation(theta)
        z=(rot@np.diag([kp,kp,ka])@rot.T)[:2,:2]
        v=Q@np.block([[0*z,-z],[z,0*z]])
        f,df=expm_frechet(-1j*q*h,-1j*q*v)
        t=np.linalg.inv((a@f@b)[:2,:2])
        dt=-t@(a@df@b)[:2,:2]@t
        di=2*np.real((t@C).conj()*(dt@C)).sum(0)
        y.append((di[1]-di[0])/(4*q*np.linalg.norm(t@C[:,0])**2))
    exact=p@np.array(y)
    want=k[0]+k[1]*u
    # Different test: propagate analytic numerator with nonconstant D(u)=u.
    ratio=np.linalg.solve([[1,u[0]],[1,u[2]]],[g0*u[0],g2*u[2]])
    ratio_g=p@(ratio[0]+ratio[1]*U)/(p@U)
    lower=affine(u,obs['g500_mean'])[0]/1000
    assert abs(ratio_g[1]-lower)<2e-17
    assert np.max(abs(exact-want))<5e-16
    return dict(slope=exact*1000,analytic=want*1000,max_error_g=np.max(abs(exact-want)),
                D_equal_u=ratio_g*1000,lower_error_g=abs(ratio_g[1]-lower))

def test(p,obs):
    out={'isotropic':frechet_isotropic(p,obs)}
    # Fresnel Airy solution for the two circular modes of a uniform reciprocal Pasteur slab.
    n=2.3+.57j; z=.003j; q=np.pi
    m=1+1j*z.imag**2/(n*n).imag
    y=n/np.sqrt(m); beta=n*np.sqrt(m)*q
    tf=4*y*np.sqrt(SUPPORT)*np.exp(1j*beta)/((1+y)*(y+SUPPORT)-
            (y-1)*(y-SUPPORT)*np.exp(2j*beta))
    expected=abs(tf*np.exp(1j*q*z*np.array([1,-1])))**2
    result=individual(250,n,n,z,z)
    err=np.max(abs(result['T_over_blank']*(4*SUPPORT/(1+SUPPORT)**2)-expected))
    out['Airy_max_abs_power_error']=err
    assert err<1.e-14
    # Independent matrix exponential and both-port scattering, with full misaligned field components.
    args=(n,1.93+.34j,-.0015j,.012j)
    angles=np.arange(0,90,7)
    mat=generator(*args,angles,.51,.42,(.03+.02j,.003j))
    f=propagate(mat,3.8)
    err=np.max(abs(f-np.array([expm(-3.8j*v) for v in mat])))
    out['expm_error']=err
    assert err<1e-11
    def port(n):
        return np.block([[np.eye(2),np.eye(2)],[n*J,-n*J]])/np.sqrt(n)
    a=np.linalg.inv(port(1))@f@port(SUPPORT)
    tf,rf,rb=channels(f,1,SUPPORT)
    tb=a[:,2:,2:]+a[:,2:,:2]@rb
    out['back_reciprocity']=np.max(abs(tb-tf.transpose(0,2,1)))
    assert out['back_reciprocity']<1.e-12
    # Unitary lossless slab. Check both total and chirality-split flux.
    f0=propagate(generator(2.3,1.95,.012,.024,angles,.4,.3,(.024,.001)),3.8)
    flux=helicity(f0,1,SUPPORT)
    err=np.max(abs((flux[:,0]+flux[:,1]).sum(-2)-1))
    out['lossless_error']=err
    assert err<1.e-12
    achiral=[]; flip=[]; signs=[]
    for N in (1,2,4,8):
        achiral.append(abs(simulate(p,N,250,n,1.93+.34j,0j,0j)['CD_mdeg']).max())
        u,v=[simulate(p,N,250,n,1.93+.34j,-s*.0015j,s*.012j)['g'] for s in (1,-1)]
        flip.append(abs(u+v).max())
        signs.append([u[2],v[2]])
        assert u[2]>0 and v[2]<0 and max(flip)<1.e-9
    assert max(achiral)<1.e-12
    out.update(achiral_mdeg=achiral,sign_flip_error_1e3=flip,planted_K_reversal=signs)
    # At fixed tilt, rotating the domain must leave circular powers invariant.
    f=propagate(generator(*args,43,phi=np.arange(48)*np.pi/24),np.pi)
    out['phi_span']=np.ptp(helicity(f,1,SUPPORT),axis=0).max()
    assert out['phi_span']<1.e-12
    # Check dephased adding against direct summation of reflected intensities.
    one=helicity(f[0],1,SUPPORT)
    tx,r,s,ty=one
    series=sum(np.linalg.matrix_power(s@r,i) for i in range(16))
    err=np.max(abs(join(one,one)[0]-tx@series@tx))
    out['adding_error']=err
    assert err<1e-14
    return out
