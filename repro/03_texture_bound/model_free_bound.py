"""Finite-bin certificates for a common, linear orientation response. Units 10^-3."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog, brentq
from numpy.polynomial.chebyshev import chebvander

ROOT=Path(__file__).resolve().parent
THETA=np.arange(.5,90)
U=np.cos(np.radians(THETA))**2
Y=np.array([.43,3.29,10.70])

def data():
    tab=np.genfromtxt(ROOT/'texture.csv',names=True,delimiter=',',encoding='utf8',dtype=None).reshape(3,90)
    assert np.all(tab['chi_deg']==THETA)
    assert np.all(tab['sample']==np.array(['control','0.3M','1.0M'])[:,None])
    with np.load(ROOT/'distributions.npz') as f:
        assert np.array_equal(f['theta'],THETA)
        P={k:f[k] for k in f if k!='theta'}
    for p in P.values():
        assert p.shape==(3,90) and np.all(p>=0) and np.max(abs(p.sum(1)-1))<1e-13
    # All 191 archived distributions pass the checks above. Three of them are rebuilt here from the exported
    # background-subtracted ring profiles. The other 188 are used as archived.
    net=np.maximum(tab['ring']-tab['background'],0)
    assert np.max(abs(net-tab['net']))<1e-10
    for method,value in [('zero',0.),('ceiling',255.),('flat',net[:,6:7])]:
        a=net.copy()
        a[:,:6]=value
        a*=np.sin(np.radians(THETA))
        a/=a.sum(1,keepdims=True)
        assert np.max(abs(a-P[method+'_0_0_0']))<1e-13
        assert np.max(abs(a-tab[method+'_mass']))<1e-13
        if method=='flat': P['flat_0_0_0']=a
    return P,json.loads((ROOT/'observations.json').read_text())

def floor(q,y=Y):
    # Two equality duals certify a lower bound bin by bin, even for unbounded f>=0.
    a=q[[0,2]]
    b=y[[0,2]]
    r=linprog(q[1],A_eq=a,b_eq=b,method='highs')
    if r.status==2: return None
    assert r.success
    z=r.eqlin.marginals
    assert max(z@a-q[1])<1e-9 and abs(z@b-r.fun)<1e-8
    assert max(abs(a@r.x-b))<1e-8 and r.x.min()>=-1e-9
    return dict(value=r.fun,dual=z,bin_deg=THETA[r.x>0],amplitude=r.x[r.x>0])

def peak(q,y=Y,degree=None,positive=False):
    # Minimize t over coefficients c and -t <= Bc <= t at all recorded bins.
    B=np.eye(90) if degree is None else chebvander(2*U-1,degree)
    H=np.r_[B,-B]
    bounds=(0,None) if positive else (None,None)
    r=linprog(np.r_[np.zeros(B.shape[1]),1.],np.c_[H,-np.ones(180)],np.zeros(180),
              np.c_[q@B,np.zeros(3)],y,bounds=bounds,method='highs')
    if positive and r.status==2:return None
    assert r.success,r.message
    f=B@r.x[:-1]
    z=r.eqlin.marginals
    assert max(abs(q@f-y))<1e-7 and abs(max(abs(f))-r.fun)<1e-7
    assert abs(z@y-r.fun)<1e-7
    if positive: assert min(f)>=-1e-8
    else:
        # Dual witness: B^T Q^T z = B^T w with ||w||_1 <= 1.
        lam=-r.ineqlin.marginals
        w=lam[:90]-lam[90:]
        assert np.linalg.norm(w,1)<=1+1e-8 and max(abs((z@q-w)@B))<1e-8
    return dict(value=r.fun,dual=z,curve=f,coefficients=r.x[:-1] if degree else None,
                witness=None if positive else w)

def affine(u,y):
    return y[0]+(y[2]-y[0])*(u[0]-u[1])/(u[0]-u[2])

def weight(p,rho):
    # Beer projection of unpolarized absorption. Match the achiral midrange.
    def profile(a):
        d=a*(1+U+rho*(1-U))/2
        t=10**(-d)
        return d,t,-np.log10(p@t)
    def gap(a):
        od=profile(a)[2]
        return (od.min()+od.max())/2-1.63
    a=brentq(gap,.1,5)
    d,t,od=profile(a)
    W=p*t/(p@t)[:,None]
    # Distinguish normalized transmission weights from the g of mixed transmissions.
    V=W*d/od[:,None]
    return dict(rho=rho,a=a,OD=od,conditional=peak(W)['value'],mixed_OD=peak(V)['value'],
                conditional_floor=floor(W)['value'],mixed_OD_floor=floor(V)['value'])

def solve():
    P,obs=data()
    p=P['flat_0_0_0']
    u=p@U
    y500=np.array(obs['data']['g500_mean'])
    ratio=p[2]/p[1]
    variants={}
    for key,q in P.items():
        s=floor(q)
        t=peak(q)
        pos=peak(q,positive=True) if s and s['value']<=Y[1] else None
        variants[key]=dict(u=q@U,wedge=q[:,:6].sum(1),floor=s['value'] if s else None,
            peak=t['value'],positive_peak=pos['value'] if pos else None,affine500=affine(q@U,y500))
    families={str(k or 'free'):{str(y[1]):peak(p,y,k) for y in (Y,np.array([.43,3.72,10.7]))}
              for k in (None,8,4,2)}
    check=[]
    for moments in [[.727,.473,.367],[.714,.462,.353]]:
        check.append(dict(u=moments,affine500=affine(moments,y500)))
    od=np.array(obs['data']['OD500'])
    # Finite lateral power bound. The common, raw half-difference is linear in p.
    # For nonnegative face CDs and the same mean T on each face, concavity
    # brackets its mean between T*tanh(2x)/2 and T*tanh(x).
    k=np.log(10)/2000
    T=10**(-od)
    lo=T*np.tanh(2*k*od*y500)/2
    hi=T*np.tanh(k*od*y500)
    dual=floor(p)['dual']
    assert min(dual)>0
    finite=dict(min_diff=lo,max_diff=hi,ratio=lo[2]/hi[1],
        floor=np.arctanh((dual@lo[[0,2]])/T[1])/(k*od[1]))
    corner=np.array(obs['data']['peak_mean'])+np.array([-1,1,-1])*obs['data']['peak_sd']
    relaxed=peak(p,corner)
    assert np.array_equal(np.sign(relaxed['dual']),[1,-1,1])
    envelope=dict(corner=corner,floor=floor(p,corner)['value'],peak=relaxed['value'])
    per_nm=od[:2]/obs['thickness_nm'][:2]
    R=per_nm[1]/per_nm[0]
    rho=1+2*(R-1)/((1-u[1])-R*(1-u[0]))
    # Conservative peak-to-peak certificate with no assumption about coincident maxima.
    rmax=max(ratio)
    return dict(u=u,finite=finite,envelope=envelope,ratio_max=rmax,ratio_target=Y[2]/Y[1],ratio_floor=Y[2]/rmax,
                ratio_max_angle=THETA[np.isclose(ratio,rmax,rtol=1e-10,atol=0)],
                floor=floor(p),affine=affine(u,Y),families=families,
                fixed500=dict(y=y500,floor=floor(p,y500),peak=peak(p,y500),affine=affine(u,y500)),
                variants=variants,sample_moments=check,per_nm=per_nm,OD_ratio=R,required_rho=rho,
                weighting=[weight(p,r) for r in (1,.85,.7,.55,.4,.25,.1,0)],
                wedge_escape=peak(P['corner001'],positive=True))

if __name__=='__main__':
    print(json.dumps(solve(),default=lambda v:v.tolist(),allow_nan=False,indent=2))
