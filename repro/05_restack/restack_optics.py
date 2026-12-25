"""Construct passive ports, then propagate through the internal interface by a direct solve."""
import json
import numpy as np
from scipy.optimize import minimize
from twist_harmonic import points,ratio
from twist_bias import coatings
from mo_stack import H
from mo_cone import combinations0,summary
from restack_band import A,D,dump
FIGURE=('general','0.21','gain')
def targets():return np.array([points(w) for w in (600,650)])
def fit(model):
    Y=targets()
    # Simultaneous illustrative examples, not lower bounds on residuals.
    start=[0,1,1,-1,1,-1,0,1,1,1,-1,1]
    def unpack(x):
        z=x[12:-1].reshape(2,4)
        if model=='direct':
            J=np.array([[a*q,b*np.sqrt((1-a*a)*(1-q*q))*w,b*q,0.,a*b] for a,b,q,w in z])
        else:J=np.c_[z[:,:3],-model*z[:,3],z[:,3]]
        return x[:12],J
    def err(x):
        m,j=unpack(x)
        r=np.array([ratio(h,A+m)-y for h,y in zip(j,Y)]).ravel()
        return x[-1]+np.r_[r,-r]
    p=np.tile([-.48,.83,.1,.85],2) if model=='direct' else [-.06,.62,.06,-.35,-.06,.54,.06,-.44]
    bound=.9999 if model=='direct' else 1.
    z=minimize(lambda x:x[-1],np.r_[start,p,.1],bounds=[(-1.,1.)]*12+[(-bound,bound)]*8+[(0,.5)],
               constraints=dict(type='ineq',fun=err),method='SLSQP',options={'ftol':1e-12,'maxiter':500})
    assert z.success and min(err(z.x))>-1e-9
    return unpack(z.x)
def rot(theta):
    u=np.deg2rad(theta);s,c=np.sin(u),np.cos(u)
    return np.stack([c,s,-s,c],-1).reshape(-1,2,2)
def turned(z,theta):
    """Contrast of a saved example after the finished stack is turned by 90 degrees in a fixed beam."""
    decode=lambda x:np.array(x)@np.array([1,1j])
    V=rot(90)[0]@decode(z['input'])
    if 'ports' in z:return contrast(powers(*decode(z['ports']),np.asarray(theta)+z['offset'],V),z['gain'])
    return contrast((abs(decode(z['K'])@rot(-np.asarray(theta))@decode(z['L'])@V)**2).sum(1))
def powers(r,s,t,u,theta,V):
    R=rot(theta);I=0*R+np.eye(2);M=np.block([[I,-np.diag(r)@R.transpose(0,2,1)],[-np.diag(s)@R,I]])
    q=np.vstack([np.diag(t)@V,V*0])
    x=np.linalg.solve(M,np.broadcast_to(q,(len(R),4,2)))
    return (abs(np.diag(u)@R@x[:,:2])**2).sum(1)
def contrast(P,g=0):
    a,b=P.T
    return ((1+g)*a-(1-g)*b)/((1+g)*a+(1-g)*b)
def inverse(j,g):
    k,u,v,d,f=j
    return np.array([k-g,u-g*d,v-g*f,d-g*u,f-g*v])/(1-g*k)
def make(j,g,no_return):
    k,u,v,d,f=inverse(j,g)
    shift=np.arctan2(d,-f)
    f0=-np.hypot(d,f);v0=v*np.cos(shift)-u*np.sin(shift);u0=u*np.cos(shift)+v*np.sin(shift)
    if no_return:
        q=np.sqrt(k*v0/f0);a=k/q;b=v0/q
        phase=np.arccos(u0/(b*np.sqrt((1-a*a)*(1-q*q))))
        t=np.sqrt(1+np.array([a,-a]))*np.array([1,np.exp(1j*phase)])
        u=np.sqrt(1+np.array([b,-b]));p=0j
    else:
        q=.5
        a,b,c,h=np.sqrt(np.array([1+f0+(k+v0)/q,1-f0-(k-v0)/q,1-f0+(k-v0)/q,1+f0-(k+v0)/q])/2)
        phi=np.arcsin(u0/(np.sqrt(1-q*q)*(a*b+c*h)))
        b=b*np.exp(1j*(np.pi/2-phi));h=h*np.exp(1j*(np.pi/2+phi))
        z=np.sqrt(a*h/(b*c));p=(1-z)/(1+z)
        u=np.array([a/(1-p),c/(1+p)])
        t=np.array([1,b/(u[0]*(1+p))])
        assert abs(h-u[1]*t[1]*(1-p))<1e-10
    r=np.sqrt(p)*np.array([1,-1]);s=r.copy()
    for v in (t,u):
        v*=.98*np.sqrt(1-abs(p))/max(abs(v))
        for R,T in zip(r,v):
            S=np.array([[R,T],[T,-R.conjugate()*T/T.conjugate()]])
            assert np.linalg.norm(S,2)<1
    x,y=np.sqrt([(1+q)/2,(1-q)/2])
    chi=np.pi/3
    V=np.array([[x,-y],[y,x]])+0j
    V[1]*=np.exp(1j*chi);t[1]*=np.exp(-1j*chi)
    assert np.max(abs(V.conj().T@V-np.eye(2)))<1e-12
    return np.rad2deg(shift)/2,q,V,(r,s,t,u)
def encode(x):
    return np.stack([x.real,x.imag],-1).tolist()
def examples():
    Y=targets()
    # The coefficients and shifts of a fit to the markers nearly return the markers. Fig. 4b illustrates
    # what a turn does, so its three models are built from coefficients rounded to two decimals. Only
    # they are saved in full, without shifts or errors. The fits leave a summary.
    examples=[]
    for mode,limit in [('direct',.05),(0.,.025),(.21,.02),('gain',.02),('general',.02)]:
        moves,J=fit(.21 if mode in ('gain','general') else mode)
        print('fit',mode,moves.round(4))
        assert max(abs(moves))<=1
        cases=[(nm,j,y,False) for nm,j,y in zip((600,650),J,Y)]
        if str(mode) in FIGURE:cases.append((650,J[1].round(2),Y[1],True))
        for nm,j,y,full in cases:
            g=j[3]/j[1] if mode=='gain' else 0
            angles=A+moves
            z=dict(nm=nm,case=str(mode),gain=g,coefficients=j.tolist())
            if mode=='general':
                L,K,_=coatings(j,.90)
                assert max(np.linalg.norm(L,2),np.linalg.norm(K,2))<=1+1e-12
                def run(a,V):return (abs(K@rot(-a)@L@V)**2).sum(1)
                V=H
                z.update(L=encode(L),K=encode(K))
            else:
                offset,q,V,w=make(j,g,mode=='direct')
                if mode!=.21:assert abs(offset)<1e-10
                def run(a,V):return powers(*w,a+offset,V)
                z.update(offset=offset,q=q,ports=encode(np.array(w)),p=float(max(abs(w[0]))*max(abs(w[1]))))
            direct=contrast(run(angles,V),g)
            dense=np.arange(-90,90,.25)
            z.update(error=float(max(abs(direct-y))),identity=float(max(abs(contrast(run(dense,V),g)-ratio(j,dense)))),
                     input=encode(V),min_power=float(run(angles,V).min()))
            assert z['error']<(.05 if full else limit) and z['identity']<1e-11 and z['min_power']>0
            # Independent calibrated circular inputs and a 90-degree common rotation.
            true=contrast(run(dense,H))
            turned=contrast(run(dense,rot(90)[0]@V),g)
            z['true45']=float(true[540]);z['turned45']=[float(turned[i]) for i in (180,540)];z['nominal45']=[float(ratio(j,a)) for a in (-45,45)]
            print(nm,*(np.round(z.get(k,0),6) for k in ('error','q','gain','offset','p','nominal45','true45','turned45')))
            keep=(lambda k:k!='error') if full else (lambda k:k in ('nm','case','error','identity','min_power'))
            examples.append({k:v if k!='error' else round(v,4) for k,v in z.items() if keep(k)})
    (D/'examples.json').write_text(json.dumps(examples,indent=1)+'\n')

def positive():
    # Fixed mixtures obey equation (S4), and some need a cavity.
    rng=np.random.default_rng(65493);maxex=0
    for i in range(512):
        angles=np.sort(rng.uniform(4,86,2))
        def two():
            return np.sqrt(rng.uniform(0,.98,2))*np.exp(2j*np.pi*rng.random(2))
        total=0;cap=0
        for _ in range(4):
            r,s=two(),two();t=two()*np.sqrt(1-abs(r)**2);u=two()*np.sqrt(1-abs(s)**2)
            cap=max(cap,max(abs(r))*max(abs(s)))
            total+=rng.random()*powers(r,s,t,u,angles,H)
        y=contrast(total);q=combinations0(angles,y,y,0,0)
        assert q<=cap+1e-9
        maxex=max(maxex,q)
    # Deliberately signed paths with distinct weights force a positive lower bound.
    pos=[]
    for p in [.3,.5,.7,.8,.9]:
        a=np.array([44.,46.]);r=np.sqrt(p)*np.array([1,-1]);t=.9*np.sqrt(1-p)*np.ones(2)
        P=sum(powers(r,i*r,t*[1+i*p,1j*i*(1-i*p)]/(1+p),t*[1,0],a,H) for i in (1,-1))
        y=contrast(P);z=combinations0(a,y,y,0,0)
        assert 0<z<=p
        pos.append(dict(p=p,bound=z,lo=min(y),hi=max(y)))
    return pos
def free_zero():
    Y=targets()
    # With a free zero some common origin always brings the bound of equation (S4) down to nothing.
    for y in Y:
        for t in (0,.02,.025,.03,.04,.05,.06,.08):
            free,_,_,i,j=summary(y,t,1.,A)
            assert free==0 and (i,j)==(-45,45)
if __name__=='__main__':
    examples();dump('positive',positive());free_zero()
