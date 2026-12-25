"""Tests on the deposited nanotube spectra. No inference of face powers from processed angles."""
import numpy as np
from scipy.optimize import least_squares,minimize
from cnt_field import load,tensor,transmit,values,silica,mdeg
from restack_band import D,dump
from twist_angle import minimax,curve
from mo_cone import combinations0
import json,math
unit=mdeg/28
a2=np.array([15.,45.,60.])
def xm(a,b):
    return np.sin(2*np.deg2rad(a))*np.sqrt(1-b*b)/(1+b*np.cos(2*np.deg2rad(a)))
def mean(ang,p):
    b,A,B=p;x=xm(ang,b)
    return unit*(np.arcsin(A*x)+np.arcsin(B*x))/4
def box_test(ang,y,tol,e,same):
    # y positive. For A+B>0, sum of arcsines increases in x. Order A>=|B|.
    assert min(y)>tol and min(ang)>e and max(ang)<90-e
    def x(b,a):
        h=math.radians(2*a)
        return math.sin(h)*math.sqrt(1-b*b)/(1+b*math.cos(h))
    def inv(t,u,l):
        if t>math.pi/2:return math.inf
        if t< -math.pi/2:return -math.inf
        return math.sin(t)/u if u>0 else l
    cuts=[]
    for a,v in zip(ang,y):
        cuts.append((a-e,a+e,-math.cos(math.radians(2*(a-e))),-math.cos(math.radians(2*(a+e))),
                    4*(v-tol)/unit,4*(v+tol)/unit))
    stack=[(-1.,1.,0.,1.)];steps=0
    while stack:
        b,c,l,h=stack.pop();steps+=1
        if steps>500000:return dict(status='undecided',steps=steps)
        low=0 if same else -h;high=h
        for u,v,f,g,s,t in cuts:
            # x = sech(log tan theta - atanh b)
            bot=max(0,min(x(b,v),x(c,u))-1e-12)
            top=1 if b<=g and c>=f else min(1,max(x(c,u),x(b,v))+1e-12)
            low=max(low,inv(s-math.asin(min(1,h*top))-1e-12,top,-1))
            high=min(high,inv(t-math.asin(l*bot)+1e-12,bot,1))
            if low>high+1e-10:break
        else:
            m=(b+c)/2;r=(l+h)/2;B=(low+high)/2
            if abs(B)<=r and B>=(-1 if not same else 0):
                p=[m,r,B];L=mean(ang-e,p);H=mean(ang+e,p);w=np.rad2deg(np.arccos(-m))/2
                bl=mean(np.clip(w,ang-e,ang+e),p)
                if np.all((np.minimum(L,H)<=y+tol)&(bl>=y-tol)):
                    return dict(status='compatible envelope',steps=steps,p=p)
            if max(c-b,h-l)<1e-10:return dict(status='undecided',steps=steps)
            if c-b>h-l:stack.extend([(b,m,l,h),(m,c,l,h)])
            else:stack.extend([(b,c,l,r),(b,c,r,h)])
    return dict(status='excluded envelope',steps=steps)
def single(ang,y):
    # Convert the optimal uniform ratio error back to an angle scale (Lipschitz lower bound).
    t,a,b=minimax(np.sin(2*y/unit),ang)
    fit=curve(a,b,ang)
    return t*unit/2,np.max(abs(unit/2*np.arcsin(fit)-y),-1)
def opposite(y):
    # Solve for the two face amplitudes. Then synthesize a reciprocal join with those contrasts.
    from restack_optics import powers,H,encode
    p=least_squares(lambda p:mean(a2,p)-y,[0.,.7,-.65],bounds=(-1,1)).x
    f,g,k=p
    d=.025;a=np.sqrt(1+f-d*d);m=np.sqrt((1-f)/2)
    v,x=np.linalg.solve([[-a,-d],[-d,-a]],np.array([g,k])*np.sqrt(1-f*f))
    b=np.sqrt(m*m-v*v)+1j*v;c=np.sqrt(m*m-x*x)+1j*x
    z=np.sqrt(a*d/(b*c));h=(1-z)/(1+z)
    u=np.array([a/(1-h),c/(1+h)])
    t=np.array([1,b/(u[0]*(1+h))])
    r=np.sqrt(h)*np.array([1,-1])
    for vv in (t,u):
        vv*=.98*np.sqrt(1-abs(h))/max(abs(vv))
        for R,T in zip(r,vv):
            assert np.linalg.norm([[R,T],[T,-R.conjugate()*T/T.conjugate()]],2)<1
    # Direct dual-direction solves, including the reversed angle and helicity convention.
    P=powers(r,r,t,u,a2,H);Q=powers(r,r,u,t,-a2,H.conj())
    vals=np.array([(s[:,0]-s[:,1])/s.sum(1) for s in (P,Q)]).T
    assert abs(vals-xm(a2,f)[:,None]*p[1:]).max()<1e-12
    obs=unit/2*np.arcsin(vals)
    err=float(max(abs(obs.mean(1)-y)))
    assert err<1e-8
    return dict(ports=encode(np.array([r,r,t,u])),p=p.tolist(),peak_product=float(abs(h)),
                faces=obs.tolist(),error=err,pred30=float(mean(30,p)))

def at_peak(v):
    src=v['c2'];ix=abs(src[:,0]-4.77).argmin()
    z=src[ix,1:];y=np.r_[z,np.interp(src[ix,0],v['cd'][:,0],v['cd'][:,1])]
    result=dict(opposite=opposite(z),energy=src[ix,0],y=y.tolist())
    for a,w in [(a2,z),(np.r_[a2,30.],y)]:
        key=str(len(a))
        one=[float(t) for t in single(a,w)]
        print('one',key,one,w)
        exp={}
        for t,e in [(0.,0.),(.25,0.),(.5,0.),(.25,1.),(.5,1.),(1.,1.),(1.,2.)]:
            for same in [True,False]:
                b=box_test(a,w,t,e,same)
                exp[str((t,e,same))]=b
                print(key,t,e,same,b)
        result[key]=dict(one=one,faces=exp)
    return result

def refit(y,starts=60):
    """Best largest error found when all four values are fitted with a turn of up to 1 degree at each angle."""
    ang=np.r_[a2,30.][:,None]+np.linspace(-1,1,41)
    def miss(p):
        with np.errstate(invalid='ignore'):z=mean(ang,np.tanh(p))
        return np.max(np.maximum(0,np.maximum(z.min(1)-y,y-z.max(1))))
    rng=np.random.default_rng(0)
    return min(float(minimize(miss,rng.normal(0,1,3)*[1,1.5,1.5],method='Nelder-Mead',
        options=dict(maxiter=4000,maxfev=4000,xatol=1e-10,fatol=1e-11)).fun) for _ in range(starts))
def even_over_odd(v):
    """Fig. 2c, two layers at +30 and -30 degrees."""
    l,r=v['pair'][:,[2,5]].T
    return float(np.sqrt(np.mean((l+r)**2)/np.mean((l-r)**2)))
def spectra(v):
    E,eps=tensor(v);assert all(np.array_equal(E,v[k][:,0]) for k in ('a','cd','loss'))
    out={};records=[];scores=[];spec={}
    for count,key,ang in [(2,'c2',a2),(3,'c3',np.array([15,30,45]))]:
        X=v[key];assert X[0,0]<=min(E)<max(E)<=X[-1,0]
        exp=v['angle'][:3,3 if count==2 else 5:][:,:2]
        assert np.array_equal(ang,exp[:,0])
        peaks=np.max(X[:,1:],axis=0);energies=X[np.argmax(X[:,1:],axis=0),0]
        out[key]=dict(tab=exp.tolist(),maxerr=float(max(abs(peaks-exp[:,1]))),peaks=peaks.tolist(),ep=energies.tolist())
        assert out[key]['maxerr']<5.1e-5
        for i,a in enumerate(np.r_[ang,30]):
            y=np.interp(E,X[:,0],X[:,i+1]) if i<3 else v['cd'][:,2*count-3]
            T,S=transmit(E,eps,count,a,out_full=True)
            obs=values(T,count*14,silica(E))
            spec[count,i]=(y,obs)
            for label,target in [('data',y)]+([('fit',v['cd'][:,2*count-2])] if i==3 else []):
                for name in ('front','back','mean','mean0','log'):
                    h=obs[name]
                    scores.append(dict(layers=count,angle=a,panel='3b' if i==3 else '2',target=label,method=name,
                      relative=float(np.linalg.norm(h-target)/np.linalg.norm(target)),rms=np.mean((h-target)**2)**.5,
                      correlation=np.corrcoef(h,target)[0,1],peak=h[h.argmax()],energy=E[h.argmax()],
                      measured=target[target.argmax()],observed_energy=E[target.argmax()]))
            if i==3:
                out['attenuation'+str(count)]={k:float(np.linalg.norm(obs['unpol']-v['loss'][:,j])/np.linalg.norm(v['loss'][:,j])) for k,j in [('data',2*count-3),('fit',2*count-2)]}
    Y=np.array([spec[2,i][0] for i in range(4)]).T
    pred=np.array([spec[2,i][1]['front'] for i in range(4)]).T
    for i,e in enumerate(E):
        row={'energy':e}
        for j,a in enumerate([15,45,60,30]):
            row['observed'+str(a)]=Y[i,j];row['front'+str(a)]=pred[i,j];row['mean'+str(a)]=spec[2,j][1]['mean'][i]
        records.append(row)
    for n in (3,4):
        a=np.r_[a2,30.][:n]
        q,r=single(a,Y[:,:n]);p,_=single(a,pred[:,:n])
        assert p.max()<1.e-8
        for j,row in enumerate(records):
            x=np.sin(2*Y[j,:n]/unit)
            row.update({str(n)+k:v for k,v in [('lo',q[j]),('hi',r[j]),('replay',p[j]),('cone',combinations0(a,x,x,0,0))]})
    return scores,records,out
def run():
    v=load();scores,records,out=spectra(v)
    out={**at_peak(v),**out}
    out.update(refit_error=refit(np.array(out['y'])),pair_even_over_odd=even_over_odd(v),pair_rows=len(v['pair']))
    dump('cnt_scores',scores);dump('cnt_band',records)
    (D/'cnt.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
