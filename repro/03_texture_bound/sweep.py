"""Batch sweeps. g is signed in units of 10^-3. No 0.3 M CD enters calibration."""
import numpy as np
import io
from optics import simulate, SUPPORT
from itertools import product
import csv
RATIOS=np.array([-20,-16,-14,-12,-11,-10,-9,-8,-7,-6,-5,-4,-3,-2,-1,0,.5,1,2,4,8,16,32])
D=[100,150,200,239.39,250,276.87,300,350,400,450,500]
DN=np.arange(7)/10
RHO=[.10,.25,.40,.55,.70,.85,1.,1.15]
LIMIT=.08
# The measured positive peak of the 0.3 M film is 3.288 with a standard deviation of 0.425. The screen uses that interval,
# 2.863 to 3.714, rounded outwards.
BAND=[2.86,3.72]
TARGET=np.array([.43,10.70])


def slab(p,N,x,k,**kwargs):
    d,n,dn,rho,ko=x.T
    return simulate(p,N,d,n+1j*ko,n-dn+1j*ko*rho,k[:,0],k[:,1],**kwargs)

def screen(v):
    return (v['OD'].min(-1)>=1.53)&(v['OD'].max(-1)<=1.73)

def fit_loss(p,N,x,center=1.63,**kwargs):
    """Center OD interval across samples at 1.63. Optimize achiral material first."""
    a=x.copy()
    q=np.zeros((len(x),2),complex)
    a[:,4]=140/a[:,0]/(.72+.28*a[:,3])
    for _ in range(8):
        od=slab(p,N,a,q,**kwargs)['OD']
        mid=(od.min(-1)+od.max(-1))/2
        if np.max(abs(mid-center))<1e-8: break
        a[:,4]*=center/mid
    return a

def slopes(p,N,x,phase=0,**kwargs):
    return np.stack([slab(p,N,x,np.tile(h,(len(x),1))*(1j+phase)*1.e-5,**kwargs)['g']/1.e-5
                     for h in np.eye(2)],axis=-1)

def calibrate(p,N,x,j,target=TARGET,ratio=None,phase=0,**kwargs):
    # Re-evaluate exact finite-K Maxwell powers, using zero-activity slopes only as preconditioner.
    if ratio is None:
        M=j[:,[0,2],:]
        def step(err):return np.linalg.solve(M,err[...,None])[...,0]
    else:
        h=np.column_stack([np.ones(len(x)),ratio])
        def step(err):return h*(err[:,-1]/(j[:,2,:]*h).sum(1))[:,None]
    z=step(np.broadcast_to(target,(len(x),2)))
    scale=1j+phase
    valid=np.all(np.isfinite(z),axis=1)
    for _ in range(9):
        valid &= np.max(abs(z*scale),axis=1)<=LIMIT
        z[~valid]=0.
        if ratio is not None and _>0:
            idx=np.flatnonzero(valid&~done)
            if not len(idx):break
            partial=slab(p,N,x[idx],z[idx]*scale,**kwargs)
            for key in partial:v[key][idx]=partial[key]
        else:
            v=slab(p,N,x,z*scale,**kwargs)
        err=target-v['g'][:,[0,2]]
        if ratio is not None:err[:,0]=0.
        done=np.max(abs(err),axis=1)<1.e-8
        if np.all(done|~valid):break
        if _!=8:z[valid&~done]+=step(err)[valid&~done]
    v['k']=z
    v['success']=valid&done
    return v

def rows(N,x,v,label,sd):
    """joint_positive_peak is one common test for every case: control within one standard deviation of +0.43 and the 0.3 M
    film inside BAND. signed_minus is calibrated to -0.43 and same500 to values at 500 nm, so there it is not a test
    against their own targets."""
    g,od=v['g'],v['OD']
    ok=screen(v)&v['success']
    for i,(d,no,dn,rho,ko) in enumerate(x):
        kp,ka=v['k'][i]
        if not v['success'][i]:
            yield [label,N,d,no,dn,rho,ko,ko*(1-rho),*([np.nan]*12),0,0,0]
            continue
        passed=ok[i] and abs(g[i,0]-.43)<=sd and BAND[0]<=g[i,1]<=BAND[1]
        yield [label,N,d,no,dn,rho,ko,ko*(1-rho),kp,ka,ka/kp if kp!=0 else np.nan,
               *od[i],*g[i],*v['CD_mdeg'][i],int(v['success'][i]),int(ok[i]),int(passed)]

HEADER='model N L no dn rho ko dk Kp_im Ka_im ratio OD0 OD03 OD10 g0 g03 g10 CD0 CD03 CD10 calibrated ODpass joint_positive_peak'.split()

def grid(p,obs):
    with io.StringIO() as fh:
        w=csv.writer(fh); w.writerow(HEADER)
        for N in [1,2,4,8]:
            for name,n,sub,phase in [('main',2.3,SUPPORT,0),('low_n',2.0,SUPPORT,0),
                    ('high_n',2.6,SUPPORT,0),('support',2.3,1.9,0),
                    ('dispersive+',2.3,SUPPORT,1),('dispersive-',2.3,SUPPORT,-1),('OD_low',2.3,SUPPORT,0),('OD_high',2.3,SUPPORT,0)]:
                base=np.array(list(product(D,[n],DN,RHO,[0.])))
                x=fit_loss(p,N,base,center={'OD_low':1.56,'OD_high':1.70}.get(name,1.63),sub=sub)
                j=slopes(p,N,x,phase,sub=sub)
                v=calibrate(p,N,x,j,phase=phase,sub=sub)
                w.writerows(rows(N,x,v,name,obs['peak_sd'][0]))
                if name!='main':continue
                for label,g in [('signed_minus',[-.43,10.70]),('same500',obs['g500_mean'][[0,2]])]:
                    v=calibrate(p,N,x,j,np.array(g))
                    w.writerows(rows(N,x,v,label,obs['peak_sd'][0]))
                # Regular ratio grid. Include points that fail OD screening.
                inds=np.arange(len(x)*len(RATIOS))
                for batch in np.array_split(inds,32):
                    i,r=np.divmod(batch,len(RATIOS))
                    ratios=RATIOS[r]
                    v=calibrate(p,N,x[i],j[i],ratio=ratios)
                    for row,ratio in zip(rows(N,x[i],v,'fixed_ratio',obs['peak_sd'][0]),ratios):
                        row[10]=ratio
                        w.writerow(row)
            print('finished',N,flush=True)
        return fh.getvalue().encode()
