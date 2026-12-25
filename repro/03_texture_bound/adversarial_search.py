"""Global coherent-film challenges at fixed L. No middle point is withheld here."""
import os, sys
sys.dont_write_bytecode = True
for key in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import json
import numpy as np
from scipy.optimize import differential_evolution, least_squares
from scipy.linalg import expm
from optics import simulate, individual, generator, THETA, SUPPORT, C, J

ROOT = Path(__file__).resolve().parent
GOAL = np.array([.43, 3.29, 10.7])
OBS = json.loads((ROOT/'observations.json').read_text())['data']
WL = np.arange(480.,521.)
# Full boxes followed by additional slices. L is never a fit parameter.
CASES = [(239.39,None,None),(258.,None,None),(276.87,None,None),
         (258.,2.6,.80),(258.,2.8,1.15),(239.39,2.8,1.24)]

def parameters(x):
    n,dn,rho,ko,kp,ka,phase = np.asarray(x).T
    c=np.sin(phase)+1j*np.cos(phase)
    return n+1j*ko,n-dn+1j*rho*ko,kp*c,ka*c

def forward(p,d,x):
    return simulate(p,1,d,*parameters(x))

def check_ports(p,d,x):
    """Direct field solve, both directions, no reverse reciprocity shortcut."""
    def port(n):
        return np.block([[np.eye(2),np.eye(2)],[n*J,-n*J]])/np.sqrt(n)
    a=port(1.)
    power=[]
    for m in generator(*parameters(x),THETA):
        b=expm(-2j*np.pi*d/500*m)@port(SUPPORT)
        z=np.linalg.solve(np.c_[a[:,2:],-b[:,:2]],np.c_[-a[:,:2]@C,b[:,2:]@C.conj()])
        power.append([np.sum(abs(z[2:,:2])**2,0),np.sum(abs(z[:2,2:])**2,0)])
    t=np.einsum('sa,afh->sfh',p,power)/(4*SUPPORT/(1+SUPPORT)**2)
    error=abs(t-forward(p,d,x)['T_over_blank']).max()
    assert error < 1e-12
    return error

def continuation(p,d,x,w):
    n,dn,rho,ko,kp,ka,ph=x
    r=500/WL
    def index(a,b):
        v=24/500
        return np.sqrt(a*a-b*b+2*a*b*v/(1-r*r-1j*v*r))
    b=2*w/500
    shift=1+np.tan(ph)*b
    pole=r*b/(shift-r*r-1j*b*r)/np.cos(ph)
    s=simulate(p,1,d,index(n,ko),index(n-dn,ko*rho),kp*pole,ka*pole,wl=WL)
    assert np.max(abs(s['g'][20]-forward(p,d,x)['g']))<1e-8
    g=s['g'][10:31]
    peaks=g.max(0)
    return dict(positive=peaks,nm=WL[10:31][g.argmax(0)],peak_OD=s['OD'].max(0),
                within_sd=abs(peaks-GOAL)<=OBS['peak_sd'],g=s['g'],OD=s['OD'],shift=shift)

def evaluate(p,d,x):
    r=forward(p,d,x)
    t=individual(d,*parameters(x))['g']
    od=r['OD']
    error=max(abs(r['g']-GOAL))
    exact=bool(error<1e-7 and np.all((od>=1.53)&(od<=1.73)))
    return dict(L=d,x=x,g=r['g'],OD=od,correct_order=bool(od[0]<od[2]<od[1]),
                max_error=error,exact=exact,domain=[t.min(),t.max()],
                boundary_error=check_ports(p,d,x),
                spectra={str(w):continuation(p,d,x,w) for w in (4,6,10)} if exact else {})

def diagnostics(p,d,x):
    out={}
    for w in (4,6,10):
        s=continuation(p,d,x,w)
        g=s['g'][:,1]
        out[str(w)]=dict(positive=s['positive'],within_sd=s['within_sd'],
                          abs03=max(abs(g)),nm03=WL[abs(g).argmax()],g516=g[36])
    return out

def search(p,case,seed,cap=.4):
    d,n,dn=case
    box=[(2.,2.8),(0.,1.3),(.10,1.15),(.2,1.2),(-cap,cap),(-cap,cap),(-1.55,1.55)]
    fixed=[] if n is None else [n,dn]
    bounds=box[len(fixed):]
    def full(z):
        return np.concatenate([np.broadcast_to(fixed,z.shape[:-1]+(len(fixed),)),z],axis=-1)
    def residual(z):
        v=forward(p,d,full(z))
        return np.concatenate([v['g']-GOAL,40*np.maximum(abs(v['OD']-1.63)-.096,0)],axis=-1)
    def loss(z):
        return np.sum(residual(z.T)**2,axis=-1)
    sol=differential_evolution(loss,bounds,init='sobol',rng=np.random.default_rng(seed),
        popsize=9,maxiter=110,polish=False,updating='deferred',vectorized=True,tol=0)
    # Refine the three lowest members of the final population (they may share a basin) and 16 Sobol points.
    order=np.argsort(sol.population_energies)
    starts=list(sol.population[order[:3]])
    from scipy.stats import qmc
    lo,hi=np.array(bounds).T
    seq=qmc.Sobol(len(bounds),seed=seed+100).random_base2(4)
    starts.extend(lo+(hi-lo)*seq)
    trials=[]
    for z in starts:
        s=least_squares(residual,z,bounds=(lo,hi),max_nfev=145,ftol=1e-12,xtol=1e-12,gtol=1e-12)
        x=full(s.x)
        ans=forward(p,d,x)
        err=max(abs(ans['g']-GOAL))
        feasible=bool(err<1e-7 and max(abs(ans['OD']-1.63))<=.1)
        trials.append(dict(x=x,cost=s.cost,exact=feasible,nfev=s.nfev,status=s.status,
                           g=ans['g'],OD=ans['OD'],spectral=diagnostics(p,d,x) if feasible else {}))
    chosen=min(trials,key=lambda t:(0,max(abs(t['x'][4:6]))) if t['exact'] else (1,t['cost']))
    r=evaluate(p,d,chosen['x'])
    r.update(seed=seed,cap=cap,case=case,global_best=sol.fun,global_vectors=sol.nit*len(order)+len(order),
             trials=trials)
    print(case,r['exact'],sum(t['exact'] for t in trials),r['x'].round(5),r['g'].round(4),
          r['OD'].round(5),np.round(r['domain'],2),flush=True)
    return r

def run(p):
    return ([search(p,case,4030+i) for i,case in enumerate(CASES)]+
            [search(p,CASES[1],4050+i,cap) for i,cap in enumerate([.08,.12])])

if __name__=='__main__':
    results=run(np.load(ROOT/'distributions.npz')['flat_0_0_0'])
    (ROOT/'search.json').write_text(json.dumps(results,indent=2,default=lambda v:v.tolist(),allow_nan=False)+'\n')
