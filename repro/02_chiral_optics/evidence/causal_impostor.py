"""Equal-depth, causal dielectric synthesis. Frequencies are in units of c/λ₀."""
import json
import numpy as np
from scipy.linalg import solve
from fields import W, J, tr, rotated, diagonal, material, port, scatter, slab
from inverse import Q, increments, recover

D = 108.
POLES = np.array([240.,380.,550.,900.])
WIDTHS = np.array([.36,.60,.80,.60])
STRENGTH = np.array([.46,.13,.022,.045])
EINF = np.array([3.4,2.78,3.07])
COUPLING = np.array([.0045,-.0036,-.0064])
TRAIN = np.linspace(435.,699.,19)


def library(lam):
    x = POLES/lam[:,None]
    return np.column_stack([np.ones(len(lam)),1/(1-x*x-1j*WIDTHS*x)])


def target(lam, coupling=COUPLING, remove=False):
    lib = library(lam)
    x = POLES[0]/lam
    eps = (lib[:,1:]@STRENGTH)[:,None] + EINF
    k = (x*lib[:,1])[:,None]*coupling
    if remove:
        k *= 0
    m = 1.06*coupling**2/STRENGTH[0]
    mu = 1+(1+x*x*lib[:,1])[:,None]*m
    return material(diagonal(*eps.T),diagonal(*k.T),diagonal(*mu.T))


def backing(lam,q):
    # FTO surrogate, causal Drude and UV pole, transparent glass load.
    e = 1239.841984/lam
    eps = 2.83 + 1.12/(1-(e/6.1)**2-.073j*e/6.1) - 1.28**2/(e*(e+.18j))
    return slab(material(eps[:,None,None,None]*np.eye(3)),q,2*np.pi*615/lam[:,None])


def initial():
    a = np.loadtxt('initial.txt')
    eps = (a[:,:6:2]+1j*a[:,1:6:2])**2
    ref = library(np.array([540.]))[0,1:]@STRENGTH
    scale = (eps.imag/ref.imag).clip(.1,1.8)
    b = np.concatenate([(eps.real-ref.real*scale)[...,None],np.sqrt(scale[...,None]*STRENGTH)],-1)
    return np.column_stack([b.reshape(len(a),-1),a[:,6],np.log(a[:,7])])


def decode(x, lam):
    b = x[:,:-2].reshape(len(x),3,-1).copy()
    b[:,:,1:] **= 2
    eps = (b @ library(lam).T).transpose(0,2,1)
    depth = np.exp(x[:,-1])
    depth *= D/depth.sum()
    return eps,x[:,-2],depth


def layers(x,lam):
    ep,angle,d = decode(x,lam)
    return material(rotated(diagonal(*ep.transpose(2,0,1)),angle[:,None])),d


class Fit:
    """Frechet derivatives for 3 complex permittivities, orientation and depth.
    Chain to real oscillator coordinates after contracting the boundary maps.
    """
    def __init__(self,lam=TRAIN,coupling=COUPLING):
        self.lam = lam
        self.b = backing(lam,Q)
        self.left,self.right = port(Q),port(Q,1.52)
        self.phase = (2j*np.pi/lam)[:,None,None,None]
        self.goal = scatter(self.b@slab(target(lam,coupling)[:,None],Q,2*np.pi*D/lam[:,None]),Q,1,1.52)
        self.lib = library(lam)
        self.vv = (Q@J.T)[:,:,None]*(Q@J.T)[:,None,:]

    def calc(self,x,jac=False):
        e,a,d = decode(x,self.lam)
        c,s = np.cos(a),np.sin(a)
        uv = np.stack([c,s,-s,c],1).reshape(-1,2,2)
        proj = uv[:,:,:,None]*uv[:,:,None,:]
        z = np.zeros((len(x),len(self.lam),2,4,4),complex)
        z[...,:2,:2] = np.einsum('nli,nijk->nljk',e[:,:,:2],proj)[:,:,None]-self.vv
        z[...,2:,2:] = np.eye(2)-self.vv/e[:,:,2,None,None,None]
        phase = d[:,None,None,None,None]*self.phase
        mat = phase*(W@z)
        v,u = np.linalg.eig(mat)
        ui = np.linalg.inv(u)
        step = (u*np.exp(v)[...,None,:])@ui
        p = self.b
        prefixes = []
        for m in step:
            prefixes.append(p)
            p = p@m
        spec = scatter(p,Q,1,1.52)
        err = spec-self.goal
        if not jac:
            return err
        da = np.zeros((len(x),5)+z.shape[1:],complex)
        da[:,:2,...,:2,:2] = proj[:,:,None,None]
        da[:,2,...,2:,2:] = self.vv/e[:,:,2,None,None,None]**2
        h = z[...,:2,:2]+self.vv
        da[:,3,...,:2,:2] = J@h-h@J
        da[:,4] = z
        da = phase[:,None]*(W@da)
        r,l = v[...,None,:],v[..., :,None]
        dd = np.exp((l+r)/2)*np.sinc((l-r)/(2j*np.pi))
        ds = u[:,None]@(dd[:,None]*(ui[:,None]@da@u[:,None]))@ui[:,None]
        boundary = np.concatenate([-p@self.left[...,2:],np.broadcast_to(self.right[...,:2],p[...,:2].shape)],-1)
        field = self.left[...,2:]@spec[...,:2,:]
        field[...,:2] += self.left[...,:2]
        grad = (np.linalg.inv(boundary)@np.array(prefixes))[:,None]@ds
        for j in reversed(range(len(x))):
            grad[j] = grad[j]@field
            field = step[j]@field
        grad[:,4] -= (d/D)[:,None,None,None,None]*grad[:,4].sum(0)
        coeff = 2*x[:,:-2].reshape(len(x),3,-1)
        coeff[:,:,0] = 1
        specgrad = (grad[:,:3,None]*self.lib.T[...,None,None,None]*coeff[...,None,None,None,None])
        total = np.concatenate([specgrad.reshape(len(x),-1,*err.shape),grad[:,3:]],1)
        return err,total.reshape(x.size,-1)

def fit(nit=1500, double=True, coupling=COUPLING, verbose=False):
    task = Fit(coupling=coupling)
    x = initial()
    if double:
        x = np.repeat(x,2,axis=0)
        x[:,-2] += np.tile([-.11,.11],len(x)//2)
    scale = np.tile(np.r_[[1,.35,.25,.13,.18]*3,.5,.5],len(x))
    rate = 1.e-3
    history = []
    for it in range(nit):
        err,g = task.calc(x,True)
        if it in (0,nit-1):
            direction = np.random.default_rng(194).normal(size=x.shape)
            diff = (task.calc(x+direction*1e-6)-task.calc(x-direction*1e-6))/2e-6
            assert abs(diff.ravel()-direction.ravel()@g).max()<2.e-7
        if it%20 == 0 or it==nit-1:
            history.append([it,float(abs(err).max()),float(np.mean(abs(err)**2)**.5),rate])
            if verbose:
                print(history[-1],flush=True)
        a = np.ascontiguousarray(g*scale[:,None]).view(float)
        y = np.ascontiguousarray(err).view(float).ravel()
        h,b = a@a.T,a@y
        for attempt in range(20):
            active = np.ones(x.size,bool)
            step = np.zeros_like(b)
            while True:
                step[active] = solve(h[np.ix_(active,active)]+rate*np.eye(active.sum()),-b[active],assume_a='pos')
                outside = np.zeros_like(x,bool)
                trial = x+(scale*step).reshape(x.shape)
                for sl,lo,hi in [(slice(0,15,5),1.001,8.),(-1,-1.65,1.65)]:
                    outside[:,sl] = ((trial[:,sl]<lo)&(x[:,sl]<=lo)) | ((trial[:,sl]>hi)&(x[:,sl]>=hi))
                if not np.any(outside):
                    break
                active[outside.ravel()] = False
                step[~active] = 0
            z = x+(scale*step).reshape(x.shape)
            z[:,:15:5] = z[:,:15:5].clip(1.001,8.)
            z[:,-1] = z[:,-1].clip(-1.65,1.65)
            if np.linalg.norm(step)>0:
                new = task.calc(z)
                gain = (y@y-np.sum(abs(new)**2))/(step@(rate*step-b))
                if gain>.001:
                    x = z
                    rate = max(1e-13,rate*max(.2,1-(2*gain-1)**3))
                    break
            rate *= 4
        else:
            break
    return x,history


def metric(error):
    z = abs(error)
    return dict(max=float(z.max()),rms=float(np.mean(z**2)**.5))


def series(x,lam,q,coupling,resolved=True,glass=False):
    """Independent of fit Jacobian and its spectral eigendecomposition."""
    b = np.eye(4) if glass else backing(lam,q)
    mats,depth = layers(x,lam)
    spec = lambda p: scatter(p,q,1.,1.52)
    f = 2*np.pi/lam[:,None]
    p = b
    seq = []
    for j,h in enumerate(depth):
        p = p@slab(mats[j,:,None],q,f*h)
        if resolved or j==len(depth)-1:
            seq.append(spec(p))
    d = np.cumsum(depth) if resolved else np.array([D])
    goal = spec(b@slab(target(lam,coupling)[:,None],q,d[:,None,None]*f))
    return np.array(seq),goal


def loss_min(c):
    return float(np.linalg.eigvalsh((c-tr(c).conj())/(2j)).min())


def analyze(x,coupling,history):
    from inverse import classify
    from scipy.special import ndtr
    lam = np.linspace(435.,699.,1057)
    mm,tt = series(x,lam,Q,coupling,False)
    e = mm[0]-tt[0]
    train,ref = series(x,TRAIN,Q,coupling)
    err = train[-1]-ref[-1]
    b = backing(TRAIN,Q)
    init = scatter(b,Q,1,1.52)
    def finished(s):
        return classify(np.stack([[init,s]]*2),np.array([D]),TRAIN)
    def zero_dielectric(c):
        return scatter(b@slab(c[:,None],Q,2*np.pi*D/TRAIN[:,None]),Q,1,1.52)
    null = zero_dielectric(target(TRAIN,coupling,True))
    ct = target(TRAIN,coupling)
    # Independent causal traceless reference. Recompute its magnetic partner.
    ctrl = target(TRAIN,np.array([.004,-.004,0.]))
    f = Fit(coupling=coupling)
    assert np.max(abs(f.calc(x)-err))<1e-10
    weights = 9.e-5+1.4e-4*abs(ref[-1])
    separation = np.linalg.norm(err/weights)
    mats,d = layers(x,lam)
    n = np.sqrt(decode(x,lam)[0])
    target_c = target(lam,coupling)
    def retrieve(seq):
        stack = np.concatenate([init[None],seq])
        return recover(increments(stack,Q,TRAIN)/d[:,None,None,None,None])
    impostor = retrieve(train)
    real = retrieve(ref)
    delta = dict(fit=metric(err),band=metric(e),odd_quarters=metric(e[1::2]),
                 null=metric(null-ref[-1]),growth=metric(train[:-1]-ref[:-1]))
    delta['traceless_reference'] = metric(zero_dielectric(ctrl)-ref[-1])
    curves = dict(nm=lam[::4].tolist(),peak=abs(e[::4]).max(axis=(1,2,3)).tolist(),
                  rms=np.sqrt(np.mean(abs(e[::4])**2,axis=(1,2,3))).tolist(),
                  prefix_peak=abs(train-ref).max(axis=(1,2,3,4)).tolist())
    for key,q in [('normal',np.zeros((1,2))),('diagonal',np.array([[.72,.72]])/np.sqrt(2)),('glass',Q)]:
        a,t = series(x,lam,q,coupling,False,key=='glass')
        delta[key] = metric(a-t)
        curves[key] = abs(a[0,::4]-t[0,::4]).max(axis=(1,2,3)).tolist()
    ix = np.unravel_index(abs(e).argmax(),e.shape)
    return dict(coupling=coupling.tolist(),depth=d.tolist(),parameters=x.tolist(),history=history,
                errors=delta,curves=curves,maximum=[float(lam[ix[0]]),*map(int,ix[1:])],
                weighted_distance=float(separation),oracle_error=float(ndtr(-separation/2)),
                sigma_max=float(np.linalg.svd(np.concatenate([mm,tt]),compute_uv=False).max()),
                min_eps_loss=loss_min(mats[...,:3,:3]),min_target_loss=loss_min(target_c),
                min_trace=float(abs(target_c[:,:3,3:].trace(axis1=-2,axis2=-1)).min()),
                max_trace=float(abs(target_c[:,:3,3:].trace(axis1=-2,axis2=-1)).max()),
                n_range=[float(n.real.min()),float(n.real.max())],extinction=[float(n.imag.min()),float(n.imag.max())],
                recovered_K=float(abs(impostor[...,:3,3:]).max()),
                recovered_target_error=float(abs(real-ct).max()),recovered_stack_error=float(abs(impostor-layers(x,TRAIN)[0]).max()),
                decisions=[finished(t) for t in [ref[-1],train[-1],null]])

DESIGNS = {'D2':(COUPLING,True,1500),'short':(COUPLING,False,1800),
           'D2b':(np.array([.005,-.003,-.0064]),True,1500),
           'scalar':(np.full(3,.0012),True,1500)}

if __name__=='__main__':
    records = {}
    for key,(c,double,budget) in DESIGNS.items():
        x,h = fit(budget,double,c)
        # Resolve vanishing strengths in floating point for the scalar design.
        if key=='scalar':
            v = x[:,:15].reshape(len(x),3,5)[:,:,1:]
            v[:] = np.sqrt(v*v+1.e-8)
        records[key] = analyze(x,c,h)
        print(key,records[key]['errors'],flush=True)
    with open('causal.json','w') as f:
        json.dump(records,f,indent=2,allow_nan=False)
        f.write('\n')
