"""Independent simulation from six curl equations and plane-wave modes.
No imports from the inversion, optimization or scoring codes.
"""
import numpy as np

LAM = np.linspace(435.,699.,19)
DIR = np.eye(2)*.72
N = 16
CROSS_Z = np.array([[0.,-1,0],[1.,0,0],[0,0,0]])
IT, IZ = [0,1,3,4], [2,5]


def modes(c,q):
    cross = np.zeros((len(q),3,3))
    cross[:,0,2] = q[:,1]
    cross[:,1,2] = -q[:,0]
    cross[:,2,:2] = -cross[:,:2,2]
    # Equations: D + k x H = 0 ; B - k x E = 0
    a = np.broadcast_to(c[...,None,:,:],(*c.shape[:-2],len(q),6,6)).copy()
    a[...,:3,3:] += cross
    a[...,3:,:3] -= cross
    long = -np.linalg.solve(a[...,IZ,:][...,IZ],a[...,IZ,:][...,IT])
    p = a[...,IT,:][...,IT] + a[...,IT,:][...,IZ]@long
    g = np.concatenate([-CROSS_Z[:2,:2]@p[...,2:,:],CROSS_Z[:2,:2]@p[...,:2,:]],-2)
    return np.linalg.eig(g)


def evolve(w,v,d,lam=LAM):
    phase = np.asarray(d)[...,None,None,None]*(2j*np.pi/lam)[:,None,None]
    return (v*np.exp(phase*w)[...,None,:])@np.linalg.inv(v)


def waves(q,n):
    length = np.linalg.norm(q,axis=-1)
    p = q/np.where(length>0,length,1.)[:,None]
    p[length==0] = [1,0]
    s = p@CROSS_Z[:2,:2].T
    g = np.sqrt(n*n-length**2)[:,None]
    e = np.stack([p*np.sqrt(g)/n,s/np.sqrt(g)],-1)
    h = np.stack([s*n/np.sqrt(g),-p*np.sqrt(g)],-1)
    r = np.stack([p,s],1)
    plus = np.concatenate([e,h],-2)@r
    minus = np.concatenate([e,-h],-2)@r
    return plus,minus


def observe(p,q,n=1.52):
    i,o = waves(q,1.)
    r,b = waves(q,n)
    lhs = np.concatenate([-p@o,np.broadcast_to(r,p.shape[:-1]+(2,))],-1)
    rhs = np.concatenate([p@i,np.broadcast_to(-b,p.shape[:-1]+(2,))],-1)
    return np.linalg.solve(lhs,rhs)


def rot(phi,beta=0.):
    c,s = np.cos(phi),np.sin(phi)
    a,b = np.cos(beta),np.sin(beta)
    return np.array([[c*a,-s,c*b],[s*a,c,s*b],[-b,0,a]])


def medium(eps,k=0,mu=np.eye(3)):
    c = np.zeros((*eps.shape[:-2],6,6),complex)
    c[...,:3,:3] = eps
    c[...,:3,3:] = 1j*k
    c[...,3:,:3] = -c[...,:3,3:].swapaxes(-1,-2)
    c[...,3:,3:] = mu
    return c


def film(rng,kind,angle,amplitude):
    """Tilt and loss dispersion have distinct principal frames. Passive
    shared resonance with electric and magnetic dipoles in different frames.
    """
    u = rng.uniform
    ax = u(0,np.pi)
    tilt = rng.choice([-1,1])*u(.10,.48)
    dr = u(.09,.43)
    bg = u(2.65,3.55)*np.eye(3)+np.diag([dr,-dr,u(-.37,.37)])
    mis = rot(u(.16,1.3))
    strength = mis@np.diag([.51,.34,.42])@mis.T
    lossy = mis@np.diag([.052,.026,.039])@mis.T
    x = u(285,350)/LAM[:,None,None]
    line = 1/(1-x*x-1j*u(.17,.42)*x)
    t = u(445,615)/LAM[:,None,None]
    eps = bg + line*strength + lossy/(1-t*t-1j*u(.34,.72)*t)
    g = rot(u(.10,.5),u(.18,.64))@np.diag([1.,u(.25,.85),u(.35,.9)])
    g *= rng.choice([-1.,1.])*amplitude/abs(line*x).max()
    k = x*line*g
    mu = np.eye(3)+(1+x*x*line)*1.2*(g.T@np.linalg.inv(strength)@g)
    ng = int(rng.integers(5,13))
    w = rng.lognormal(0,.28,ng)
    w /= w.sum()
    if kind=='grains':
        phi = ax+u(-1.1,1.1,ng)
    else:
        phi = ax+np.linspace(0,angle,ng)
    mats = []
    for a in phi:
        r = rot(a,tilt)
        mats.append(medium(r@eps@r.T,r@k@r.T,r@mu@r.T))
    return np.array(mats),w,float(tilt)


def support(rng,sub):
    u = rng.uniform
    e = 1239.841984/LAM
    fto = sub=='FTO'
    h = u(385,865) if fto else u(77,235)
    plasma = u(.85,1.38) if fto else u(1.25,1.85)
    eps = u(3.5,3.9)+.47/(1-(e/5.4)**2-.06j*e/5.4)-plasma**2/(e*(e+1j*u(.105,.26)))
    dh = rng.normal(0,1.8 if fto else .65)
    dn = rng.normal(0,.006 if fto else .003)
    if sub=='glass':
        h = dh = dn = 0.
        eps = np.full_like(e,1.52**2)
    c = medium(eps[:,None,None]*np.eye(3))
    bare = medium(((np.sqrt(eps)+dn)**2)[:,None,None]*np.eye(3))
    return c,h,bare,h+dh,dn


def build(mats,w,contact,thick,interface):
    # Contact, then grains with a finite transition region at every boundary.
    edges = thick*np.r_[0,w.cumsum()]
    edges[-1] = thick
    ends = [contact]
    media = [.5*(interface+mats[0])]
    for i,b in enumerate(edges[1:-1]):
        width = min(2.,.2*thick*min(w[i],w[i+1]))
        ends.extend([b-width/2,b+width/2])
        media.extend([mats[i],.5*(mats[i]+mats[i+1])])
    ends.append(thick)
    media.append(mats[-1])
    assert np.diff(np.r_[0,ends]).min()>0
    return np.array(media),np.array(ends)


def deposit(media,ends,stops,spread,back,ref):
    # Reuse the modal basis in a grain split by one or more exposure stops.
    pos = np.sort(np.concatenate([ends,stops[:-1]]))
    layer = np.searchsorted(ends,pos)
    saved = np.searchsorted(pos,stops)
    kz,v = modes(media,DIR)
    scale = 1+spread*np.array([-1.,0.,1.])
    dist = scale[:,None]*np.diff(np.r_[0,pos])
    steps = evolve(kz[layer],v[layer],dist)
    p = back
    frames = []
    for i,m in enumerate(steps.swapaxes(0,1)):
        p = p@m
        if i in saved:
            frames.append(p)
    s = observe(np.stack(frames,1),DIR)
    # Coherent single-spatial-mode average at a common nominal front plane.
    shift = -(scale-1.)[:,None,None]*stops[:,None]*2*np.pi*np.sqrt(1-.72**2)/LAM
    phase = np.exp(1j*shift)[...,None,None,None]
    s[...,:2,:] *= phase
    s[...,:,:2] *= phase
    return np.concatenate([observe(ref,DIR)[None],np.average(s,axis=0,weights=[1,2,1])])


def noise(s,rng):
    z = (LAM-567)/132
    drift = rng.uniform(1.e-4,3.e-4)
    # Per arm: independent 1% gain, phase offset and spectral slope.
    def arm():
        shape = (2,N+1,1,2,4)
        gain = rng.normal(0,.01,shape)
        phi = drift*(rng.normal(size=shape)+z[:,None,None]*rng.normal(size=shape))
        return (1+gain)*np.exp(1j*phi)
    y = s*arm()[...,None]*arm()[...,None,:]
    sigma = (9.e-5+1.4e-4*abs(s))*(1+.65*z[:,None,None,None]**2)
    return y+sigma*(rng.normal(size=y.shape)+1j*rng.normal(size=y.shape)),float(drift)


def simulate(seed,kind,sub):
    rng = np.random.default_rng(seed)
    u = rng.uniform
    thick = u(96,458)
    twist = {'low':(.003,.012),'high':(.012,.08),'helix':(.25,2.1)}
    angle = rng.choice([-1,1])*u(*twist.get(kind,(0,0)))
    amp = u(.001,.005) if kind=='active' else (u(.000065,.00038) if kind=='faint' else 0.)
    mats,w,tilt = film(rng,kind,angle,amp)
    oxide,h,bare,h0,dn = support(rng,sub)
    back = evolve(*modes(oxide,DIR),h)
    ref = evolve(*modes(bare,DIR),h0)
    contact = min(u(1.,4.),.35*w[0]*thick)
    media,ends = build(mats,w,contact,thick,oxide)
    stops = (np.arange(1,N+1)+np.r_[u(-.23,.23,N-1),0.])*thick/N
    gap = abs(stops[:-1,None]-ends[None,:-1]).min()
    assert gap>0 and len(ends)>2
    spread = u(.02,.05)
    raw = deposit(media,ends,stops,spread,back,ref)
    y,drift = noise(raw,rng)
    # A separate depth monitor has an unknown scale error and small read noise.
    meter = stops*(1+rng.normal(0,.005))+rng.normal(0,.15,N)
    meta = dict(kind=kind,sub=sub,nm=thick,angle_rad=angle,tilt=tilt,ng=len(w),min_gap_nm=gap,
                amplitude=amp,spread=spread,contact_nm=contact,oxide_nm=h,
                delta_nm=h0-h,delta_index=dn,drift=drift,
                offsym=float(abs(mats[:,:,:3,3:]+mats[:,:,3:,:3]).max()),
                zz=float(abs(mats[:,:,2,5]).max()),xz=float(abs(mats[:,:,0,2]).max()),
                trace=float(abs(mats[:,:,:3,3:].trace(axis1=-2,axis2=-1)).max()))
    return y,meter,meta
