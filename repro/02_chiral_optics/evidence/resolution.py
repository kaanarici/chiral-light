"""Separate thickness-resolution stress experiment. No scored draws here."""
import numpy as np
import forward as fw
from inverse import classify


def sweep():
    """320 nm, biaxial dielectric, 20 nm nominal stops.
    Signed, uniformly stepped helix. Half pitch is the tensor period.
    """
    lam = fw.LAM
    x = 307/lam
    iso = 3.22+.48/(1-x*x-.29j*x)
    c0 = iso[:,None,None]*np.eye(3)+np.diag([.25,-.25,.06])
    table = []
    for pitch in [20,40,60,80,100,120,140,160,200,240,320,480,640]:
        calls = []
        for i in range(32):
            rng = np.random.default_rng(90400+i)
            c,h,bare,h0,_ = fw.support(rng,'FTO')
            back = fw.evolve(*fw.modes(c,fw.DIR),h)
            ref = fw.evolve(*fw.modes(bare,fw.DIR),h0)
            stops = 20*(np.arange(1,17)+np.r_[rng.uniform(-.23,.23,15),0.])
            ends = np.r_[np.arange(pitch/16,320,pitch/16),320.]
            phi = rng.uniform(0,np.pi)+(-1)**i*np.arange(len(ends))*np.pi/8
            r = np.array([fw.rot(a) for a in phi])[:,None]
            medium = fw.medium(r@c0@r.swapaxes(-1,-2))
            raw = fw.deposit(medium,ends,stops,rng.uniform(.02,.05),back,ref)
            y,_ = fw.noise(raw,rng)
            depth = stops*(1+rng.normal(0,.005))+rng.normal(0,.15,16)
            try:
                calls.append(classify(y,depth,lam)['decision'])
            except (ValueError,np.linalg.LinAlgError):
                calls.append('reject')
        table.append(dict(pitch=pitch,twist=calls.count('twist'),K=calls.count('K'),
                          rejects=calls.count('reject'),calls=calls))
    return table


def challenge(designs):
    """Off-grid growth on an unperturbed backing. The same 64 seeded instrument draws serve target and stack,
    and every design, so calls are paired between them.
    The designed pairs are separate challenges, outside the scored population.
    """
    import causal_impostor as ci
    from fields import scatter,slab
    lam,q = ci.TRAIN,ci.Q
    b = ci.backing(lam,q)
    init = scatter(b,q,1.,1.52)
    out = {}
    for key,record in designs.items():
        mats,d = ci.layers(np.array(record['parameters']),lam)
        ends = d.cumsum()
        cuts = ci.D*np.arange(1,17)/16
        t = ci.target(lam,np.array(record['coupling']))
        f = 2*np.pi/lam[:,None]
        assert np.min(abs(cuts[:-1,None]-ends[None,:-1]))>1e-6
        dist = np.clip(cuts[:,None]-np.r_[0.,ends[:-1]],0,d)
        p = b
        for layer,width in zip(mats,dist.T):
            p = p@slab(layer[:,None],q,width[:,None,None]*f)
        stack = scatter(p,q,1.,1.52)
        active = scatter(b@slab(t[:,None],q,cuts[:,None,None]*f),q,1.,1.52)
        assert abs(stack[-1]-active[-1]).max()<1e-4
        series = {}
        for label,s in [('target',active),('stack',stack)]:
            cases = []
            clean = np.concatenate([init[None],s])
            for seed in range(8120,8184):
                rng = np.random.default_rng(seed)
                y,_ = fw.noise(clean,rng)
                depth = cuts*(1+rng.normal(0,.005))+rng.normal(0,.15,16)
                calls = []
                for data,m in [(y[:,[0,-1]],depth[-1:]),(y,depth)]:
                    try:
                        calls.append(classify(data,m,lam)['decision'])
                    except (ValueError,np.linalg.LinAlgError):
                        calls.append('reject')
                cases.append(calls)
            series[label] = cases
        out[key] = series
    return out
