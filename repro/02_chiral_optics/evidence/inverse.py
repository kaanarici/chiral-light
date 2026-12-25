"""Two noncollinear incidence vectors, full complex two-port tomography.
Uses a noisy depth monitor. No labels, substrate model or simulated truth.
"""
import numpy as np
from fields import (R,Z,T,L,W, lift,tr, transfer)

Q = np.eye(2)*.72


def design(q):
    """Map 10 + 8 + 3 independent coefficients to vec(W G R)."""
    def symmetric(n):
        a,b = np.triu_indices(n)
        s = np.zeros((len(a),n,n))
        s[np.arange(len(a)),a,b] = s[np.arange(len(a)),b,a] = 1
        return s
    j = lift(q)
    h = np.eye(8).reshape(8,2,4)
    b = j[:,None] @ h
    rows = np.concatenate([np.broadcast_to(symmetric(4),(len(q),10,4,4)),
                           tr(b)-b, j[:,None]@symmetric(2)@tr(j[:,None])],1)
    return rows.transpose(1,0,2,3).reshape(21,-1).T


def recover(g, q=Q):
    """Exact reciprocal inversion, g shape (...,directions,4,4)."""
    m = design(q)
    if np.linalg.matrix_rank(m) != 21:
        raise ValueError("Need two noncollinear incidence vectors")
    y = (W@g@R).reshape(g.shape[:-3]+(-1,))
    u = y @ np.linalg.pinv(m).T
    def sym(n,vals):
        a,b = np.triu_indices(n)
        v = np.zeros(vals.shape[:-1]+(n,n),complex)
        v[...,a,b] = v[...,b,a] = vals
        return v
    a = sym(4,u[...,:10]) @ R
    b = u[...,10:18].reshape(u.shape[:-1]+(2,4)) @ R
    zz = np.linalg.inv(sym(2,u[...,18:]) @ Z)
    zt = zz @ b
    tz = R @ tr(zt) @ Z
    out = np.empty(u.shape[:-1]+(6,6),complex)
    for i,j,v in [(T,T,a+tz@b),(T,L,tz),(L,T,zt),(L,L,zz)]:
        out[...,np.array(i)[:,None],j] = v
    return out


def increments(s, q, wavelengths):
    """Input shape (...,frames,wavelengths,directions,4,4).
    Returns thickness times G. Thin, registered, optically transmissive steps only.
    """
    # Right basis is an arbitrary common coordinate change and cancels.
    p = transfer(s,q)
    step = np.linalg.solve(p[...,:-1,:,:,:,:],p[...,1:,:,:,:,:])
    values,vectors = np.linalg.eig(step)
    if np.max(np.abs(np.angle(values))) > 2.8:
        raise ValueError("near principal logarithm cut")
    if np.max(np.linalg.cond(vectors)) > 1e6:
        raise ValueError("poorly conditioned eigenbasis")
    logs = (vectors * np.log(values)[...,None,:]) @ np.linalg.inv(vectors)
    return logs * (np.asarray(wavelengths)/(2j*np.pi))[:,None,None,None]



def classify(y,depth,lam):
    """Only optical observations and meter readings enter the decision."""
    if y.shape!=(2,len(depth)+1,len(lam),2,4,4) or len(depth) not in (1,16):
        raise ValueError('wrong shape')
    if np.min(np.diff(np.r_[0.,depth]))<=0 or not np.isfinite(y).all():
        raise ValueError('invalid exposure')
    growth = len(depth)>1
    valid = np.linalg.svd(y.mean(0)[...,:2,2:],compute_uv=False)[...,-1].min(axis=(0,2))>.18
    if valid.sum()<5:
        raise ValueError('transmission')
    y,lam = y[:,:,valid],lam[valid]
    p = transfer(y,Q)
    # Avoid contact with the electrode by omitting the first interval.
    start = np.arange(1,len(depth)-2) if growth else np.array([0])
    stop = start+(3 if growth else 1)
    widths = np.r_[0.,depth][stop]-np.r_[0.,depth][start]
    z,v = np.linalg.eig(np.linalg.solve(p[:,start],p[:,stop]))
    if np.linalg.cond(v).max()>1e6:
        raise ValueError('modes')
    if growth:
        good = abs(np.angle(z)).max(axis=(0,1,3,4))<2.8
        if good.sum()<5:
            raise ValueError('cut')
        z,v,lam = z[:,:,good],v[:,:,good],lam[good]
        logs = np.log(z)
    else:
        # Lift whole-film phases near the assumed longitudinal index.
        flux = np.sum((W@v)*v.conj(),axis=-2).real
        centre = np.sign(flux)*widths[0]*1.85/lam[:,None,None]
        logs = np.log(z)+2j*np.pi*np.rint(centre-np.angle(z)/(2*np.pi))
    g = (v*logs[...,None,:])@np.linalg.inv(v)
    r = recover(g*(lam/(2j*np.pi*widths[:,None]))[...,None,None,None])
    if not np.isfinite(r).all():
        raise ValueError('nonfinite')
    k = r[...,:2,3:5].imag
    a,b = np.median(k.trace(axis1=-1,axis2=-2).mean(axis=1)/2,axis=1)
    e = r[...,:2,:2].real
    axis = np.stack([e[...,0,0]-e[...,1,1],2*e[...,0,1]],-1).mean(2)
    dev = axis-axis.mean(1,keepdims=True)
    spread = np.sqrt(max(0.,np.mean((dev[0]*dev[1]).sum(-1))))
    scale = np.median(np.linalg.norm(k.mean(axis=(0,1)),axis=(-1,-2)))
    twist = spread>.028 if growth else scale>.045
    call = abs(a+b)/2>max(.00032,.75*abs(a-b))
    return dict(decision='twist' if twist else ('K' if call else 'LD'),
                repeats=[float(a),float(b)],spread=float(spread),scale=float(scale),waves=len(lam))
