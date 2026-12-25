"""Fits and inequality multipliers for the S20 markers, written to external/zhang/twist.json.

The file determines the marker readings, so it stays outside the release.
twist_cert.py checks it with interval arithmetic and without an optimizer.
"""
import json
import numpy as np
from scipy.optimize import linprog
from moo_data import LOCAL
from twist_angle import minimax
from twist_box import outer
from twist_bias import det_check,find,fit_bias,ratio,supports,transmit,try_shift
from twist_harmonic import A
from twist_pair import paired,points,witness

def sparse(a):
    return [[int(i),float(v)] for i,v in enumerate(a) if v>1.e-12]
def gain(nm):
    y=points(nm);t=.025
    _,logs,w=outer(y,A,1.,t,n=3,keep=True)
    _,M,b=outer(y,A,1.,t,n=3)
    def extra(c):
        g=linprog(c,A_ub=M,b_ub=b,bounds=[(-1,1)]*5);assert g.fun>0
        return sparse(-g.ineqlin.marginals)
    c,ell,u,d=(.39,.59,.66,-.4) if nm==600 else (.42,.53,.57,-.5)
    return dict(t=t,e=1.,steps=[[sparse(q) for q in l.reshape((-1,len(b)))] for l in logs],
        unit=[sparse(q) for q in w],extra=[extra([-c,0,d,q,0]) for q in [ell,u]],
        parameters=[c,ell,u,d])
def capture(nm,y,e,t):
    z=find(y,A,e,t)
    j,o,idx,s=z
    v,d,_,r=det_check(z,y,A,e,t)
    assert v>0 and d>0 and abs(j[0]-r)<1.e-7
    return dict(nm=nm,t=t,e=e,s=s.tolist(),ids=idx.tolist(),val=float(r),j=j.tolist(),moves=(o-A).tolist())
def harmonic(nm,y,e,k):
    z=try_shift(y,A,k,e)
    t,j,o,idx,s=z
    assert 6-k==len(s)
    assert abs(supports(z,y,k,e)[0]-t)<1e-7
    return dict(nm=nm,e=e,k=k,s=s.tolist(),ids=idx.tolist(),val=float(t),j=j.tolist(),moves=(o-A).tolist())
def build():
    Y=np.array([points(n) for n in (600,650)])
    common=A+np.array([0,1,1,-1,1,-1,-1,.5,1,1,-1,1])
    r=paired(Y,15.06,.0199999,A)
    assert r['valid']
    saved=dict(common=(common-A).tolist(),paired=witness(Y,r,.0199999,A))
    for nm,y in zip([600,650],Y):
        x=fit_bias(y,common,.01999999)
        P=transmit(x,common,.90)
        assert np.max(abs(P[:,0]/P.sum(-1)*2-1-ratio(x,common)))<1e-12
        assert np.max(abs(ratio(x,common)-y))<.02
        pixels=[]
        for kind in ['experiment','calculation']:
            for level in [100,50,180]:
                r,al,be=minimax(points(nm,kind,level),A)
                pixels.append(dict(kind=kind,level=level,t=float(r),alpha=float(al),beta=float(be)))
        saved[str(nm)]=dict(gain=gain(nm),joint=x.tolist(),bias=[capture(nm,y,1.,t) for t in [.02,.025,.03,.04]],
            general=[harmonic(nm,y,e,k) for e in (0.,1.) for k in (0,1)],pixels=pixels)
    (LOCAL/'twist.json').write_text(json.dumps(saved,indent=1)+'\n')

if __name__=='__main__':build()
