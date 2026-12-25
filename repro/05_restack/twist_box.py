"""Outer polytopes for angular uncertainty with independent intervals."""
from twist_bias import *
def rows(y,ang,e,t):
    M,b=table(y,ang,0,t)
    H=trig3(ang)
    E=[trig3(ang-e),trig3(ang+e),H/np.array([1,np.cos(np.deg2rad(2*e)),np.cos(np.deg2rad(2*e))])]
    return M,b,np.asarray([-np.c_[np.r_[H1,-H1],-b[:,None]*np.tile(H1[:,1:],(2,1))]+M for H1 in E])
def outer(y,ang,e,t,n=7,keep=False):
    # optimize nonnegative multipliers independently.
    M,b,V=rows(y,ang,e,t)
    B=np.ones(5)
    U=abs(V).sum(-1).max(0)
    logs=[]
    def solve(c):
        q=linprog(-c,A_ub=M,b_ub=b+U,bounds=[(-1,1)]*5)
        assert q.success
        v=np.maximum(0,-q.ineqlin.marginals)
        return v@(b+U)+abs(c-v@M).sum(),v
    for j in range(n):
        u,v=zip(*[solve(c) for c in V.reshape((-1,5))])
        U=np.minimum(U,np.reshape(u,V.shape[:2]).max(0))
        logs.append(np.reshape(v,(*V.shape[:2],len(b))))
    rr,ww=zip(*[solve(c) for c in np.r_[np.eye(5),-np.eye(5)]])
    bounds=np.array([-np.array(rr[5:]),np.array(rr[:5])])
    if keep:return bounds,logs,np.array(ww)
    return bounds,M,b+U
