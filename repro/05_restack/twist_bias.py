"""A constant term of the numerator of a twist scan. Supports are fit
on the data. Independent angle uncertainties are covered by arc triangles.
"""
from twist_harmonic import *
def fit_bias(y,ang,t):
    M,b=table(y,ang,0,t)
    q=linprog([-1,0,0,0,0],A_ub=M,b_ub=b,bounds=[(-1,1)]*5,options={"primal_feasibility_tolerance":1e-10})
    if not q.success:return
    return q.x
def find(y,angles,e,t):
    _,_,o,_,_=try_shift(y,angles,0,e)
    for i in range(15):
        j=fit_bias(y,o,t)
        if j is None:return
        new=move(j,y,angles,e)
        if abs(new-o).max()<1e-7:break
        o=new
    err=error(j,y,o)
    assert max(abs(err))<t+1e-6
    idx=np.flatnonzero(abs(err)>t-1e-6)
    return j,o,idx,np.sign(err[idx])

def det_check(z,y,angles,e,t,zero=None):
    j,o,idx,s=z
    n=len(idx)
    assert n==5
    u=trig3(angles[idx])
    E=np.stack([trig3(angles[idx]-e),trig3(angles[idx]+e),u/np.array([1,np.cos(np.deg2rad(2*e)),np.cos(np.deg2rad(2*e))])],1)
    H=E[np.arange(n),np.array(list(product(range(3 if e else 1),repeat=n)))]
    b=(s*y[idx]+t)*np.ones_like(H[:,:,0])
    M=np.concatenate([H[:,:,1:]*s[None,:,None],-H[:,:,1:]*b[:,:,None]],-1)
    v=np.stack([(-1)**i*np.linalg.det(np.delete(M,i,axis=1)) for i in range(n)],-1)
    c=np.sign(v[0,0])
    v*=c
    W=(v*s).sum(-1)
    return float(v.min()),float(W.min()),float(W.max()),float(np.max((v*b).sum(-1)/W))

def coatings(j,d=0.98):
    # Linear diattenuator after arbitrary polarizing element.
    # The latter has independent Jones columns in a circular incident basis.
    J=[];H=np.array([[1,1],[1j,-1j]])/np.sqrt(2)
    for k in [1.,-1.]:
        a=1+k*j[0];s,c=j[3:]+k*j[1:3]
        X=(a+c/d)/2;Y=(a-c/d)/2
        z=-s/(2*d)
        assert X*Y>z*z and X+Y>0
        J.append([np.sqrt(X),z/np.sqrt(X)+1j*np.sqrt(Y-z*z/X)])
    L=np.asarray(J).T@H.conj().T
    L=L/np.linalg.norm(L,2)
    K=np.diag([1.,np.sqrt((1-d)/(1+d))])
    return L,K,H
def transmit(j,angles,d=0.98):
    L,K,H=coatings(j,d)
    s,c=trig(angles/2)
    R=np.stack([c,-s,s,c],1).reshape((-1,2,2))
    return (abs(K@R@L@H)**2).sum(1)
