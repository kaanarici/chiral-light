"""Produce dual multipliers only. restack_proof verifies without SciPy.

Multipliers and rows together determine the marker readings, so the file stays in external/zhang.
"""
import json
import numpy as np
from scipy.optimize import linprog
from twist_box import outer,points,A
from moo_data import LOCAL

def support(n,t):
    B,L,W=outer(points(n),A,1.,t,n=3,keep=True)
    _,M,b=outer(points(n),A,1.,t,n=3)
    sparse=lambda v:[[i,float(x)] for i,x in enumerate(v) if x>1e-12]
    def dual(c):
        r=linprog(c,A_ub=M,b_ub=b,bounds=[(-1,1)]*5)
        assert r.success
        return sparse(-r.ineqlin.marginals)
    out=dict(steps=[[sparse(q) for q in a.reshape(-1,24)] for a in L],
             axes=[sparse(q) for q in W],gain=dual([-.5,0,0,1,0]))
    if t!=.04:return out
    # Fixed origin, balanced inputs. Restrict to d=0. Taylor supports in 4D boxes.
    m=M[:,[0,1,2,4]]
    lp=linprog([-1,0,0,0],A_ub=m,b_ub=b,bounds=[(-1,1)]*4)
    out['negative']=sparse(-lp.ineqlin.marginals)
    def cover(lo,hi):
        c=(lo+hi)/2
        k,u,v,f=c
        val=v*f*(1+k*k)-k*(u*u+v*v+f*f)
        g=np.array([2*k*v*f-u*u-v*v-f*f,-2*k*u,f*(1+k*k)-2*k*v,v*(1+k*k)-2*k*f])
        z=linprog(g,A_ub=m,b_ub=b,bounds=list(zip(lo,hi)))
        if not z.success:
            r=linprog([0,0,0,0,1],A_ub=np.c_[m,-np.ones(24)],b_ub=b,bounds=list(zip(lo,hi))+[(None,None)])
            assert r.fun>1e-9
            return ['empty',sparse(-r.ineqlin.marginals)]
        # upper bound on the absolute second-order Taylor remainder in this box
        K,U,V,F=np.maximum(abs(lo),abs(hi))
        H=np.array([[2*V*F,2*U,2*(K*F+V),2*(K*V+F)],[2*U,2*K,0,0],
                    [2*(K*F+V),0,2*K,1+K*K],[2*(K*V+F),0,1+K*K,2*K]])
        h=(hi-lo)/2
        if val+z.fun-g@c>h@H@h/2+1.e-8:
            return ['poly',sparse(-z.ineqlin.marginals)]
        j=int(np.argmax(h*(H@h)))
        assert h[j]>1e-6
        l=lo.copy();l[j]=c[j];a=hi.copy();a[j]=c[j]
        return [j,cover(lo,a),cover(l,hi)]
    lo,hi=B[:,[0,1,2,4]]
    lo=np.floor(lo*1000)/1000;hi=np.ceil(hi*1000)/1000
    out.update(box=[lo.tolist(),hi.tolist()],tree=cover(lo,hi))
    return out
if __name__=='__main__':
    q={str(n):{str(t):support(n,t) for t in (.02,.025,.04)} for n in [600,650]}
    (LOCAL/'dual.json').write_text(json.dumps(q,separators=(',',':'))+'\n')
