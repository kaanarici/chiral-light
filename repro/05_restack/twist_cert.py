"""Recheck the bounds from MoOCl2 S20 using only python-flint, csv,
and the witnesses and multipliers that twist_fits.py writes to external/zhang. No nonlinear solver.
Angle intervals in degrees. All eliminated intervals round OUT, including
at non-simple boundaries of the harmonic fits.
"""
from moo_data import LOCAL
import csv,json
from pathlib import Path
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
from flint import arb as R,arb_mat,ctx
ctx.prec=116
ROOT=Path(__file__).resolve().parent
FITS=LOCAL/'twist.json'
FIT=json.loads(FITS.read_text()) if FITS.exists() else {}
angles=list(range(-90,90,15))
TOL=R('0.00000008')
N=2**43
INF=10**25
def r(x):
    if isinstance(x,R):return x
    if isinstance(x,F):return R(x.numerator)/x.denominator
    return R(str(x))
def lo(x):return int((N*x).lower().floor().unique_fmpz())
def hi(x):return -lo(-x)
def dot(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b))
def three(a):
    z=r(a)*R.pi()/90
    return [R(1),z.sin(),z.cos()]
def data(nm,kind='experiment',level=100):
    with (LOCAL/'mo_s20.csv').open() as fp:
        a=[x for x in csv.DictReader(fp) if int(x['nm'])==nm and x['kind']==kind and int(x['threshold'])==level]
    assert [int(x['angle']) for x in a]==angles
    return [r(x['cd']) for x in a]
def arc(h,e):
    ht=three(h)
    w=three(e)[-1]
    assert w>0
    return [three(h-e),three(h+e),[R(1),ht[1]/w,ht[2]/w]]
def htest(y,j,moves,e,t):
    assert len(y)==len(moves)==12 and len(j)==5
    a,b,c,d,f=map(r,j)
    for s in (1,-1):
        assert 1+s*a>((s*b+d)**2+(s*c+f)**2).sqrt()
    for h,v,u in zip(angles,y,moves):
        assert abs(r(u))<=r(e)+r('1e-10')
        _,x,z=three(h+r(u))
        assert abs((a+b*x+c*z)/(1+d*x+f*z)-v)<t
def cofactor(y,v,bias):
    # Farkas witness over all arc triangles via multi-affinity.
    V=r(v['val']);e=v['e'];idx=v['ids'];s=v['s']
    assert len(set(idx))==len(idx)==len(s) and all(q in (-1,1) for q in s)
    t=r(v['t']) if bias else V-TOL
    k=1 if bias else v['k']
    assert k in [0,1] and len(idx)==6-k
    htest(y,v['j'],v['moves'],e,(t if bias else V)+r('1e-8'))
    if bias:assert abs(r(v['j'][0])-V)<r('1e-7')
    if not bias and k:assert v['j'][0]==0
    n=len(s);b=[q*y[i]+t for q,i in zip(s,idx)]
    arcs=[arc(angles[i],e) for i in idx]
    rowset=[[[sig*x for x in h[k:]]+[-u*h[1],-u*h[2]] for h in H] for sig,u,H in zip(s,b,arcs)]
    count=0
    for M in product(*[h if e else h[:1] for h in rowset]):
        w=[(-1)**i*arb_mat(list(M[:i])+list(M[i+1:])).det() for i in range(n)]
        if w[0]<0:w=[-x for x in w]
        assert all(x>0 for x in w)
        if bias:assert dot(w,s)>0 and dot(w,b)<(V+TOL)*dot(w,s)
        else:assert dot(w,b)<0
        count+=1
    return count
def gain(y,v):
    assert v['t']==.025 and v['e']==1
    t=r(v['t']);e=1
    b=[q*z+t for q in (1,-1) for z in y]
    def row(i,H):
        q=1 if i<12 else -1
        return [q,q*H[1],q*H[2],-b[i]*H[1],-b[i]*H[2]]
    M=[row(i,three(x)) for i,x in enumerate(angles*2)]
    V=[[x-z for x,z in zip(M[i],row(i,arc(h,e)[j]))] for j in range(3) for i,h in enumerate(angles*2)]
    U=[max(sum(abs(x) for x in c).upper() for c in V[i::24]) for i in range(24)]
    def upper(c,pairs):
        # The box [-1,1]^5 is necessary from positivity of m, m+g, m-g.
        ct=c[:];a=R(0)
        for i,vv in pairs:
            z=r(vv)
            assert z>=0
            ct=[p-z*w for p,w in zip(ct,M[i])]
            a+=z*(b[i]+U[i])
        return (a+sum(abs(p) for p in ct)).upper()
    for q in v['steps']:
        assert len(q)==len(V)
        w=[upper(c,z) for c,z in zip(V,q)]
        U=[min(u,max(w[i::24])) for i,u in enumerate(U)]
    bnd=[upper([sg*r(int(i==h)) for i in range(5)],q) for (sg,h),q in zip(product([1,-1],range(5)),v['unit'])]
    x,z=bnd[:5],bnd[5:]
    c,ell,u,d=map(r,v['parameters'])
    assert x[0]<0 and -z[1]>ell>0 and x[1]<u and -z[2]>0 and d< -z[4] and x[4]<0
    assert c>0 and (z[1]**2+z[2]**2+x[4]**2)/(1+z[0]**2)>c
    a=[-upper([c,0,-d,-q,0],p) for q,p in zip((ell,u),v['extra'])]
    assert len(a)==2 and min(a)>0
    return dict(lower=float(min(a)),ranges=[[-float(ll),float(rr)] for ll,rr in zip(z,x)])
def upper_curve(y,a,b,move,e,off,t):
    a,b=r(a),r(b)
    assert abs(b)<1 and a*a+b*b<1+r('1e-11')
    for z,x,s in zip(y,angles,move):
        assert abs(r(s))<=r(e)+r('1e-9')
        _,g,h=three(r(x)+r(off)+r(s))
        assert abs(z-a*g/(1+b*h))<t,(x,z,a*g/(1+b*h),t)
def scalar():
    results={}
    for nm in [600,650]:
        v=FIT[str(nm)]
        y=data(nm)
        cases=v['general']+v['bias']
        count=sum(cofactor(y,h,'k' not in h) for h in cases)
        assert {k['k'] for k in v['general']}=={0,1} and {k['t'] for k in v['bias']}=={.02,.025,.03,.04}
        htest(y,v['joint'],FIT['common'],1,r(.02))
        assert abs(r(v['joint'][0])-r(v['bias'][0]['val']))<TOL
        # A linear analyser following a general Jones map.
        k,a,b,d,f=map(r,v['joint'])
        for q in [-1,1]:assert (1+q*k)**2*r('.90')**2>(q*a+d)**2+(q*b+f)**2
        log=gain(y,v['gain'])
        results[str(nm)]=count
        for j in v['pixels']:
            yy=data(nm,j['kind'],j['level'])
            upper_curve(yy,j['alpha'],j['beta'],[0]*12,0,0,r(j['t'])+r('1e-10'))
        print(nm,'verified harmonic supports at',count,'vertices; gain separation',log['lower'],flush=True)
    return results
def dist(a,h,side):
    # a,h on a fixed grid. Distance to the centre for amplitude h.
    if h<=0:return INF
    if a<=h:return 0
    return side((R(a)/h).acosh())
@lru_cache(maxsize=30000)
def logtan(x):
    if x<=0:return -INF
    if x>=90:return INF
    return lo((r(x)*R.pi()/180).tan().log())
def loghigh(x):
    return -logtan(90-x)
def spantest(U,V,m,M):
    # B must be in [low - maxdist, high + maxdist] for every angle.
    # Exclude the OPEN hole when even the farthest distance is too small.
    x=-INF;X=INF;gaps=[]
    for u,v,l,h in U:
        d=dist(M,l,hi)
        x=max(x,u-d);X=min(X,v+d)
        if X<x:return False
        q=dist(m,h,lo)
        if v-q<u+q:gaps.append((v-q,u+q))
    for s,t in sorted(gaps):
        if x<=s:break
        x=max(x,t)
    return x<=X
def combined(Z,e,t):
    # Interval hulls represented by signed fixed-point integers.
    # At each angle the three constraints are difference constraints
    # for B1,B2 and B2-B1. Each branch has an exact interval solution.
    def intersection(a,b):
        x=max(a[0],b[0]);X=min(a[1],b[1])
        if x>X:return
        y=max(a[2],b[2]);Y=min(a[3],b[3])
        if y>Y:return
        z=max(a[4],b[4]);Z=min(a[5],b[5])
        if z>Z or z>Y-x or Z<y-X:return
        return x,X,y,Y,z,Z
    def ok(j,box):
        if j==len(groups):return True
        for h in groups[j]:
            a=intersection(box,h)
            if a and ok(j+1,a):return True
        return False
    ds=[]
    P=[]
    for y in Z:
        L=[lo(abs(b)-t) for b in y]
        H=[hi(abs(b)+t) for b in y]
        P.append(max(L))
        def make(L,H):
            @lru_cache(maxsize=6144)
            def ranges(k,side):
                return [dist(k,z,lo if side==0 else hi) for z in (H if side==0 else L)]
            return ranges
        ds.append(make(L,H))
    base=[]
    for i,h in enumerate(angles):
        if e is None:u,v=-INF,INF
        else:u,v=logtan(abs(h)-e),loghigh(abs(h)+e)
        base.append((v-u,i,u,v))
    base.sort()
    K=INF*10
    todo=[(P[0],N,P[1],N)]
    count=0
    while todo:
        count+=1
        if count>300000:raise AssertionError('undecided')
        x,X,y,Y=todo.pop()
        a,b,c,d=ds[0](x,0),ds[0](X,1),ds[1](y,0),ds[1](Y,1)
        groups=[]
        for _,i,u,v in base:
            rows=[]
            for p,q in [(a[i],b[i]),(-b[i],-a[i])]:
                for f,g in [(c[i],d[i]),(-d[i],-c[i])]:
                    rows.append((u-q,v-p,u-g,v-f,p-g,q-f))
            groups.append(rows)
        if not ok(0,(-K,K)*3):continue
        assert max(X-x,Y-y)>1,(x,X,y,Y,e,t)
        if X-x>=Y-y:
            u=(x+X)//2;todo.extend([(x,u,y,Y),(u,X,y,Y)])
        else:
            u=(y+Y)//2;todo.extend([(x,X,y,u),(x,X,u,Y)])
    return count
