"""Two wavelengths, identical (entirely unknown) angle per setting.
Independent targets Y are absolute ratios. The possible locations of
the sech peak are related by one common displacement at all settings.
"""
from twist_angle import *
from moo_data import *
def points(nm=600,k='experiment',threshold=100):
    r=[v for v in csv.DictReader((LOCAL/'mo_s20.csv').open()) if int(v['nm'])==nm and v['kind']==k and int(v['threshold'])==threshold]
    assert [int(t['angle']) for t in r]==list(range(-90,90,15))
    return np.array([float(t['cd']) for t in r])
def boxes_for(ell,h,h0,h1):
    # I=[ell,h], r=(u-Peak) in symmetric interval pairs at the two wavelengths
    # Feasible iff the 3 one-dimensional intervals share a point.
    # Compare differences, so use B1,B2 and d=B2-B1.
    bounds=[]
    for a,b in [(h0[0],h1[0]),(-h1[0],-h0[0])]:
        for c,d in [(h0[1],h1[1]),(-h1[1],-h0[1])]:
            bounds.append((ell-b,h-a,ell-d,h-c,a-d,b-c))
    return bounds

def combine(a,b):
    x=max(a[0],b[0]);X=min(a[1],b[1])
    if x>X:return
    y=max(a[2],b[2]);Y=min(a[3],b[3])
    if y>Y:return
    z=max(a[4],b[4]);Z=min(a[5],b[5])
    if z>Z:return
    if z>Y-x or Z<y-X:return
    return (max(x,y-Z),min(X,Y-z),max(y,x+z),min(Y,X+Z),max(z,y-X),min(Z,Y-x))

def solve_boxes(groups):
    def rec(k,box):
        if k==len(groups):return box
        seen=set()
        for item in groups[k]:
            sub=combine(box,item)
            if sub is not None and sub not in seen:
                y=rec(k+1,sub)
                if y is not None:return y
                seen.add(sub)
    return rec(0,(-np.inf,np.inf)*3)

def angles_for(e,ang):
    X=abs(np.array(ang))
    with np.errstate(divide='ignore'):
        low=np.log(np.tan(np.deg2rad(np.maximum(X-e,0.))))
        high=np.log(np.tan(np.deg2rad(np.minimum(X+e,90.))))
        high[X+e>=90]=np.inf
    return low,high

def scope(Y,e,tol,ang):
    # Shared true angle for the same specimen across both wavelengths.
    # Signs in these data follow the nominal quadrant except at 0 and -90.
    assert e<45
    assert np.all(Y[:,ang==45]>tol)
    assert np.all(np.sign(Y[0])==np.sign(Y[1]))
    assert np.all(abs(Y[:,(ang!=0)&(ang!=-90)])>tol)
    assert (np.sign(Y[0,(ang!=0)&(ang!=-90)])==np.sign(ang[(ang!=0)&(ang!=-90)])).all()
    l,h=angles_for(e,ang)
    L=abs(Y)-tol;H=abs(Y)+tol
    idx=np.argsort(h-l)
    def check(x,y):
        q=np.arccosh(np.maximum(1.,x[:,None]/H))
        with np.errstate(divide='ignore'):Q=np.arccosh(np.maximum(1.,y[:,None]/np.maximum(0.,L)))
        return solve_boxes([boxes_for(l[j],h[j],q[:,j],Q[:,j]) for j in idx])
    return check,np.max(L,1)

def paired(Y,e,tol,ang,prec=1.e-7):
    test,p=scope(Y,e,tol,ang)
    stack=[(p,np.ones(2))]
    count=0
    while stack:
        x,y=stack.pop()
        count+=1
        if count>200000:raise RuntimeError('precision')
        if test(x,y) is None:continue
        mid=(x+y)/2
        for z in [mid,x,y]:
            b=test(z,z)
            if b is not None:
                loc=(b[0]+min(b[1],b[3]-b[4]))/2
                loc2=(max(b[2],loc+b[4])+min(b[3],loc+b[5]))/2
                return dict(k=count,valid=True,peak=z.tolist(),location=[loc,loc2])
        if np.max(y-x)<prec:return dict(k=count,valid=None)
        j=np.argmax(y-x)
        a=y.copy();a[j]=mid[j];b=x.copy();b[j]=mid[j]
        stack.extend([(x,a),(b,y)])
    return dict(k=count,valid=False)

def witness(Y,r,tol,ang):
    P=np.array(r['peak']);B=np.array(r['location'])
    a=P/np.cosh(B);b=np.tanh(B)
    candidate=[ang]
    for i in range(2):
        v=np.arcsin(np.clip(np.array([Y[i]-tol,Y[i]+tol])/P[i],-1.,1.))/2
        u=np.r_[v,np.pi/2-v]
        candidate.extend(np.arctan2(np.exp(B[i])*np.sin(u),np.cos(u))*180/np.pi)
    shifts=(np.array(candidate)-ang+90)%180-90
    ok=abs(np.stack([curve(x,y,ang+shifts) for x,y in zip(a,b)])-Y[:,None,:]).max(0)<=tol+1e-11
    assert np.all(ok.any(0))
    ix=np.argmin(np.where(ok,abs(shifts),np.inf),0)
    out=shifts[ix,np.arange(len(ang))]
    err=np.max(abs(curve(a,b,ang+out)-Y))
    assert err<tol+1e-10
    return dict(alpha=a.tolist(),beta=b.tolist(),moves=out.tolist(),residual=float(err),maximum=float(np.max(abs(out))))
