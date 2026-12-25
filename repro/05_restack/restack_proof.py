"""Independent enclosures at the decimal readings extracted from Zhang et al. No optimizer here.

Reads the witnesses and multipliers in external/zhang. The release gets counts and rounded floors.
"""
from twist_cert import (ROOT,r,R,F,N,angles,data,scalar,arc,three,dot,lo,hi,logtan,loghigh,
                        spantest,ctx,combined,upper_curve,FIT)
from itertools import product,combinations
from moo_data import LOCAL
import csv,json,math
ctx.prec=144
D=ROOT/'results/restack'
def outer(n,t,v):
    y=data(n);b=[q*z+r(t) for q in (1,-1) for z in y]
    def row(i,H):
        s=1 if i<12 else -1
        return [s,s*H[1],s*H[2],-b[i]*H[1],-b[i]*H[2]]
    M=[row(i,three(x)) for i,x in enumerate(angles*2)]
    V=[[x-z for x,z in zip(M[i],row(i,arc(h,1)[j]))] for j in range(3) for i,h in enumerate(angles*2)]
    U=[max(sum(abs(x) for x in c).upper() for c in V[i::24]) for i in range(24)]
    def bound(c,pairs,box=None):
        # residual dual component pays the support function of the entire box
        rem=c[:];a=R(0)
        for i,z in pairs:
            z=r(z);assert z>=0
            rem=[p-z*w for p,w in zip(rem,M[i])]
            a+=z*(b[i]+U[i])
        if box is None:return (a+sum(abs(x) for x in rem)).upper()
        return (a+sum(max((x*l).upper(),(x*h).upper()) for x,l,h in zip(rem,*box))).upper()
    for step in v['steps']:
        assert len(step)==72
        w=[bound(c,p) for c,p in zip(V,step)]
        U=[min(u,max(w[i::24])) for i,u in enumerate(U)]
    B=[bound([r(s*int(i==j)) for i in range(5)],p) for (s,j),p in zip(product([1,-1],range(5)),v['axes'])]
    assert len(B)==10
    assert t in ('0.02','0.025','0.04') and ('tree' in v)==(t=='0.04')
    if t=='0.02':
        assert -B[8]>(r('.009') if n==600 else r('.048'))
    if t=='0.025':
        a=-bound([r('.5'),0,0,-1,0],v['gain'])
        assert a>r('.032') and -B[6]>r('.5') and B[0]<0
    if 'tree' not in v:return
    L,H=[list(map(r,x)) for x in v['box']]
    assert bound([1,0,0,0,0],v["negative"],([-1,-1,-1,0,-1],[1,1,1,0,1]))<0
    assert all(a< -B[5+i] and h>B[i] for a,h,i in zip(L,H,[0,1,2,4]))
    embed=lambda a:a[:3]+[R(0)]+a[3:]
    def cover(l,h,node):
        c=[(a+b)/2 for a,b in zip(l,h)];j=node[0]
        if isinstance(j,int):
            assert 0<=j<4
            x=l.copy();x[j]=c[j];z=h.copy();z[j]=c[j]
            return cover(l,z,node[1])+cover(x,h,node[2])
        box=embed(l),embed(h)
        if j=='empty':
            assert bound([R(0)]*5,node[1],box)<0
            return 1
        assert j=='poly'
        k,u,v,f=c
        val=v*f*(1+k*k)-k*(u*u+v*v+f*f)
        g=[2*k*v*f-u*u-v*v-f*f,-2*k*u,f*(1+k*k)-2*k*v,v*(1+k*k)-2*k*f]
        K,U,V,F=[max(abs(a).upper(),abs(b).upper()) for a,b in zip(l,h)]
        H=[[2*V*F,2*U,2*(K*F+V),2*(K*V+F)],[2*U,2*K,0,0],
           [2*(K*F+V),0,2*K,1+K*K],[2*(K*V+F),0,1+K*K,2*K]]
        e=[(a-b)/2 for a,b in zip(h,l)]
        lower=val-dot(g,c)-bound(embed([-a for a in g]),node[1],box)-dot(e,[dot(row,e) for row in H])/2
        assert lower>0
        return 1
    cover(L,H,v['tree'])

def cone(l,h,a,b,p):
    # Check the strict incompatibility without inverting the formula for p.
    _,s,c=three(a);_,S,C=three(b)
    K=(1-c*C)/(s*S)
    g=(1-l*h*(K if l*h>0 else 1))/((1-l*l)*(1-h*h)).sqrt()
    t=2*p/(1-p*p)
    assert g>K+t*t*(c-C)**2/(2*s*S)
def band():
    def rows(f):return list(csv.DictReader(f.open()))
    raw={(int(z['radius']),int(z['nm']),z['kind'][0],int(z['angle'])):(r(z['lo']),r(z['hi']))
         for z in rows(LOCAL/'mo_s20_spectra.csv') if z['cd']}
    W=json.loads((LOCAL/'moves.json').read_text())
    count=0;cells=0;checks=0
    for b in rows(LOCAL/'band_full.csv'):
        rad,n=int(b['radius']),int(b['nm'])
        for key in ['c0','e0','e2','e5']:
            w=W[f'{rad}-{n}-{key}']
            Y={a:raw[rad,n,key[0],a] for a in angles if (rad,n,key[0],a) in raw}
            assert w['a']==list(Y) and len(w['move'])==len(Y)
            eps=F(b[key+'lo']);t=r(int(key[1]))/100
            assert F(b[key+'hi'])-eps<F(1,2500) and 0<=eps<15
            z=[];alpha,beta=map(r,[w['alpha'],w['beta']])
            assert alpha**2+beta**2<1+r('1e-12') and abs(beta)<1
            for (a,(x,y)),s in zip(Y.items(),w['move']):
                assert abs(r(s))<r(b[key+'hi'])+r('1e-7')
                _,u,v=three(a+r(s))
                val=alpha*u/(1+beta*v)
                assert x-t-r('1e-8')<val<y+t+r('1e-8')
                L=max((x-t).lower(),(-y-t).lower())
                if L<=0:continue
                H=max((y+t).upper(),(-x+t).upper())
                z.append((logtan(abs(a)-eps),loghigh(abs(a)+eps),lo(L),hi(H)))
            if eps>0:
                queue=[(max(v[2] for v in z),N)]
                while queue:
                    m,M=queue.pop();cells+=1
                    if not spantest(z,None,m,M):continue
                    assert M-m>1,(rad,n,key)
                    mid=(m+M)//2;queue.extend([(m,mid),(mid,M)])
            p=r(b[key+'p'])-r('1e-7')
            if p>0:
                found=False
                for a,d in combinations([a for a in Y if 0<abs(a)<90],2):
                    x,y=Y[a];u,v=Y[d]
                    if a<0:x,y=-y,-x
                    if d<0:u,v=-v,-u
                    l=min(y.upper(),v.upper())+t;h=max(x.lower(),u.lower())-t
                    if not (-1<l<h<1):continue
                    try:cone(l,h,min(abs(a),abs(d))-1,max(abs(a),abs(d))+1,p)
                    except AssertionError:continue
                    found=True;break
                assert found
                checks+=1
            count+=1
    assert count==432
    return dict(brackets=count,cells=cells,positive_cone=checks)
def cnt_cert(n,same,tol,e):
    # Enclose A+B from the exact angle inversion. A >= |B|, 0 <= A <= 1.
    import numpy as np
    with np.load(ROOT/'inputs/cnt.npz') as f:
        X=f['c2'];Z=f['cd']
    i=min(range(len(X)),key=lambda i:abs(X[i,0]-4.77))
    j=next(j for j,v in enumerate(Z[:,0]) if v>X[i,0])
    E=r(X[i,0]);w=(E-r(Z[j-1,0]))/(r(Z[j,0])-r(Z[j-1,0]))
    y=list(map(r,X[i,1:]))+[(1-w)*r(Z[j-1,1])+w*r(Z[j,1])]
    cuts=[]
    for a,v in zip([15,45,60,30],y[:n]):
        # Include decimal conversion and interpolation rounding.
        small=(v-r(tol)-r('1e-9'))*112*R.pi()/180000
        large=(v+r(tol)+r('1e-9'))*112*R.pi()/180000
        assert small>0 and large<1
        cuts.append((small.sin(),1-small.cos(),large.sin(),1-large.cos(),
                     -three(a-e)[2],-three(a+e)[2]))
    steps=0;unit=R(1);zero=R(0)
    def inv2(b,f):
        # f=-cos(2 theta)
        if abs(b)==1:return R('1e50')
        return 1+(b-f)**2/((1-b*b)*(1-f*f))
    stack=[(-unit,unit,zero,unit)]
    while stack:
        b,c,l,h=stack.pop();steps+=1
        L=l if same else zero;H=2*h
        for s,t,u,v,f,g in cuts:
            x=inv2(c,f) if c<f else (inv2(b,g) if b>g else unit)
            L=max(L,(s*(max(zero,(x-h*h).lower())).sqrt()+t*l).lower())
            if abs(b)!=1 and abs(c)!=1:
                z=max(inv2(b,g).upper(),inv2(c,f).upper())
                H=min(H,(u*(z-l*l).sqrt()+v*h).upper())
            if L>H:break
        else:
            assert steps<300000 and max(c-b,h-l)>r('1e-10')
            m=(b+c)/2;q=(l+h)/2
            if c-b>h-l:stack.extend([(b,m,l,h),(m,c,l,h)])
            else:stack.extend([(b,c,l,q),(b,c,q,h)])
    return steps

if __name__=='__main__':
    result=dict(harmonic_vertices=scalar(),band=band(),cnt_same=cnt_cert(3,True,'.5',1),cnt_both=cnt_cert(4,False,1,1))
    for nm,V in json.loads((LOCAL/'dual.json').read_text()).items():
        assert set(V)=={'0.02','0.025','0.04'}
        n=int(nm);z=data(n)
        for t,v in V.items():outer(n,t,v)
        q={}
        for t in ['0','.02','.025','.03','.04','.05','.06','.08']:
            l=z[9]+r(t);h=-z[3]-r(t)
            _,s,c=three(44);K=(1+c*c)/(s*s)
            g=(1-l*h*K)/((1-l*l)*(1-h*h)).sqrt()
            u=(g-K)*s*s/(2*c*c)
            p=float(u.sqrt()/((1+u).sqrt()+1))
            cone(l,h,44,46,p-r('1e-9'))
            q[t.replace('.','0.',1)]=math.floor((p-1e-9)*1000)/1000
        result.setdefault('rho_floor',{})[nm]=q
    j=FIT['paired']
    for n,a,b in zip([600,650],j['alpha'],j['beta']):
        upper_curve(data(n),a,b,j['moves'],15.037,0,r('.02'))
    result['shared_angle_boxes']=combined([data(n) for n in [600,650]],15,r('.02'))
    (D/'proof.json').write_text(json.dumps(result,indent=1)+'\n')
    print(result['band'],result['shared_angle_boxes'])
