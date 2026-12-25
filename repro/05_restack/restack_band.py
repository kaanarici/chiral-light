"""Interval-valued readings. Peak subdivision is an outer test, witnesses use actual angles.

The brackets of all windows and the angular solutions determine readings of Zhang et al.,
so they stay in external/zhang. The release gets one movement per wavelength and ranges.
"""
import csv,json
from pathlib import Path
import numpy as np
from mo_lines import spectra,pairs,COLS,LOCAL
from mo_cone import combinations0
from twist_angle import curve,minimax
D=Path(__file__).resolve().parent/'results/restack'
A=np.array(sorted(COLS))
anchors=[600,650,500,525,550,575,625,675]
grid=sorted(range(500,676,5))
def dump(name,rows,folder=D):
    with (folder/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader();w.writerows(rows)
def data(rad=2):
    rows=spectra()
    return {(r['kind'][0],int(r['nm']),int(r['angle'])):np.array([float(r[k] or 'nan') for k in ('lo','cd','hi')])
            for r in rows if int(r['radius'])==rad}
def read(z,k,n):
    return np.array([z[k,n,a] for a in A]).T
def markers(z,threshold=100):
    errors=[]
    for p in pairs():
        if int(p['threshold'])!=threshold:continue
        key=p['kind'][0],int(p['nm']),int(p['angle'])
        l,c,h=z[key];v=float(p['cd'])
        if np.isfinite(c):errors.append((*key,v,c,max(0,l-v,v-h)))
    return errors
def intersect(x,y):
    out=[]
    for l,h in sorted((max(a,c),min(b,d)) for a,b in x for c,d in y if max(a,c)<=min(b,d)):
        if out and out[-1][1]>=l:out[-1][1]=max(out[-1][1],h)
        else:out.append([l,h])
    return out
def search(a,l,h,e):
    # z=log(tan theta), peak at B. Intersect allowed B over both quadrants.
    low=max(np.maximum(l,-h).max(),0.)
    if low==0:return 0.,0.,1
    for sign in (1,-1):
        parts=[];valid=True
        for i,ang in enumerate(a):
            group=[]
            for sg in (1,-1):
                L=max(0,min(l[i]*sg*sign,h[i]*sg*sign));U=max(l[i]*sg*sign,h[i]*sg*sign)
                if U<0:continue
                for center in (sg*ang,sg*ang+180):
                    u=max(0,center-e);v=min(90,center+e)
                    if u>v:continue
                    if u==0 and v==0 or u==90 and v==90:
                        if L==0:group.append((-np.inf,np.inf,0,1))
                        continue
                    if U<=0:continue
                    logtan=lambda x:np.log(np.tan(np.deg2rad(x)))
                    group.append((logtan(u) if u else -np.inf,logtan(v) if v<90 else np.inf,L,U))
            if not group:valid=False;break
            parts.append(group)
        if not valid:continue
        def loc(x,y):
            win=[(-np.inf,np.inf)]
            for group in parts:
                intervals=[]
                for u,v,L,U in group:
                    if y<L:continue
                    r=np.arccosh(max(1,y/L)) if L else np.inf
                    q=np.arccosh(max(1,x/U))
                    intervals.extend([(u-r,v-q),(u+q,v+r)])
                win=intersect(win,intervals)
                if not win:return
            lo,hi=win[0]
            return max(lo,min(hi,0.))
        stack=[(low,1.)]
        while stack:
            x,y=stack.pop()
            if loc(x,y) is None:continue
            m=(x+y)/2
            for p in [x,m,y]:
                b=loc(p,p)
                if b is not None:return p,b,sign
            if y-x<1e-12:raise ArithmeticError('undecided peak')
            stack.extend([(x,m),(m,y)])
def angle(a,l,h):
    lo=0.;hi=42.
    r=search(a,l,h,0.)
    if r:hi=0.
    else:
        r=search(a,l,h,hi)
        assert r
        for _ in range(17):
            m=(hi+lo)/2
            q=search(a,l,h,m)
            if q:hi=m;r=q
            else:lo=m
    p,b,sign=r
    # Check the upper result separately by inverting both interval endpoints.
    alpha=sign*p/np.cosh(b);beta=np.tanh(b)
    s=np.arcsin(np.clip(sign*np.array([l,h])/p,-1,1))/2
    u=np.r_[s,np.pi/2-s]
    xs=np.rad2deg(np.arctan2(np.exp(b)*np.sin(u),np.cos(u)))
    delta=np.vstack([np.zeros(len(a)),(xs-a+90)%180-90])
    val=curve(alpha,beta,a+delta)
    ok=(val>=l-1e-9)&(val<=h+1e-9)
    move=delta[np.argmin(np.where(ok,abs(delta),np.inf),0),np.arange(len(a))]
    assert np.all(ok.any(0)) and abs(move).max()<=hi+1e-6
    return lo,hi,alpha,beta,move.tolist()
def main():
    res=[];witness={}
    for rad in [2,0,3]:
        z=data(rad)
        for t in (100,50,180):
            rows=markers(z,t)
            assert max(v[-1] for v in rows)==0
        for n in anchors+sorted(set(grid)-set(anchors)):
            L,Y,H=read(z,'e',n);l,y,h=read(z,'c',n)
            ok=np.isfinite(Y+y)
            gaps=np.maximum.reduce([L-h,l-H,np.zeros_like(L)])[ok]
            out=dict(radius=rad,nm=n,common=int(ok.sum()),disjoint=int(sum(gaps>0)),rms=np.mean((Y[ok]-y[ok])**2)**.5,
                     maxgap=max(gaps),worst=A[ok][gaps.argmax()])
            for k,(lo,c,hi) in [('e',(L,Y,H)),('c',(l,y,h))]:
                ix=np.isfinite(c);a=A[ix];lo,c,hi=[v[ix] for v in (lo,c,hi)]
                out[k+'N']=len(a);out[k+'fit']=float(minimax(c,a)[0])
                for t in ([0,2,5] if k=='e' else [0]):
                    low,up,alpha,beta,moves=angle(a,lo-t/100,hi+t/100)
                    key=k+str(t)
                    out[key+'lo']=low;out[key+'hi']=up
                    out[key+'p']=float(combinations0(a,lo-t/100,hi+t/100,0.,1.))
                    witness[f'{rad}-{n}-{key}']=dict(a=a.tolist(),alpha=alpha,beta=beta,move=moves)
            res.append(out)
            if rad==2 and n in anchors:print(n,*(round(out[j],4) for j in ['common','disjoint','rms','maxgap','efit','e0hi','e2hi','e5hi','e5p','cfit','c0hi']),flush=True)
    dump('band_full',sorted(res,key=lambda v:(v['radius'],v['nm'])),LOCAL)
    (LOCAL/'moves.json').write_text(json.dumps(witness,indent=1)+'\n')
    publish(res)
def publish(res):
    work=sorted((v for v in res if v['radius']==2),key=lambda v:v['nm'])
    # At 600 nm the movement and the two printed markers would fix a third reading.
    dump('band',[dict(nm=v['nm'],compared=v['common'],disjoint=v['disjoint'],rms='%.3f'%v['rms'],
                      movement='' if v['nm']==600 else '%.2f'%v['e0lo']) for v in work])
    span=lambda key:[round(f(v[key] for v in work),2) for f in (min,max)]
    summary=dict(wavelengths=len(work),working_window={'0':span('e0lo'),'0.05':span('e5lo')},
      above_one_degree_with_0_05={k:sum(v['e5lo']>1 for v in res if v['radius']==r) for k,r in [('narrow',0),('working',2),('wide',3)]},
      simulated_largest=max(v['c0hi'] for v in res),widest_bracket=max(v[k+'hi']-v[k+'lo'] for v in res for k in ('e0','e2','e5')),
      rms_all=round(float(np.sqrt(sum(v['common']*v['rms']**2 for v in work)/sum(v['common'] for v in work))),3))
    (D/'band_summary.json').write_text(json.dumps(summary,indent=1)+'\n')
if __name__=='__main__':main()
