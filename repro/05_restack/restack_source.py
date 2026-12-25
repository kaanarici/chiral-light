"""As-deposited relations, unaltered optical transfers and explicit alternatives."""
import csv,json
import numpy as np
from scipy.optimize import least_squares
from mo_single import load_single,obs,tab,film
from mo_stack import load_mo,dielectric,layers,powers,zcd,ANG
from moo_data import LOCAL
from restack_band import D,A,data,read,grid,dump

def stats(x):
    z=np.asarray(x);z=z[np.isfinite(z)]
    return dict(n=z.size,rms=float(np.sqrt(np.mean(z*z))),maximum=float(max(abs(z))))
def plane(w,a,d,h,model='full',gap=0.,ng=1.,ni=1.,no=1.45):
    w=np.asarray(w)[:,None]
    n=np.sqrt(dielectric(w))
    if model=='full':return layers(w,a,d,h,gap,ng,ni,no)
    if model=='S11':
        n=np.sqrt(dielectric(w).real+0j)
    assert model in ('S11','bulk')
    t=np.exp(2j*np.pi*n*d/w[...,None])
    u=np.exp(2j*np.pi*n*h/w[...,None])
    x=np.deg2rad(a);c=np.cos(x);s=np.sin(x)
    R=np.stack([c,s,-s,c],-1).reshape(-1,2,2)
    return u[...,None]*R*t[...,None,:]

def fresnel(w,a,d,h,gap=0.,ng=1.,ni=1.,no=1.45):
    # Single-film scattering seen from the spacer. Solve all four internal amplitudes.
    w=w[:,None];n=np.sqrt(dielectric(w))
    def side(ext,depth):
        q=(ng-n)/(ng+n);b=(n-ext)/(n+ext);z=np.exp(2j*np.pi*n*depth/w[...,None])
        den=1+q*b*z*z
        r=(q+b*z*z)/den
        t=4*np.sqrt(ng*ext)*n*z/((ng+n)*(n+ext)*den)
        return r[...,None]*np.eye(2),t[...,None]*np.eye(2)
    r,t=side(ni,d);s,u=side(no,h)
    c=np.cos(np.deg2rad(a));b=np.sin(np.deg2rad(a))
    R=np.stack([c,b,-b,c],-1).reshape(-1,2,2)*np.exp(2j*np.pi*ng*gap/w)[...,None,None]
    M=r@R.swapaxes(-1,-2);N=s@R;I=0*M+np.eye(2)
    return u@R@np.linalg.solve(np.block([[I,-M],[-N,I]]),np.concatenate([t+0*M,0*M],-2))[...,:2,:]

def phase_test(x,y,c,h):
    z=obs(x,y,c)
    assert np.all(abs(z)<=1)
    return 2*np.pi-np.arccos(z)-h
def single():
    w,x,y,c,d,h=tab()
    z=phase_test(x[3:],y[3:],c[3:],h[:-3])
    assert len(z)==13209 and max(abs(z))<9e-8
    T=film(w,187);xp,yp=(abs(T)**2).T;cp=abs(T[:,0]-T[:,1])**2/4
    q=dict(delta=stats(abs(x-y)/(x+y)-d),unshifted=stats(phase_test(x,y,c,h)),
           shifted=stats(z),shift_nm=float(max(w[3:]-w[:-3])),cos_range=[float(f(obs(x,y,c))) for f in (min,max)],
           film=[stats(v) for v in [xp-x,yp-y,cp-c]],negative_D=0)
    z=load_single()
    for i,nm in enumerate((550,600,650)):
        t,u,l,b=z['D'][:,4*i:4*i+4].T
        m,v,o,p=z['E'][:,4*i:4*i+4].T
        valid=np.isfinite(b);assert np.array_equal(t,m) and np.array_equal(l,o,equal_nan=True)
        q['negative_D']+=int(sum(u<0))
        def forward(t):
            g=film(nm,t)
            X,Y=(abs(g)**2).T
            return abs(X-Y)/(X+Y),np.angle(g[:,1]/g[:,0])%(2*np.pi)
        sim,phase=forward(t);d0,p0=forward(l[valid])
        n=np.sqrt(dielectric(nm));k=2*np.pi/nm
        s7=abs(np.diff(n.real)[0])*k*t
        q[nm]=dict(full_D=stats(sim-u),full_E=stats(phase-v),S7=stats(s7-v),D8=stats(d0-b[valid]),E8=stats(p0-p[valid]),
                 delta_n=float(s7[-1]/(k*t[-1])),slope=float(v[-1]/(k*t[-1])),E_linear=stats(v-v[-1]*t/t[-1]))
        if nm==600:
            def s6(t):
                a=1+np.exp(.032*t)/3.04
                b=1.71*(1-.222*np.cos(2*k*n[1].real*t))
                return (a-b)/(a+b)
            q[nm].update(S6=stats(s6(t)-u),S6_abs=stats(abs(s6(t))-u),S6_8=stats(s6(l[valid])-b[valid]),
                         slope_S7=stats(2.309*k*t-v),gamma=float(k*n[0].imag))
    return q

def fig3(z):
    out={}
    for name,f,depth in [('D','F',(55,165)),('E','G',(73,73))]:
        q=z['fig3'+name];r=z['fig3'+f]
        assert not np.isfinite(q[518:]).any() and not np.isfinite(r[518:]).any()
        w,c,l,b,W,p,m,h=q[:518].T
        if name=='D':c=c/100;h=h/100
        else:b,c=c,b
        for v in (W,r[:518,0],r[:518,8]):assert np.array_equal(v,w)
        if name=='E':assert np.array_equal(w,z['fig3D'][:518,0])
        t=plane(w,[60],*depth)[:,0]
        assert abs(t-fresnel(w,[60],*depth)[:,0]).max()<1e-10
        pred=zcd(t);power=powers(t)
        for face,(x,y,u,zero) in enumerate([(l,b,c,r[:518,4]),(m,p,h,r[:518,12])]):
            offset=x*(1-u)/(1+u)-y
            dx=1. if name=='D' and not face else 0.
            assert max(abs(offset-dx))<.0005
            raw=np.c_[x,y]/100
            out[name+str(face)]=dict(implied=[float(min(offset)),float(max(offset))],
              direct=stats((x-y)/(x+y)-u),relation=stats((x-y-dx)/(x+y+dx)-u),zero=stats(u-zero),
              full=stats(pred[:,face]-u),full_power=stats(power[:,face]-raw),
              bare_power=stats(power[:,face]*2.45**2/5.8-raw),
              reverse_sign=stats(-pred[:,face]-u),
              bulk=stats(zcd(plane(w,[60],*depth,'bulk'))[:,0,face]-u))
    return out

def fig4(z):
    v=z['fig4C'];assert np.array_equal(v,z['fig4D'][:,[0,5,4,3,2,1]])
    assert np.array_equal(v[:,1],-v[:,-1])
    q=list(csv.DictReader((LOCAL/'mo_fig4.csv').open()))
    result={}
    for p in 'CD':
        for thresh in (52,32,70):
            a=[r for r in q if r['panel']==p and int(r['threshold'])==thresh]
            u=np.array([np.interp(int(r['nm']),v[:,0],v[:,1 if int(r['angle'])>0 else -1]) for r in a])
            l,y,h=np.array([[float(r[k]) for k in ('lo','cd','hi')] for r in a]).T
            # The largest difference would give one reading of a printed curve.
            result[p+str(thresh)]=dict(miss=int(sum((u<l)|(u>h))),n=len(a),rms=round(stats(u-y)['rms'],5))
    return result

def score(err):
    return dict(n=int(np.isfinite(err).sum()),rms='%.5f'%stats(err)['rms'])
def models(z,printed=True):
    """Compare optical models with the workbook of Fig. 4 and, if extracted, with the printed curves of S20b,c."""
    s=data() if printed else None;w=np.array(grid)
    rows=[];replay=[]
    for key,t,ang,depth,M in [('4',z['fig4C'][:,0],ANG,(55,165),z['fig4C'][:,1:])]+[
        (k,w,A,(70,230),np.array([read(s,k,n)[1] for n in grid])) for k in 'ce'*printed]:
        for label,a,d,h,method,gap,ng,ni,no in [
          ('full',ang,*depth,'full',0,1,1,1.45),('bulk',ang,*depth,'bulk',0,1,1,1.45),
          ('S11',ang,*depth,'S11',0,1,1,1.45),('axes',90-ang,*depth,'full',0,1,1,1.45),
          ('layers',ang,*depth[::-1],'full',0,1,1,1.45),('ports',ang,*depth,'full',0,1,1.45,1),
          ('air10',ang,*depth,'full',10,1,1,1.45),('glass10',ang,*depth,'full',10,1.45,1,1.45)]:
            T=plane(t,a,d,h,method,gap,ng,ni,no)
            if method=='full':
                alt=fresnel(t,a,d,h,gap,ng,ni,no)
                replay.append(float(abs(T-alt).max()))
            y=zcd(T)
            for j in (0,1):
                for sign in (1,-1):
                    rows.append(dict(target=key,model=label,face=j,sign=sign,**score(sign*y[...,j]-M)))
        # Local fits only. One unchanging thickness pair / spacer per entire panel.
        for aa,angles in [('given',ang),('axes',90-ang)]:
            for h0 in [list(depth),[*depth,10.]]:
                def fun(h):
                    err=zcd(plane(t,angles,*h[:2],gap=h[2] if len(h)>2 else 0))[...,0]-M
                    return err[np.isfinite(M)]
                f=least_squares(fun,h0,bounds=([10,20,0][:len(h0)],[100,380,300][:len(h0)]),max_nfev=100)
                rows.append(dict(target=key,model=aa+'_'+'_'.join('%.5f'%b for b in f.x)+'_status'+str(f.status),
                                 face=0,sign=1,**score(f.fun)))
    assert max(replay)<1e-9
    return rows,max(replay)
if __name__=='__main__':
    z=load_mo()
    rows,replay=models(z);dump('transfer',rows)
    result=dict(fig2=single(),fig3=fig3(z),fig4=fig4(z),placeholder=int(z['fig3F_placeholder'].sum()),wave_check=replay)
    (D/'source.json').write_text(json.dumps(result,indent=1)+'\n')
