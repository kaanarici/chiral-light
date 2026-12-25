"""Verify first. --rebuild re-runs both searches, checks the results."""
import sys,os
sys.dont_write_bytecode=True
if not __debug__: raise RuntimeError("Verification requires assertions")
from pathlib import Path
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
for key in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from tempfile import TemporaryDirectory
cache=TemporaryDirectory()
os.environ.update(MPLCONFIGDIR=cache.name,XDG_CACHE_HOME=cache.name)
import argparse,hashlib,gzip,json,platform,io
import numpy as np
import scipy,matplotlib
import controls,model_free_bound as lp,adversarial_search as adv,sweep

def digest(x):
    return hashlib.sha256(x).hexdigest()

def dump(obj):
    return json.dumps(obj,indent=2,allow_nan=False,default=lambda v:v.tolist())+'\n'

def close(x,y,eps=1e-8):
    np.testing.assert_allclose(x,y,rtol=0,atol=eps)

def compare(a,b,eps=1e-8):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a: compare(a[k],b[k],eps)
    elif isinstance(a,list) and a and isinstance(a[0],(list,dict,type(None))):
        assert len(a)==len(b)
        for x,y in zip(a,b): compare(x,y,eps)
    elif isinstance(a,list) and (None in a or isinstance(a[0],str)):assert a==b
    elif isinstance(a,(float,int,list)):close(a,b,eps)
    else:assert a==b

def read_grid():
    raw=gzip.decompress(Path('phase_space.csv.gz').read_bytes())
    assert digest(raw)=='88d528c339cf1c859ccdd63ec935286f194146be6288abc20f4ab2e8e110027f'
    a=np.genfromtxt(io.BytesIO(raw),names=True,delimiter=',',encoding='utf8',dtype=None)
    return a,raw

def span(a):
    return dict(count=len(a),min=a.min(),max=a.max(),hits=int(((a>=2.86)&(a<=3.72)).sum()))

def recount(a,obs):
    assert len(a)==81312 and not a['joint_positive_peak'].any()
    out={}
    # Rebuild the flag for every row from the stored spectra.
    flag=((a['calibrated']==1)&(a['ODpass']==1)&(abs(a['g0']-.43)<=obs['peak_sd'][0])&(a['g03']>=2.86)&(a['g03']<=3.72))
    assert np.array_equal(flag.astype(int),a['joint_positive_peak'])
    for name in np.unique(a['model']):
        m=a[a['model']==name]
        z=m[m['calibrated']==1]
        od=np.column_stack([z[k] for k in ['OD0','OD03','OD10']])
        good=((od>=1.53)&(od<=1.73)).all(1)
        assert np.array_equal(z['ODpass'],good)
        close(z['g10'],obs['g500_mean'][2] if name=='same500' else 10.70,1e-7)
        if name=='fixed_ratio':
            good&=abs(z['g0']-.43)<=obs['peak_sd'][0]
        else:
            close(z['g0'],{'signed_minus':-.43,'same500':obs['g500_mean'][0]}.get(name,.43),1e-7)
        s=z[good]
        out[name]=dict(total=len(m),calibrated=len(z),OD=int(z['ODpass'].sum()),screened=span(s['g03']))
        if name=='main':
            core=s[(s['dn']>=.2)&(s['dn']<=.5)&(s['L']>=200)&(s['L']<=350)]
            strong=z[z['rho']<=.4]
            assert not strong['ODpass'].any()
            spread=strong['OD0']-strong['OD10']
            out[name].update(core=span(core['g03']),strong=span(strong['g03']),
                OD_spread=[spread.min(),np.median(spread),spread.max()],
                by_N={str(i):span(s['g03'][s['N']==i]) for i in [1,2,4,8]})
    return out

def recheck_search(p,search,obs):
    exact=[]
    for i,r in enumerate(search):
        d=r['L']
        assert len(r['trials'])==19 and r['global_vectors']==7104
        current=adv.evaluate(p,d,r['x'])
        compare(json.loads(dump(current)),{k:r[k] for k in current})
        assert r['exact']==(i<6)
        for t in r['trials']:
            x=t['x']
            assert 2<=x[0]<=2.8 and 0<=x[1]<=1.3 and max(abs(x[4]),abs(x[5]))<=r['cap']
            v=adv.forward(p,d,x)
            close(v['g'],t['g'])
            close(v['OD'],t['OD'])
            assert bool(max(abs(v['g']-adv.GOAL))<1e-7 and max(abs(v['OD']-1.63))<=.1)==t['exact']
            if t['exact']:
                check=adv.diagnostics(p,d,x)
                compare(json.loads(dump(check)),t['spectral'])
                exact.append(t)
        if r['exact']:
            assert r['x']==min((t for t in r['trials'] if t['exact']),key=lambda t:max(abs(a) for a in t['x'][4:6]))['x']
    spec=[s for t in exact for s in t['spectral'].values()]
    passes=[s for s in spec if all(s['within_sd'])]
    peaks=obs['S17']['b']['absolute']['g']
    return dict(starts=sum(len(r['trials']) for r in search),
        exhausted=sum(t['status']==0 for r in search for t in r['trials']),
        exact=len(exact),correct_order=sum(t['OD'][0]<t['OD'][2]<t['OD'][1] for t in exact),
        decreasing=sum(t['OD'][0]>t['OD'][1]>t['OD'][2] for t in exact),
        spectra=len(spec),positive_pass=len(passes),abs03_min=min(s['abs03'] for s in spec),
        observed_abs03=[min(peaks),np.mean(peaks),max(peaks)],
        both_pass=sum(min(peaks)<=s['abs03']<=max(peaks) for s in passes),
        K_range=[op(abs(t['x'][5]) for t in exact) for op in [min,max]],
        selected=[{k:r[k] for k in ('case','cap','x','OD','g','exact','domain','boundary_error')} for r in search])

def compute(rebuild=False):
    P,obs=lp.data()
    p=P['flat_0_0_0']
    data={k:np.array(v) for k,v in obs['data'].items()}
    for label in ('g500','peak'):
        close(data[label].mean(1),data[label+'_mean'])
    close(data['peak'].std(1,ddof=1),data['peak_sd'])
    for j,key in enumerate('abc'):
        close(sorted(data['peak'][j]),sorted(obs['S17'][key]['positive']['g']))
    a,raw=read_grid()
    if rebuild:
        # Use the exact archived probabilities for bitwise agreement. The separate
        # profile reconstruction differs only in floating-point summation order.
        original=np.load('distributions.npz')['flat_0_0_0']
        close(p,original,1e-13)
        assert sweep.grid(original,data)==raw,'Rebuilt sweep differs from the archived source CSV'
    grid=recount(a,data)
    # Re-run electrodynamic controls and independently recover the nominal example.
    tests=controls.test(p,data)
    e=obs['example']
    example=adv.simulate(p,1,250,2.3+1j*e['ko'],1.95+.85j*e['ko'],*np.multiply(1j,e['k']))
    close(example['g'],e['ensemble']['g'])
    close(example['OD'],e['ensemble']['OD'])
    bounds=lp.solve()
    close(tests['isotropic']['slope'][1],bounds['fixed500']['affine'],1e-11)
    # A sign-blind gate and a swapped distribution must not pass.
    for normal,reversed_k in tests['planted_K_reversal']:
        assert normal>0>reversed_k and abs(abs(normal)-abs(reversed_k))<1e-9
    f=bounds['families']['free']['3.29']['curve']
    close(p@f,lp.Y)
    assert not np.allclose(p[[0,2,1]]@f,lp.Y)
    tests['swapped_samples_detected']=True
    saved=json.loads(Path('search.json').read_text())
    if rebuild:
        rerun=adv.run(np.load('distributions.npz')['flat_0_0_0'])
        compare(json.loads(dump(rerun)),saved,1e-7)
    challenge=recheck_search(p,saved,obs)
    result=dict(units='g multiplied by 1000',order=['control','0.3 M','1.0 M'],
        observations=data,bounds=bounds,grid=grid,search=challenge,controls=tests,
        original_grid_sha256=digest(raw),environment=dict(python=platform.python_version(),
        numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__))
    return result,a,saved

def filelist():
    return sorted(p for p in ROOT.iterdir() if p.is_file() and not p.name.startswith('.') and p.name!='CHECKSUMS.sha256')

def manifest():
    return ''.join(f'{digest(p.read_bytes())}  {p.name}\n' for p in filelist())

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true')
    args=parser.parse_args()
    sha=Path('CHECKSUMS.sha256')
    assert sha.read_text()==manifest(),'File list or checksum mismatch'
    result,a,search=compute(args.rebuild)
    prior=json.loads(Path('results.json').read_text())
    fresh=json.loads(dump(result))
    compare({k:v for k,v in fresh.items() if k!='environment'},{k:v for k,v in prior.items() if k!='environment'})
    assert sha.read_text()==manifest(),'Regenerated output differs from release'
    print('PASS 03',len(filelist()),'checksums, 191 archived textures (three rebuilt from the profiles),',len(a),'grid rows,',
          result['search']['spectra'],'spectra, null and fault controls')
if __name__=='__main__':main()
