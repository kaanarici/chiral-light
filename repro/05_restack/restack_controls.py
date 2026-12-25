"""Run paired clean and faulty checks. Mutations live in memory."""
from moo_data import local_inputs
import csv,json
import numpy as np
from restack_band import D,markers,data,A
from mo_single import tab,load_mo
from restack_source import phase_test,plane,fresnel,fig3,fig4,models,single as phase_stats
from restack_optics import powers,contrast,ratio,positive,turned
from restack_cnt import load,single,a2,spectra,opposite,refit,even_over_odd
from mo_stack import zcd
from restack_proof import cnt_cert
from mo_cone import combinations0
def check():
    out={}
    def reject(key,clean,bad,threshold):
        assert clean<=threshold<bad,key
        out[key]=dict(clean=float(clean),mutant=float(bad),limit=threshold)
    extracted=local_inputs()
    if extracted:
        z=data();v=z.copy()
        for n in (600,650):
            v['e',n,-45],v['e',n,45]=v['e',n,45],v['e',n,-45]
        gap=lambda z:max(q[-1] for q in markers(z))
        assert gap(z)==0<gap(v)
    else:
        print('SKIP Zhang Fig. 4 and S20 digitization, marker/line and legend checks. Run --extract to enable.')
    w,x,y,c,d,h=tab()
    def phase(n):return max(abs(phase_test(x[n:n+13209],y[n:n+13209],c[n:n+13209],h[:-3])))
    reject('two-row phase pairing',phase(3),phase(2),1e-7)
    z=load_mo();v=z['fig3D'][:518]
    off=lambda a:max(abs(v[:,2]*(1-v[:,1]/100)/(1+v[:,1]/100)-a-1))
    reject('extra point in one R column',off(v[:,3]),off(v[:,3]+1),1e-5)
    diff=lambda q:max(abs(z['fig4C'][:,1]-q))
    reject('unreversed sheet order',diff(z['fig4D'][:,5]),diff(z['fig4D'][:,1]),0)
    m=np.arange(500,676,5)
    p=zcd(plane(m,A,70,230))
    err=lambda a:np.max(abs(zcd(fresnel(m,a,70,230))-p))
    reject('wrong angular origin in scattering',err(A),err(A+90),1e-9)
    p=load()
    peaks=p['angle'][:3,4]
    peak=lambda z:np.max(abs(peaks-z.max(0)))
    z=p['c2'][:,1:]
    reject('nanotube sign at 45',peak(z),peak(z*[1,-1,1]),.000051)
    # The unmodified CNT data fail exact single-face transport. Test label sensitivity on the replay.
    arr=np.array([[float(q['front'+str(a)]) for a in (15,45,60)] for q in csv.DictReader((D/'cnt_band.csv').open())])
    reject('nanotube swapped settings',max(single(a2,arr)[0]),max(single(a2,arr[:,[0,2,1]])[0]),1e-8)
    # Check the saved complex examples with direct solves, then change only one gain.
    values=[]
    for z in json.loads((D/'examples.json').read_text()):
        if 'ports' not in z:continue
        decode=lambda x:np.array(x)@np.array([1,1j])
        r,s,t,u=decode(z['ports']);T=decode(z['input'])
        a=A
        q=powers(r,s,t,u,a+z['offset'],T)
        y=ratio(z['coefficients'],a)
        values.append([max(abs(contrast(q,z['gain'])-y)),max(abs(contrast(q*[1.2,1],z['gain'])-y))])
    reject('extra gain after port replay',max(np.array(values)[:,0]),min(np.array(values)[:,1]),1e-9)
    # A fixed mixture of two opposite retarders has zero return. Change only its weights.
    a=np.array([44.,46.]);s=np.sin(2*np.deg2rad(a))
    test=lambda w:combinations0(a,(2*w-1)*s,(2*w-1)*s,0,0)
    reject('changing weights outside hypothesis',test(.6),test(np.array([.8,.2])),0)
    baseline=json.loads((D/'faults.json').read_text())
    assert baseline.keys()==out.keys()
    for key in out:
        for field,value in out[key].items():
            np.testing.assert_allclose(value,baseline[key][field],atol=1e-12,rtol=1e-8)
    print('PASS',len(out),'planted faults detected')

def same(new,old,where=''):
    """Equal structure and text, numbers equal to 1 part in 10^8 or to 10^-11."""
    if isinstance(old,dict):
        assert old.keys()==new.keys(),where
        for k in old:same(new[k],old[k],f'{where}/{k}')
    elif isinstance(old,list):
        assert len(old)==len(new),where
        for i,(a,b) in enumerate(zip(new,old)):same(a,b,f'{where}/{i}')
    elif isinstance(old,(int,float)) and not isinstance(old,bool):
        assert np.isclose(new,old,rtol=1e-8,atol=1e-11,equal_nan=True),(where,new,old)
    else:assert new==old,(where,new,old)
def table(key):
    def value(x):
        try:return float(x)
        except ValueError:return x
    return [{k:value(v) for k,v in r.items()} for r in csv.DictReader((D/(key+'.csv')).open())]
def plain(rows):
    out=[]
    for r in rows:
        out.append({})
        for k,v in r.items():
            try:out[-1][k]=float(v)
            except ValueError:out[-1][k]=v
    return out
def verify_tables():
    extracted=local_inputs()
    stored=lambda k:json.loads((D/(k+'.json')).read_text())
    # Workbooks of Chen
    z=load_mo();source=stored('source')
    same(json.loads(json.dumps(phase_stats())),source['fig2'],'fig2')
    same(json.loads(json.dumps(fig3(z))),source['fig3'],'fig3')
    rows,replay=models(z,printed=extracted)
    old=table('transfer')
    # Fitted thicknesses in the model names repeat to 5 decimals only with the same library versions.
    fixed=lambda q:[r for r in q if 'status' not in r['model'] and (extracted or r['target']==4)]
    assert len(fixed(old))==(96 if extracted else 32)
    same(fixed(plain(rows)),fixed(old),'transfer')
    assert max(replay,source['wave_check'])<1e-9
    # Nanotubes of Doumani et al.
    v=load();cnt=stored('cnt')
    scores,records,extra=spectra(v)
    same(plain(scores),table('cnt_scores'),'cnt_scores');same(records,table('cnt_band'),'cnt_band')
    same(json.loads(json.dumps(extra)),{k:cnt[k] for k in extra},'cnt')
    y=np.array(cnt['y']);src=v['c2'];i=abs(src[:,0]-4.77).argmin()
    np.testing.assert_array_equal(np.r_[src[i,1:],np.interp(src[i,0],v['cd'][:,0],v['cd'][:,1])],y)
    for n in (3,4):
        np.testing.assert_allclose(single(np.r_[a2,30.][:n],y[:n]),cnt[str(n)]['one'],rtol=1e-12)
    pair=opposite(y[:3])
    np.testing.assert_allclose(pair['faces'],cnt['opposite']['faces'],atol=1e-6)
    np.testing.assert_allclose([pair['pred30'],pair['peak_product']],[cnt['opposite'][k] for k in ('pred30','peak_product')],atol=1e-6)
    np.testing.assert_allclose(refit(y),cnt['refit_error'],atol=1e-6)
    proof=stored('proof')
    assert [cnt_cert(3,True,'.5',1),cnt_cert(4,False,1,1)]==[proof['cnt_same'],proof['cnt_both']]
    same([even_over_odd(v),len(v['pair'])],[cnt['pair_even_over_odd'],cnt['pair_rows']],'pair')
    # Synthetic mixtures and the three models of Fig. 4b
    same(plain(positive()),table('positive'),'positive')
    examples=stored('examples')
    assert len(examples)==13
    for q in examples:
        assert q.get('error',0)<=(.05 if q['case']=='direct' else .025 if q['case']=='0.0' else .0175) and q['identity']<1e-11 and q['min_power']>0
        if 'coefficients' in q:
            same([float(t) for t in turned(q,[-45.,45.])],q['turned45'],q['case'])
            same([float(ratio(q['coefficients'],a)) for a in (-45,45)],q['nominal45'],q['case'])
    # One movement per wavelength and the ranges
    band,summary=table('band'),stored('band_summary')
    assert [r['nm'] for r in band]==list(range(500,676,5)) and [r['nm'] for r in band if r['movement']=='']==[600]
    moves=[r['movement'] for r in band if r['movement']!='']
    assert [min(moves),max(moves)]==summary['working_window']['0']
    if extracted:same(fig4(z),source['fig4'],'fig4')
    print('PASS workbook, nanotube, mixture and example tables recomputed'+('' if extracted else
          '. STORED ONLY: printed-curve comparisons, angular movements and interval counts (run --extract, then --rebuild)'))
if __name__=='__main__':
    check();verify_tables()
