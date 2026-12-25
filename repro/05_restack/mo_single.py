"""Single-layer control, using the stated normalized linear transmissions.
Report both the intensity-level test and possible phase branches. Preserve all rows.
"""
from moo_data import *
from mo_stack import dielectric
src=INP/'mo_single.npz'
def extract_single(z):
    from openpyxl import load_workbook
    with zipfile.ZipFile(source(z,'zip')) as fp:
        w=load_workbook(io.BytesIO(fp.read('raw data/Fig2.xlsx')),read_only=True,data_only=True)
        d={}
        for tab in w:
            h=1 if tab.title in 'BC' else 2
            rows=list(tab.values)
            d[tab.title+'_label']=np.array(rows[:h],str)
            d[tab.title]=np.array(rows[h:],float)
    if src.exists():
        with np.load(src,allow_pickle=False) as q:
            for k,v in d.items():
                if k.endswith('label'):assert np.array_equal(q[k],v)
                else:assert np.array_equal(q[k],v,equal_nan=True)
    else:np.savez_compressed(src,**d)
def load_single():
    with np.load(src,allow_pickle=False) as v:return dict(v)
def tab():
    z=load_single()
    w,x,y,c=z['B'].T
    k,Delta,phi=z['C'].T
    assert np.array_equal(w,k)
    return w,x,y,c,Delta,phi
def obs(x,y,c):return (x+y-4*c)/(2*np.sqrt(x*y))
def film(w,d,g=1.45):
    n=np.sqrt(dielectric(w))
    z=(2*np.pi*np.asarray(d)/w)[...,None]*n
    return (1+g)/((1+g)*np.cos(z)-1j*(n+g/n)*np.sin(z))
if __name__=='__main__':
    if '--zip' in sys.argv:extract_single(sys.argv[sys.argv.index('--zip')+1])

