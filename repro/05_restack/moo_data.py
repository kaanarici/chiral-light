"""Read the Chen figshare workbooks without running workbook code.
Digitize S20 black points and Fig. 4C,D traces separately from source sheets.
"""
import csv,sys,hashlib,zipfile,io,json,subprocess
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
INP=ROOT/'inputs'
LOCAL=ROOT.parents[1]/'external'/'zhang'
DIGESTS={
    "mo_fig4.csv": "1350b7aefb97f8aa7a653c9f32d32ed1f4c398b7587bcb8e87acea2b577e7216",
    "mo_s20.csv": "023eab4269d5cfd1aa890e4c2bfd30a965270157e4f9a6911ae02db8c38d53bc",
    "mo_s20_spectra.csv": "2b81a7fd905209116b68deed353566a4976c40c9e3952419f8af41ea6bb0d020"
}

def local_inputs():
    if not any((LOCAL/name).exists() for name in DIGESTS):
        return False
    for name, expected in DIGESTS.items():
        path = LOCAL/name
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Missing or changed local extraction: {path}")
    return True

OUT=ROOT/'results'
RAW=INP/'mo_source.npz'
ANG=np.array([60.,30.,10.,-88.,-60.])
URL="https://ndownloader.figshare.com/files/67323977"
PRIMARY="https://pmc-oa-opendata.s3.amazonaws.com/PMC13642308.1/"
SHAS={'zip':'31f8e8f0ff9caeb99eb14cae3661854379de24be7ad87ac664aa77b8cabbda7b',
'jpg':'d7a93032358fc0a5cd0bcd3e3b9f2f35068af3f592647ddc32fcd15ebe772a5b',
'png':'4a75f1572f08bc4aa4316c2cbf595547c03a1f5932b889ede383a7532e26f75b',
'doc':'68e89025de7dcbed8886b875908c273121029869c482a24c284bfa89a061fc02',
'si':'6e678f9f8434302118d300e262198aaf1b222c36e5076b06d6f0b348fb65f4ab'}
def source(p,k):
    p=Path(p)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHAS[k],(p,k)
    return p

def extract(z):
    from openpyxl import load_workbook
    raw={}
    with zipfile.ZipFile(source(z,'zip')) as fp:
        for j,head,tabs in [(1,1,'B'),(3,2,'DEFG'),(4,1,'CD')]:
            wb=load_workbook(io.BytesIO(fp.read('raw data/Fig%d.xlsx'%j)),read_only=True,data_only=True)
            for tab in tabs:
                name='fig%d%s'%(j,tab)
                s=list(wb[tab].values)
                slots=s[head:]
                if name=='fig3F':
                    mask=np.array([[v=='########' for v in row] for row in slots],bool)
                    assert mask.sum()==22
                    raw[name+'_placeholder']=mask
                    slots=[[np.nan if v=='########' else v for v in row] for row in slots]
                raw[name]=np.array(slots,float)
                raw[name+'_label']=np.array(s[:head],str)
    assert np.array_equal(raw['fig4C_label'][0,1:].astype(float),ANG)
    assert np.array_equal(raw['fig4D_label'][0,[5,4,3,2,1]].astype(float),ANG)
    if RAW.exists():
        with np.load(RAW,allow_pickle=False) as r:
            for k,x in raw.items():
                if k.endswith('label'):assert np.array_equal(r[k],x)
                else:assert np.array_equal(r[k],x,equal_nan=True)
    else:np.savez_compressed(RAW,**raw)

def load_mo():
    with np.load(RAW,allow_pickle=False) as r:return dict(r)

def write(rows,name):
    output=io.StringIO()
    writer=csv.DictWriter(output,list(rows[0]),lineterminator='\n')
    writer.writeheader();writer.writerows(rows)
    LOCAL.mkdir(parents=True, exist_ok=True)
    path=LOCAL/name
    if path.exists():assert path.read_text()==output.getvalue()
    else:path.write_text(output.getvalue())

def s20(path):
    from PIL import Image
    from scipy.ndimage import distance_transform_edt
    a=np.array(Image.open(source(path,'png')))[:,:,0]
    assert a.shape==(4269,4236)
    rows=[]
    for nm,x in [(600,1663.5),(650,3056.5)]:
        for j,(y,half) in enumerate([(1988.,450.5),(3230.25,450.25)]):
            base=round(y-half)+20
            left=int(x)-25
            for cutoff in (100,50,180):
                region=a[base:base+857,left:left+1175]<cutoff
                h=distance_transform_edt(region)
                for i,xx in enumerate(np.linspace(x,x+1120,12)):
                    col=round(xx)-left-8;dist=h[:,col:col+17]
                    yy,ii=np.nonzero(dist>dist.max()-.25)
                    assert 8<dist.max()<13 and np.ptp(yy)<=4
                    pos=float(yy.mean()+base)
                    rows.append(dict(nm=nm,kind=['calculation','experiment'][j],threshold=cutoff,
                      angle=-90+15*i,x=float(ii.mean()+col+left),y=pos,r=dist.max(),mid=y,scale=half,
                      cd=(y-pos)/half))
    write(rows,'mo_s20.csv')

def fig4(path):
    from PIL import Image
    # Mapping from axis ticks drawn in vector coordinates over the image.
    # No optical calibration is assigned. The ordinate extrema among red
    # and blue pixels test the isolated +60 and -60 branches in the central band.
    a=np.array(Image.open(source(path,'jpg')),int)
    assert a.shape==(1186,1939,3)
    rows=[]
    for lab,x0,dx,mid,dy in [('C',640.80,1.1052,927.20,219.66),('D',1382.92,1.1109,923.55,218.76)]:
        for nm in range(570,711,5):
            x=round(x0+(nm-500)*dx)
            for rad,col in ((1,52),(2,32),(1,70)):
                b=a[:,x-rad:x+rad+1]
                for sign in [1,-1]:
                    z=sign*(b[:,:,0]-b[:,:,2])
                    t=np.where(z.max(1)>=col)[0]
                    t=t[(t>mid-dy*1.07)&(t<mid+dy*1.07)]
                    t=t[(mid-t)*sign>dy*.2]
                    assert len(t)>0
                    groups=np.split(t,np.nonzero(np.diff(t)>3)[0]+1)
                    labels=groups if sign==1 else groups[::-1]
                    group=next(q for q in labels if len(q)>1)
                    yp=(group[0]+group[-1])/2
                    rows.append(dict(panel=lab,nm=nm,angle=60*sign,x=x,radius=rad,threshold=col,
                        top=group[0],bottom=group[-1],zero=mid,scale=dy,cd=(mid-yp)/dy,
                        lo=(mid-group[-1]-4)/dy,hi=(mid-group[0]+4)/dy))
    write(rows,'mo_fig4.csv')
if __name__=='__main__':
    if '--zip' in sys.argv:extract(sys.argv[sys.argv.index('--zip')+1])
    if '--main' in sys.argv:fig4(sys.argv[sys.argv.index('--main')+1])
    if '--points' in sys.argv:s20(sys.argv[sys.argv.index('--points')+1])

