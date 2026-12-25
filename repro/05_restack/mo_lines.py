"""Twist spectra, Zhang et al. supplementary Fig. S20b,c.
Integer bounds from flat colours. No assignment based on the expected curve.
Each retained point requires at least three vertically consecutive exact pixels.
"""
from moo_data import *
COLS={45:(221,44,44),60:(227,84,84),30:(233,123,123),75:(239,164,164),15:(245,204,204),0:(252,244,244),
  -45:(85,108,187),-60:(109,129,196),-30:(133,150,205),-75:(158,171,215),-15:(182,192,224),-90:(207,213,234)}
GRID=np.arange(455,700,5)
def measure(src):
    from PIL import Image
    a=np.asarray(Image.open(source(src,'png')).convert('RGB'),int)
    assert a.shape==(4269,4236,3)
    rgb=a@np.array([65536,256,1])
    rows=[]
    for lab,y0,y1 in [('calculation',1537.5,2438.5),('experiment',2780.5,3681.5)]:
        m0=int(y0)+6
        for w in GRID:
            x=round(269.5+(w-450)*1119./250.)
            for ang,col in sorted(COLS.items()):
                pix=rgb[m0:int(y1)-5,x-3:x+4]==int(np.array(col)@[65536,256,1])
                ranges=[]
                for j,b in enumerate(pix.T):
                    r=np.diff(np.r_[False,b,False].astype(int))
                    for i,k in zip(np.flatnonzero(r>0),np.flatnonzero(r<0)):
                        if k-i>=3:ranges.append((j-3,int(i+m0),int(k-1+m0)))
                for radius,pad in [(0,3),(2,4),(3,6)]:
                    u=[q for q in ranges if abs(q[0])<=radius]
                    ok=len(u)>0 and max(t[2] for t in u)-min(t[1] for t in u)<=24
                    lo=hi=y=top=bottom=''
                    if ok:
                        top=min(t[1] for t in u);bottom=max(t[2] for t in u)
                        val=lambda n: 1.-(n-y0)*2./(y1-y0)
                        y=val((top+bottom)*.5)
                        lo=val(bottom+pad);hi=val(top-pad)
                    rows.append(dict(kind=lab,nm=w,angle=ang,col=','.join(map(str,col)),x=x,
                              radius=radius,pad=pad,runs=len(u),top=top,bottom=bottom,cd=y,lo=lo,hi=hi))
    write(rows,'mo_s20_spectra.csv')

def spectra():
    return list(csv.DictReader((LOCAL/'mo_s20_spectra.csv').open()))
def pairs():
    return list(csv.DictReader((LOCAL/'mo_s20.csv').open()))
if __name__=='__main__':
    if '--source' in sys.argv:measure(sys.argv[sys.argv.index('--source')+1])
