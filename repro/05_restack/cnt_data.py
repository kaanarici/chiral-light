"""Doumani et al. Nature Communications 14, 7380 (2023),
https://doi.org/10.1038/s41467-023-43199-x . No workbook code executed.
Data in the original source workbook, selected numeric cells only.
"""
from pathlib import Path
import hashlib,zipfile,sys
from xml.etree import ElementTree as ET
import numpy as np
BASE=Path(__file__).resolve().parent
OUT=BASE/'results'
SRC=BASE/'inputs/cnt.npz'
SHA='168dcd160e49443211c4a8c7c89a1004cbd691e076de94a3ebcd935ffa1f69dc'
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC10651894.1/41467_2023_43199_MOESM6_ESM.xlsx'
SELECT={'c2':'Fig.2a','c3':'Fig.2b','pair':'Fig.2c','a':'Fig. 3a','cd':'Fig. 3b',
        'loss':'Fig. 3c','eps':'Fig. 3d','angle':'Fig. 3e'}

def extract(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==SHA
    data={}
    with zipfile.ZipFile(path) as z:
        def xml(q):return ET.fromstring(z.read('xl/'+q+'.xml'))
        names=[v.get('name') for v in xml('workbook').find('{*}sheets')]
        strings=[''.join(v.itertext()) for v in xml('sharedStrings')]
        for key,tab in SELECT.items():
            cells={}
            header={}
            s=xml('worksheets/sheet'+str(names.index(tab)+1))
            for c in s.findall('.//{*}c'):
                v=c.find('{*}v')
                if v is None or not v.text:continue
                address=c.get('r')
                i=int(address[1:]);j=ord(address[0])-65
                if i==1:header[j]=strings[int(v.text)] if c.get('t')=='s' else v.text
                else:
                    assert c.get('t') in ('n',None),(key,address,c.get('t'))
                    cells[i-2,j]=float(v.text)
            n,k=np.max(list(cells),axis=0)+1
            m=np.full((n,k),np.nan)
            for ix,v in cells.items():m[ix]=v
            assert len(header)==k
            data[key]=m
    return data

def load():
    with np.load(SRC,allow_pickle=False) as f:
        return {k:f[k] for k in SELECT}

if __name__=='__main__':
    if '--source' in sys.argv:
        v=extract(sys.argv[sys.argv.index('--source')+1])
        if SRC.exists():
            old=load()
            for k,a in v.items():assert np.array_equal(a,old[k],equal_nan=True)
        else:np.savez_compressed(SRC,**v)

