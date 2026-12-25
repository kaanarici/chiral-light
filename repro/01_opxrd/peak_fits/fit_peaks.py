#!/usr/bin/env python3
"""Peak-shape fits of HKUST-B and the doublet screen. Run python3 -B repro/01_opxrd/peak_fits/fit_peaks.py from the release folder.
Only NumPy, SciPy and Matplotlib are required. No sibling scripts, network, saved
predictions or reference CSVs. --archive external/opxrd.zip reads original JSON
for ten of the eleven subsets, all except INT (required unless local extracts are present).
"""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT.parents[2] / "external" / "opxrd-rebuilt"
DATA = ROOT.parent / "data"
sys.dont_write_bytecode = True
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
os.environ.update(MPLCONFIGDIR=str(OUTPUT/".mpl"), XDG_CACHE_HOME=str(OUTPUT/".cache"),
                  TMPDIR=str(ROOT), MPLBACKEND="Agg")

import argparse
import hashlib
import io
import json
import math
import re
import struct
import zipfile
import zlib
from collections import Counter, defaultdict
from contextlib import closing
from itertools import groupby

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks

A, B, HK = "LBNL-A", "LBNL-B", "HKUST-B"
EXTRA = {"CNRS", "LBNL-C"}
KA1, KA2, BEAM, TOL = 1.54056, 1.54439, 1.23984, 1e-12
CANDIDATES = BEAM, KA1, (2*KA1 + KA2)/3, KA2
XY_HASH = "9a0ad5ae821f8e268dc4a9049add448c16719fa7adc7778e62f41099c83279d7"
INPUTS = {
    "central.tail": "92effda0f0f5d03cfe306994426c1e1344610d199ffb82ba736729546c1e50d3",
    "HKUST-B.range": "216634dc974d023603ed633008b46154d3f196c9129f7d35764683a1b0ba8092",
    "LBNL-A.range": "23045114af0f538748759cce5a17905d4d8b8152486bfe881dff176ae45af571",
    "selected.zip": "8e56518a101a24fe0445cc673fb403a82fdfc3a2d2c25b817e67e41c3036eebb",
    "extra_xy.zlib": "8894fba4e229491950fb454252fa2ae5046e24375b19f5e11ac441277d6438f1",
}


def file_hash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sha(b):
    return hashlib.sha256(b).hexdigest()


# Paper reader and reference decisions, kept independent of doublet inference.
class Tail(io.BytesIO):
    """Expose the original ZIP64 offsets while holding only the central directory and tail."""

    def __init__(self, data):
        super().__init__(data)
        self.delta = struct.unpack_from("<Q", data, -34)[0] + 98 - len(data)

    def tell(self):
        return super().tell() + self.delta

    def seek(self, pos, whence=0):
        super().seek(pos if whence else pos - self.delta, whence)
        return self.tell()


def subset(name):
    return name.split("/")[-2]


def indices(name):
    return tuple(map(int, re.findall(r"\d+", name.split("/")[-1])))


class Archive:
    def __init__(self, path):
        if path:
            with path.open("rb") as fp:
                fp.seek(-16_000_000, 2)
                tail = fp.read()
        else:
            tail = (DATA / "central.tail").read_bytes()
        require(
            sha(tail) == "92effda0f0f5d03cfe306994426c1e1344610d199ffb82ba736729546c1e50d3",
            "central directory mismatch",
        )
        with zipfile.ZipFile(Tail(tail)) as z:
            entries = [i for i in z.infolist() if not i.is_dir()]
        self.index = {i.filename: i for i in entries}
        require(
            len(entries) == len(self.index) and all(n.endswith(".json") for n in self.index),
            "archive entries",
        )
        self.sizes = Counter(subset(n) for n in self.index)
        self.z = zipfile.ZipFile(path or DATA / "selected.zip")
        self.ranges = {}
        if path:
            require(
                len(self.z.namelist()) == len(set(self.z.namelist()))
                and {i.filename for i in self.z.infolist() if not i.is_dir()} == self.index.keys(),
                "different archive",
            )
        else:
            for s in (A, "HKUST-B"):
                files = [i for i in entries if subset(i.filename) == s]
                start = min(i.header_offset for i in files)
                p = DATA / (s + ".range")
                require(
                    p.stat().st_size == max(i._end_offset for i in files) - start,
                    "incomplete " + s,
                )
                self.ranges[s] = start, p.open("rb")

        self.extra = None if path else (DATA/"extra_xy.zlib").open("rb")

    def read(self, name):
        it = self.index[name]
        if subset(name) in self.ranges:
            start, fp = self.ranges[subset(name)]
            fp.seek(it.header_offset - start)
            head = fp.read(30)
            n, e = struct.unpack_from("<HH", head, 26)
            require(
                head[:4] == b"PK\x03\x04" and fp.read(n).decode() == name and it.compress_type == 8,
                name,
            )
            fp.seek(e, 1)
            raw = zlib.decompress(fp.read(it.compress_size), -15)
            if name in self.z.NameToInfo:
                require(self.z.read(name) == raw, "separate endpoint mismatch " + name)
        else:
            raw = self.z.read(name)
        require(
            zlib.crc32(raw) == it.CRC and len(raw) == it.file_size,
            "archive CRC or size mismatch " + name,
        )
        return raw

    def close(self):
        self.z.close()
        if self.extra:
            self.extra.close()
        for _, fp in self.ranges.values():
            fp.close()


def decode(b):
    d = json.loads(b)
    x, y = (np.asarray(d[k], dtype="<f8") for k in ("two_theta_values", "intensities"))
    require(
        x.ndim == 1
        and len(x) > 0
        and x.shape == y.shape
        and np.isfinite(x).all()
        and np.isfinite(y).all(),
        "invalid arrays",
    )
    return x, y, json.loads(d["label"]), json.loads(d["metadata"])


def pair(label):
    d = json.loads(label["xray_info"])
    return tuple(
        None if d[k] is None else float(d[k]) for k in ("primary_wavelength", "secondary_wavelength")
    )


def q_grid(x, lam):
    q = 4 * np.pi * np.sin(np.deg2rad(x / 2)) / lam
    return float(np.max(abs(q - np.round(q, 6))))


def axis_test(x):
    errors = [q_grid(x, lam) for lam in CANDIDATES]
    hits = [l for l, e in zip(CANDIDATES, errors) if e < TOL]
    angular = bool(np.max(abs(np.diff(x) - 0.02)) < TOL)
    if hits == [KA2] and not angular:
        return "Cu", errors
    if not hits and angular:
        return "angular", errors
    return "review", errors


def peak_test(x, y, closed=True):
    pk, pr = find_peaks(y, prominence=0)
    p = x[pk]
    scale = np.std(np.diff(y)) / math.sqrt(2)
    h = pr["prominences"] / max(scale, 1e-12)

    def best(lo, hi):
        mask = (p >= lo) & (p <= hi) if closed else (p > lo) & (p < hi)
        if not mask.any():
            return None, 0.0
        j = np.where(mask, h, -1).argmax()
        return float(p[j]), float(h[j])

    cu, hc = best(13.85, 15.1)
    native, hn = best(11.1, 12.2)
    result = "Cu" if hc > 5 and hc > 3 * hn else "10keV" if hn > 5 and hn > 3 * hc else "unresolved"
    return {
        "peak": result,
        "cu_angle": cu,
        "cu_score": hc,
        "native_angle": native,
        "native_score": hn,
    }


# Angles in degrees, wavelength in Å and size in nm.
LINES={'Cr':(2.28975,2.29365),'Fe':(1.93608,1.94002),'Co':(1.78900,1.79289),
       'Cu':(1.54059,1.54441),'Mo':(.70932,.71361),'Ag':(.55942,.56381)}
NAMES=list(LINES)
EPS=np.array([b/a-1 for a,b in LINES.values()])
MONO=1.239841984
R=np.pi/360


def separation(x,eps,zero=0.):
    t=(x-zero)*R
    return (np.arcsin(np.sin(t)*(1+eps))-t)/R


def peaks(x,y):
    """Strong lines in one increasing segment. Robust second difference noise proxy."""
    if len(y)<9 or np.ptp(y)==0: return np.empty((0,6))
    noise=max(np.median(np.abs(np.diff(y,n=2)))/1.652,1.e-9*np.ptp(y))
    k,p=find_peaks(y,prominence=max(4.5*noise,.011*np.ptp(y)),width=(1.35,None))
    i=np.arange(len(x))
    left=x[k]-np.interp(p['left_ips'],i,x)
    right=np.interp(p['right_ips'],i,x)-x[k]
    step=.5*(x[k+1]-x[k-1])
    offset=.5*(y[k+1]-y[k-1])/(2*y[k]-y[k+1]-y[k-1]+noise*1e-6)
    return np.column_stack((x[k]+step*offset,p['prominences'],2*np.minimum(left,right),
                            p['prominences']/noise,step,k))

def windows(x,y,p,limit=12):
    """Nonmaximum suppression, ranked by resolving power times the square root of signal to noise, with likely
    lower-angle partners moved ahead. Dense windows are subsampled."""
    p=p[(p[:,0]>8)&(p[:,0]<155)&(p[:,2]>0)]
    if not len(p): return []
    resolving=separation(p[:,0],EPS[-1])/p[:,2]
    # Local pairs can have inverted intensities. Move the smaller-angle
    # member ahead only when the spacing and widths are physically compatible.
    priority=p[:,3]**.5*resolving
    for i in range(len(p)-1):
        a,h,w=p[i,:3]
        b,h2,w2=p[i+1,:3]
        if .23<h2/h<2.65 and .5<w2/w<2 and .75*w<b-a and abs(separation(a,EPS)-(b-a)).min()<.38*w:
            priority[i]=max(priority[i],1.05*priority[i+1])
    ids=np.argsort(-priority)
    out=[]
    for i in ids:
        a,h,w,snr,step,k=p[i]
        if not 8<a<155 or snr<8 or w<1.85*step or resolving[i]<.50: continue
        if any(abs(a-b[1])<max(2*w,2*b[2],1.15*separation(a,EPS[-1])) for b in out):continue
        l,r=x.searchsorted([a-2.8*w,a+separation(a,.0085)+2.8*w])
        if l==0 or r==len(x) or r-l<11:continue
        # Keep all points across narrow peaks, limit work on densely sampled scans.
        stride=max(1,int(min(w/step/6,(r-l)/90)))
        t=(x[l:r:stride]-a)/w
        z=(y[l:r:stride]-y[int(k)])/h+1
        if z.max()>2.8 or z.min() < -1.5: continue
        out.append((min(snr,80)**.5*resolving[i],a,w,t,z,snr))
        if len(out)>=limit:break
    return out

def select(pool,n=24):
    """Cap recurrence of a line in a run. Repeated frames are not independent peaks."""
    take=[]
    for row in sorted(pool,key=lambda b:-b[0]):
        if all(abs(row[1]-b[1])>max(.35,row[2],b[2]) for b in take):
            take.append(row)
            if len(take)==n:break
    return take


def _pv(t,eta):
    u=t*t
    g=np.exp(-2.77258872224*u)
    l=1/(1+4*u)
    return (1-eta)*g+eta*l,t*((1-eta)*5.54517744448*g+8*eta*l*l),l-g

def _fit(t,y,mask,delta,seed=None,free=False):
    """Batched damped Gauss-Newton fits. Separate local background, center, width,
    amplitude, Lorentz fraction and ratio per line. Optionally refine splitting."""
    mono=delta==0
    n=len(delta)
    param=np.zeros((n,7+int(free)))
    param[:,[2,4,5,6]]=[1,1,.3,.5]
    param[:,3]=np.where(delta<1,-delta/3,0)
    param[mono,6]=0.
    if seed is not None: param[:,:7]=seed
    if free:param[:,7]=delta
    def evaluate(p,jac=False):
        c,m,h,b,w,eta,r=p[:,:7].T[:,:,None]
        d=p[:,7,None] if free else delta[:,None]
        v=(t-b)/w
        v2=v-d/w
        g,dg,lg=_pv(v,eta)
        k,dk,lk=_pv(v2,eta)
        res=(y-c-m*t-h*(g+r*k))*mask
        if not jac:return np.sum(res*res,axis=1)
        J=[mask,t*mask,(g+r*k)*mask,h/w*(dg+r*dk)*mask,
           h/w*(dg*v+r*dk*v2)*mask,h*(lg+r*lk)*mask,h*k*mask*(~mono[:,None])]
        if free:J.append(h*r*dk/w*mask)
        return np.stack(J,axis=1),res
    loss=evaluate(param)
    damping=np.full(n,.02)
    lo=np.array([-2,-.3,.15,-.85,.42,0,.12])
    hi=np.array([1,.3,2.5,.7,2.2,1,2.65])
    for _ in range(10 if not free else 7):
        J,res=evaluate(param,True)
        mat=J@J.transpose(0,2,1)
        idx=np.arange(mat.shape[1])
        mat[:,idx,idx]+=damping[:,None]*(mat[:,idx,idx]+.01)
        change=np.linalg.solve(mat,J@res[:,:,None])[:,:,0]
        trial=param+change
        trial[:,:7]=np.clip(trial[:,:7],lo,hi)
        trial[mono,6]=0
        if free:trial[:,7]=np.clip(trial[:,7],.8*delta,1.2*delta)
        new=evaluate(trial)
        good=new<loss
        param[good]=trial[good]
        loss=np.minimum(loss,new)
        damping=np.where(good,np.maximum(damping*.3,1e-6),damping*5)
    return loss,param

def fit_lines(rows):
    """Columns: angle, width, fitted epsilon, fitted ratio, six model gains, residual."""
    if not rows:return np.empty((0,11))
    if len(rows)>96:
        return np.vstack([fit_lines(rows[i:i+96]) for i in range(0,len(rows),96)])
    a,w=np.array([(z[1],z[2]) for z in rows]).T
    n=len(a)
    t,y,mask=np.zeros((3,n,max(len(z[3]) for z in rows)))
    for i,(_,_,_,xx,yy,_) in enumerate(rows):
        t[i,:len(xx)]=xx
        y[i,:len(xx)]=yy
        mask[i,:len(xx)]=1
    delta=separation(a[:,None],np.r_[0.,EPS][None,:])/w[:,None]
    loss,p=_fit(*(v.repeat(7,axis=0) for v in (t,y,mask)),delta.ravel())
    loss=loss.reshape(n,7)
    p=p.reshape(n,7,7)
    # Compare residuals to total fitted line energy. Require a clean profile,
    # a meaningful improvement on the single line, and resolvable separation.
    energy=((y-y.mean(axis=1,where=mask>0)[:,None])**2*mask).sum(axis=1).clip(1e-9)
    resid=loss[:,1:]/energy[:,None]
    gain=np.log((loss[:,:1]+.0005*energy[:,None])/(loss[:,1:]+.0005*energy[:,None]))
    gain*=np.clip((.13-resid)/.09,0,1)*np.clip((delta[:,1:]/p[:,1:,4]-.38)/.45,0,1)
    gain=np.where(p[:,1:,6]>.15,gain,0)
    i=np.arange(n)
    best=np.argmax(gain,axis=1)+1
    _,q=_fit(t,y,mask,delta[i,best],p[i,best],True)
    x1=a+w*q[:,3]
    eps=np.sin((x1+w*q[:,7])*R)/np.sin(x1*R)-1
    return np.column_stack((x1,w*q[:,4],eps,q[:,6],gain,resid[i,best-1]))

def classify(f):
    # Soft votes penalize competing templates, with bounded per-line leverage.
    g=f[:,4:10]
    top=g.max(axis=1,initial=0)
    scores=np.sum(np.minimum(np.maximum(g-.18,0),2)*np.exp(2*(g-top[:,None])),axis=0)
    best=int(scores.argmax())
    use=(g[:,best]>.42)&(g[:,best]>=top-.12)
    n=int(use.sum())
    span=float(np.ptp(f[use,0])) if n else 0.
    score=float(scores[best])
    margin=score-np.partition(scores,-2)[-2]
    detected=score>=2. and n>=3 and span>=4
    metal=NAMES[best] if detected and margin>=.15 and margin>=.04*score else None
    ratio=float(np.median(f[use,3])) if n>=3 else None
    return dict(windows=len(f),score=score,cu_score=float(scores[3]),support=n,span=span,
                doublet=bool(detected),metal=metal,lambda1=LINES[metal][0] if metal else None,
                epsilon=float(np.median(f[use,2])) if n>=3 else None,ratio=ratio,
                ratio_flag=ratio is not None and detected and not .35<=ratio<=.7)

def infer(x,y):
    return classify(fit_lines(select(windows(x,y,peaks(x,y)))))


SHELLS=np.sqrt([1,2,3,4,5,6,8,9])
LADDER_WAVES=np.array([LINES["Cu"][0], MONO])
def ladder(pos,shells=SHELLS):
    """Conditional pseudocubic screen, not an absolute calibration. Seed h100
    and one of the strong h200/210/220 lines. Require at least three further matching reflections beyond the two seeds."""
    if len(pos)<5:return np.zeros((2,3))
    pos=np.sort(pos)
    p=pos[(pos>=10.2)&(pos<=16.95)]
    if not len(p):return np.zeros((2,3))
    a,b,k=np.meshgrid(p,pos[(pos>=20)&(pos<=49)],shells[[3,4,6]],indexing='ij')
    a,b,k=a.ravel(),b.ravel(),k.ravel()
    # Exact sin((b-z)/2) = k sin((a-z)/2)
    z=np.arctan((np.sin(b*R)-k*np.sin(a*R))/(np.cos(b*R)-k*np.cos(a*R)))/R
    keep=abs(z)<=.55
    if not keep.any():return np.zeros((2,3))
    z=z[keep]
    s=np.sin((a[keep]-z)*R)
    model=np.arcsin(s[:,None]*shells)/R+z[:,None]
    j=pos.searchsorted(model)
    d0=pos[np.maximum(j-1,0)]-model
    d1=pos[np.minimum(j,len(pos)-1)]-model
    e=np.where(abs(d0)<abs(d1),d0,d1)
    hit=abs(e)<.235
    count=hit.sum(1)
    valid=(count>=5)&(hit[:,[0,3,4,6]].sum(1)>=3)
    out=np.zeros((2,3))
    for i,lam in enumerate(LADDER_WAVES):
        edge=lam/(2*s)
        ok=valid&(edge>=5.45)&(edge<=6.55)
        if not ok.any():continue
        # refine scale and constant shift by one linearized LS step on inliers
        best=np.argmax(ok*(count-np.sum(e**2*hit,axis=1)))
        q=hit[best]
        slope=np.tan((model[best,q]-z[best])*R)/R
        err=e[best,q]
        change=np.dot(slope-slope.mean(),err)/np.sum((slope-slope.mean())**2)
        out[i]=[count[best],z[best]+err.mean()-change*slope.mean(),edge[best]*np.exp(-change)]
    return out

def call(cu,mono,n):
    if max(cu,mono)<.1*n or max(cu,mono)<3*min(cu,mono):return None
    return 'Cu' if cu>mono else '10keV'


SIZES=[12,25,50,100,200,500]
ANGLES=[35,50,70,95,125]
WIDTHS=[.045,.09,.16,.26,.4,.65]
REPS=16
SEED=870341

def synth(m,high,size,g,ratio=.50,width=.055,step=.012,zero=None,crowd=False,skew=0):
    """Random reflection list, no assumed indexing. Positions generated by d, not
    the fit's separation formula. Vary profile shape, texture and background."""
    l,l2=LINES.get(m,(MONO,MONO))
    if zero is None:zero=g.uniform(-.18,.18)
    x=np.arange(6,high,step)
    y=g.uniform(45,240)+g.uniform(.1,2.)*x+g.uniform(30,230)*np.exp(-((x-25)/12)**2)
    # random density and missing reflections. 1 candidate per ~4 degrees
    a=np.arange(10,high-1.3,4.)+g.uniform(-1.2,1.2,len(np.arange(10,high-1.3,4.)))
    a=a[g.random(len(a))>.1]
    if crowd:a=np.r_[a,g.uniform(8,high,int(high*.65))]
    ds=l/(2*np.sin(np.deg2rad(a/2)))
    for d in ds:
        h=g.uniform(400,5500)
        eta=g.uniform(.15,.65)
        for wave,weight in ((l,1.),(l2,ratio if m!='mono' else 0.)):
            if not weight:continue
            pos=2*np.rad2deg(np.arcsin(wave/(2*d)))
            t=np.radians(pos/2)
            # Gaussian resolution plus size contribution combined in quadrature.
            w=np.sqrt(width**2+(.048*np.tan(t))**2+(.9*wave*18/(np.pi*size*np.cos(t)))**2)
            i,j=x.searchsorted([pos+zero-14*w,pos+zero+14*w])
            u=(x[i:j]-zero-pos)/w
            u/=1+skew*(u>0)
            y[i:j]+=weight*h*(eta/(1+4*u*u)+(1-eta)*np.exp(-4*np.log(2)*u*u))
    return x,g.poisson(y).astype(float)


# HKUST-B. Keep the original admission rule, then estimate the height ratio
# separately. Peak selection and acceptance use the entire pattern, including the
# alternate samples left out of the fit.
def matched(x, y, lines):
    if not np.all(np.diff(x) > 0) or y.max() <= 0:
        return []
    y = y/y.max()*100
    out = []
    for a, w, *_ in lines:
        if not 15 <= a <= 150 or w <= 0:
            continue
        sep = .00248*np.tan(a*R)/R
        i, j = x.searchsorted([a-1.75*w, a+sep+1.75*w])
        if not 24 <= j-i <= 400 or w > sep:
            continue
        xx, yy = x[i:j], y[i:j]
        if yy.max() < 1:
            continue

        def residual(params):
            b, h, width, d, *free = params
            ratio = free[0] if free else .5
            s = -4*np.log(2)/width**2
            return h*(np.exp(s*(xx-b)**2)+ratio*np.exp(s*(xx-b-d)**2))-yy

        sol = least_squares(lambda t: residual(t)[::2], [a, yy.max(), w, sep], max_nfev=20)
        b, h, width, d = sol.x
        eps = np.sin((b+d)*R)/np.sin(b*R)-1
        err = np.max(abs(residual(sol.x)[1::2]))
        if (sol.success and .0024 < eps < .0026 and abs(b-a) < .4*w
                and .5*w < width < 1.5*w and err < .002):
            free = least_squares(residual, [b, h, width, d, .4], max_nfev=40)
            require(free.success, "free-height refit failed")
            out.append(dict(centre=b, height=h, width=width, separation=d, epsilon=eps,
                            check_error=err, free_ratio=free.x[-1], start=int(i), stop=int(j)))
    return out


def caglioti(accepted):
    t = np.tan([z["centre"]*R for z in accepted])
    w = np.array([z["width"] for z in accepted])
    coefs = np.polyfit(t, w**2, 2)
    dev = np.abs(np.sqrt(np.polyval(coefs, t))/w-1)
    return dict(UVW=coefs.tolist(), max_relative_error=float(dev.max()))


def baseline(x, y):
    require(y.min() >= 0 and y.max() > 0, "HKUST-B intensity range")
    rising = np.diff(x) > 0
    intact = rising[1:] & rising[:-1]
    d2 = abs(np.diff(y, 2))
    floor = (y == 0)
    interior = floor[:-2] & floor[1:-1] & floor[2:] & intact
    # The decile and lower half are sensitivities to the lower-quartile choice.
    q = np.percentile(y, [10, 25, 50])
    rough = [float(np.median(d2[intact & (y[1:-1] <= t)])/y.max()) for t in q]
    return dict(points=len(x), resets=int((~rising).sum()), zeros=int(floor.sum()),
                zero_share=float(floor.mean()), zero_triplet=bool(interior.any()),
                normalized=bool(y.max() == 100 and abs(y*1000-np.rint(y*1000)).max() < 1e-6),
                roughness=rough[1], roughness_q10=rough[0], roughness_q50=rough[2])


def hk_record(name, x, y, label, meta, f):
    require(label["is_simulated"] is False and pair(label) == (KA2, KA1)
            and meta["original_file_format"] is None, name + " label or format")
    row = baseline(x, y)
    hits = matched(x, y, f)
    row.update(member=name, xy_sha256=sha(x.tobytes()+y.tobytes()), matches=len(hits),
               windows=hits, width_fit=caglioti(hits) if len(hits) >= 4 else None)
    return row


def group_stats(rows):
    def count(test):
        return sum(bool(test(r)) for r in rows)
    shares = [r["zero_share"] for r in rows]
    return dict(n=len(rows), normalized=count(lambda r: r["normalized"]),
                zero_Q10=count(lambda r: r["roughness_q10"] == 0),
                zero_Q25=count(lambda r: r["roughness"] == 0),
                zero_Q50=count(lambda r: r["roughness_q50"] == 0),
                any_zero=count(lambda r: r["zeros"] > 0),
                zero_triplet=count(lambda r: r["zero_triplet"]),
                over_1pct=count(lambda r: r["zero_share"] > .01),
                over_30pct=count(lambda r: r["zero_share"] > .30),
                median_zero_share=float(np.median(shares)),
                zero_share_range=[min(shares), max(shares)],
                roughness_range=[min(r["roughness"] for r in rows), max(r["roughness"] for r in rows)])


def hk_summary(rows):
    rows.sort(key=lambda r: indices(r["member"]))
    require([indices(r["member"])[0] for r in rows] == list(range(499))
            and len({r["xy_sha256"] for r in rows}) == len(rows), "HKUST-B census")
    groups = defaultdict(list)
    for r in rows:
        if r["resets"]:
            key = "angle_resets"
        elif r["matches"] >= 3:
            key = "three_plus"
        elif r["matches"]:
            key = "one_two"
        else:
            key = "none_normalized" if r["normalized"] else "none_other"
        groups[key].append(r)
    aggregate = dict(all=rows, other_increasing=[r for r in rows if not r["resets"] and r["matches"] < 3],
                     normalized=[r for r in rows if r["normalized"]],
                     other_scale=[r for r in rows if not r["normalized"]])
    hits = [w for r in groups["three_plus"] for w in r["windows"]]
    dev = [r["width_fit"]["max_relative_error"] for r in rows if r["width_fit"]]
    return dict(is_simulated_false=len(rows), one_or_more=sum(r["matches"] > 0 for r in rows),
                partition={k:group_stats(v) for k,v in groups.items()},
                totals={k:group_stats(v) for k,v in aggregate.items()},
                flagged_windows=len(hits), fit_scans=len(dev), median_max_width_error=np.median(dev),
                max_check_error=max(w["check_error"] for w in hits),
                free_ratio_min_median_max=np.percentile([w["free_ratio"] for w in hits], [0,50,100]).tolist(),
                median_epsilon=np.median([w["epsilon"] for w in hits]),
                hit_histogram=dict(sorted(Counter(r["matches"] for r in rows if not r["resets"]).items())),
                records=rows)


# Search two illustrative oxide templates, not asserted substrate identities.
# Score the largest count within 0.12 degrees over a common wavelength and
# zero search. Compare with random sets using the same endpoints and search.
TEMPLATES = {"SnO2_like": [3.35, 2.64, 2.37, 1.76, 1.68, 1.59, 1.50, 1.42],
             "ITO_like": [4.13, 2.92, 2.53, 2.15, 1.79, 1.53, 1.46, 1.26]}


def substrate_search(medians):
    rng = np.random.default_rng(4703)
    waves = np.linspace(.95, 1.85, 181)
    zeros = np.linspace(-.6, .6, 61)
    # Evaluate on a 0.01 degree lookup grid, extending beyond the detector.
    tests = {}
    for name, ds in TEMPLATES.items():
        sets = [ds]
        while len(sets) < 200:
            d = np.sort(np.r_[ds[0], rng.uniform(ds[-1], ds[0], 6), ds[-1]])[::-1]
            if np.min(-np.diff(d)) >= .08:
                sets.append(d)
        pred = np.arcsin(waves[None, :, None]/(2*np.array(sets)[:, None, :]))/R
        require(np.diff(pred, axis=-1).min() > .25, "one peak could count twice")
        tests[name] = np.rint(100*pred).astype(int)

    def test(positions, pred):
        near = np.zeros(10001, dtype=np.uint8)
        for x in positions:
            at = round(100*x)
            near[at-12:at+13] = 1
        scores = np.zeros(len(pred), dtype=int)
        for z in np.rint(100*zeros).astype(int):
            best = near[pred+z].sum(2, dtype=np.int16).max(1)
            scores = np.maximum(scores, best)
        return dict(lines=int(scores[0]), null_95=float(np.percentile(scores[1:], 95)),
                    null_at_least=int((scores[1:] >= scores[0]).sum()), decoys=len(scores)-1)

    out = {}
    for key, (x, y) in medians.items():
        pk, attr = find_peaks(y, prominence=.005*np.ptp(y))
        pos = x[pk[np.argsort(-attr["prominences"])[:20]]]
        out[key] = dict(peaks=pos.tolist(), tests={k:test(pos, t) for k,t in tests.items()})
    for k, d in TEMPLATES.items():
        plant = np.arcsin(1.24/(2*np.array(d)))/R + .18
        control = test(plant, tests[k])
        require(control["lines"] == len(d) and control["lines"] > control["null_95"], "anchor control")
        out["planted_"+k] = control
    return out


def simulations():
    # Advance the frozen RNG through earlier cells without fitting unrelated
    # metals. Only the reported 70-degree Cu cells enter this supplement.
    rng = np.random.default_rng(SEED)
    report = {}
    for kind, levels in [("size_nm", SIZES), ("floor_deg", WIDTHS)]:
        cells = []
        for metal in NAMES+["mono"]:
            for high in ANGLES:
                for level in levels:
                    size, width = (level, .055) if kind == "size_nm" else (1.e9, level)
                    calls = []
                    for _ in range(REPS):
                        x, y = synth(metal, high, size, rng, width=width)
                        if high == 70 and metal == "Cu":
                            calls.append(infer(x,y)["metal"])
                    if calls:
                        cells.append(dict(level=level, cu=calls.count("Cu"), calls=calls))
                if kind == "floor_deg" and metal == "Cu" and high == 70:
                    break
            if kind == "floor_deg" and metal == "Cu":
                break
        limit = min if kind == "size_nm" else max
        report[kind] = dict(cells=cells, boundary90=limit(c["level"] for c in cells if c["cu"] >= .9*REPS))
    # Same random reflection list per replicate across steps. Poisson draws
    # differ because the sampling grid changes.
    sampling = []
    for step in (.012, .068, .14):
        trials = [infer(*synth("Cu", 70, 200, np.random.default_rng(SEED+100+j), step=step))
                  for j in range(REPS)]
        sampling.append(dict(step=step, doublets=sum(t["doublet"] for t in trials),
                             cu=sum(t["metal"] == "Cu" for t in trials), calls=[t["metal"] for t in trials]))
    return dict(seed=SEED, n=REPS, sampling=sampling, **report)
def classify_run(frames, fmt, source):
    ids, xx, yy = zip(*sorted(frames, key=lambda f:f[0]))
    require(list(ids) == list(range(len(ids))), "non-contiguous frames")
    x = xx[0]
    require(all(t.tobytes() == x.tobytes() for t in xx) and np.all(np.diff(x) > 0),
            "within-run grid drift")
    grid, errors = axis_test(x)
    require((grid, fmt) in {("Cu","csv (.csv)"), ("angular","column_dat (.dat)")},
            "axis/format disagreement")
    n = 5 if source == A else 50
    require(len({sha(y) for y in yy[-n:]}) == n, "duplicate endpoint")
    peak = peak_test(x, np.mean(yy[-n:], axis=0))
    require(peak["peak"] == "unresolved" or (peak["peak"] == "Cu") == (grid == "Cu"),
            "endpoint contradiction")
    return dict(grid_sha256=sha(x), file_format=fmt, n=len(yy), median_step=float(np.median(np.diff(x))),
                xmin=x[0], xmax=x[-1], bins=len(x), q_residual=errors,
                reference="Cu" if grid == "Cu" else peak["peak"], endpoint=peak)


def proposals(frames, lattice=False):
    pool = []
    counts = np.zeros(2, dtype=int)
    for _, x, y in frames:
        cuts = np.flatnonzero(np.diff(x) <= 0)+1
        for i, j in zip([0, *cuts], [*cuts, len(x)]):
            p = peaks(x[i:j], y[i:j])
            if len(p):
                pool.extend(windows(x[i:j], y[i:j], p))
                if lattice:
                    counts += ladder(p[np.argsort(-p[:,1])[:20], 0])[:,0] > 0
    f = fit_lines(select(pool))
    d = classify(f)
    if lattice:
        cu, mono = map(int, counts)
        d.update(cu_frames=cu, native_frames=mono, axis_score=(cu-mono)/len(frames),
                 conditional=call(cu, mono, len(frames)))
    return f, d


def auc(pos, neg, key):
    diff = np.subtract.outer([r[key] for r in pos], [r[key] for r in neg])
    wins, ties = int((diff > 0).sum()), int((diff == 0).sum())
    return dict(pairs=diff.size, wins=wins, ties=ties, auc=(wins+.5*ties)/diff.size)


def peers(name, runs, grids):
    return sorted(k for k,r in runs.items() if r["reference"] == "10keV"
                  and runs[name]["file_format"] == r["file_format"]
                  and grids[k].tobytes() == grids[name].tobytes())


def lbnl_summary(runs, grids, medians):
    pos = [r for r in runs.values() if r["reference"] == "Cu"]
    neg = [r for r in runs.values() if r["reference"] == "10keV"]
    matches = {}
    for name, row in runs.items():
        if row["reference"] == "unresolved":
            matches[name] = peers(name, runs, grids)
    alarms = {k:r["metal"] for k,r in runs.items() if r["reference"] != "unresolved" and r["doublet"]}
    return dict(n=len(runs), frames=sum(r["n"] for r in runs.values()),
                grid_count=len({r["grid_sha256"] for r in runs.values()}),
                review_frames=sum(runs[k]["n"] for k in matches), native_peers=matches,
                refs=Counter(r["reference"] for r in runs.values()),
                roc={k:auc(pos, neg, k) for k in ["axis_score", "cu_score", "median_step", "xmax"]},
                alarms=alarms, calls=Counter(alarms.values()), false_alarm_rate=len(alarms)/(len(pos)+len(neg)),
                anchor_check=substrate_search(medians), runs=runs)


def read_extra(f):
    length, = struct.unpack("<I", f.read(4))
    block = zlib.decompress(f.read(length))
    a = np.frombuffer(block, dtype="<f8").reshape(2,-1)
    require(a.size and np.isfinite(a).all(), "invalid supplemental arrays")
    return a


def census(archive, full=False):
    # Central directory order is the frozen tie-break order. Frames in the
    # same time series are not necessarily contiguous in that directory.
    def unit(name):
        s = subset(name)
        return s+"/"+str(indices(name)[0]) if s.startswith("LBNL-") else name

    pending = Counter(unit(k) for k in archive.index if subset(k) != "INT")
    batches, formats = defaultdict(list), defaultdict(set)
    digest = hashlib.sha256()
    hk, examples, runs, grids, medians = [], {}, {}, {}, {}
    totals = defaultdict(Counter)
    for s, names in groupby(archive.index, subset):
        if s == "INT":
            continue
        print("Reading", s, flush=True)
        for name in names:
            batch = unit(name)
            if not full and s in EXTRA:
                x, y = read_extra(archive.extra)
            else:
                x, y, label, meta = decode(archive.read(name))
            digest.update(sha(name.encode())[:20].encode())
            digest.update(x)
            digest.update(y)
            ref = s in (A, B)
            if ref:
                require(label["is_simulated"] is False and pair(label) == (BEAM, None), name)
                formats[batch].add(meta["original_file_format"])
            batches[batch].append((indices(name)[-1], x, y))
            pending[batch] -= 1
            if pending[batch]:
                continue
            frames = batches.pop(batch)
            if ref:
                require(len(formats[batch]) == 1, batch+" format drift")
                row = classify_run(frames, next(iter(formats[batch])), s)
            lines, decision = proposals(frames, ref)
            totals[s].update(records=len(frames), units=1, doublets=int(decision["doublet"]),
                             Cu=int(decision["metal"] == "Cu"))
            if ref:
                short = s[-1]+batch.split("/")[1]
                runs[short] = dict(**row, **decision)
                grids[short] = x
                if row["reference"] == "unresolved":
                    medians[short] = (x, np.median([f[2] for f in frames], axis=0))
            if s == HK:
                hk.append(hk_record(name, x, y, label, meta, lines))
                examples[indices(name)[0]] = (x,y)
    require(not batches and digest.hexdigest() == XY_HASH, "incomplete or altered raw numeric payload")
    if not full:
        require(not archive.extra.read(1), "trailing supplemental data")
    total = {key:sum(v[key] for v in totals.values()) for key in ("records","units","doublets","Cu")}
    out = dict(archive=dict(by_subset=totals, total=total, id_xy_sha256=digest.hexdigest()),
               HKUST_B=hk_summary(hk), LBNL=lbnl_summary(runs, grids, medians))
    return out, examples, grids


def voigt_sampling():
    """Independent sharp Cu profiles. One latent pattern per replicate.
    Size contribution is Gaussian, with a small Lorentzian component.
    Neither the generator nor the reflection list calls the fitting model.
    """
    from scipy.special import voigt_profile
    result = []
    for step in [.02, .068, .14]:
        metals = []
        detected = 0
        for j in range(16):
            rng = np.random.default_rng(9321+j)
            x = np.arange(6, 70, step)
            y = 100 + x
            for a in np.arange(12, 69, 4.5)+rng.uniform(-1,1,13):
                h = rng.uniform(400,5500)
                spacing = KA1/(2*np.sin(np.deg2rad(a/2)))
                for lam, weight in ((KA1, 1), (KA2, .5)):
                    theta = np.arcsin(lam/(2*spacing))
                    size = np.rad2deg(.9*lam/(2000*np.cos(theta)))
                    sigma = np.hypot(.055, size)/np.sqrt(8*np.log(2))
                    p = voigt_profile(x-2*np.rad2deg(theta), sigma, .006)
                    y += weight*h*p/voigt_profile(0, sigma, .006)
            d = infer(x, rng.poisson(y).astype(float))
            metals.append(d["metal"])
            detected += int(d["doublet"])
        result.append(dict(step=step, doublets=detected, cu=metals.count("Cu"), calls=metals))
    return result


def controls(examples, grids, hk, runs):
    """Perturb copies and re-run the actual selectors, fits and comparisons."""
    x, y = examples[0]
    def count(z):
        f, _ = proposals([(0,x,z)])
        return len(matched(x,z,f))

    before = count(y)
    rng = np.random.default_rng(1231)
    noisy = rng.poisson(1000*y + 1.)/1000
    after = count(noisy)
    require(before >= 3 and after == 0 and baseline(x,noisy)["roughness"] > 0, "noise control")
    # Independent peaks with a planted known split. Break only the height law.
    xx = np.arange(15,100,.01)
    def challenge(ratio):
        yy = np.zeros_like(xx)
        for angle in np.arange(27.,95.,5.1):
            for lam, amp in ((KA1,1.),(KA2,ratio)):
                b = np.arcsin(lam/KA1*np.sin(angle*R))/R
                yy += amp*np.exp(-4*np.log(2)*((xx-b)/.08)**2)
        yy = np.round(yy/yy.max()*100,3)
        f, _ = proposals([(0,xx,yy)])
        return len(matched(xx,yy,f))
    original, broken = challenge(.5), challenge(.8)
    require(original >= 3 and broken == 0, "ratio control")

    fit = hk["records"][0]
    changed = [dict(w) for w in fit["windows"]]
    changed[0]["width"] *= .8
    width_before = fit["width_fit"]["max_relative_error"]
    width_after = caglioti(changed)["max_relative_error"]
    require(width_before < .005 and width_after > .05, "width control")

    q = grids["A32"].copy()
    require(q.tobytes() == grids["A45"].tobytes(), "A32 positive control")
    q[len(q)//2] = np.nextafter(q[len(q)//2], np.inf)
    require(axis_test(q)[0] == "angular" and not peers("A32",runs,dict(grids, A32=q)),
            "angle bit control")
    mutated = dict(runs, A32=dict(runs["A32"], file_format="csv (.csv)"))
    require(not peers("A32",mutated,grids), "file type control")
    converted = np.arcsin(KA2/BEAM*np.sin(grids["A32"]*R))/R
    require(axis_test(converted)[0] == "review", "reprojection control")
    return dict(real_noise_windows=[before,after], planted_height_windows=[original,broken],
                change_width=[width_before,width_after], changed_grid_one_ulp="different",
                changed_format="no peers", converted_angular_grid="review")


def evidence_figure(hk, examples):
    import matplotlib as mpl
    from matplotlib import pyplot as plt
    ink, slate, blue, rust, green, pale = "#162e40","#546775","#006ca8","#b84b00","#007963","#d8e1e6"
    mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":8, "text.color":ink,
        "axes.labelcolor":ink,"axes.edgecolor":slate, "axes.linewidth":.6,
        "axes.spines.top":False,"axes.spines.right":False,"xtick.color":slate,"ytick.color":slate,
        "xtick.labelsize":7.5,"ytick.labelsize":7.5,"xtick.major.size":3,"ytick.major.size":3,
        "legend.frameon":False, "axes.axisbelow":True, "figure.facecolor":"white",
        "path.simplify":False})
    fig = plt.figure(figsize=(7.2,5.2))
    grid = fig.add_gridspec(2,2,left=.134,right=.976,bottom=.097,top=.916,wspace=.32,hspace=.49)
    def title(ax, tag, name):
        ax.set_title(f"({tag})  {name}",loc="left",fontsize=9, weight="bold",pad=8)
    def ticks(ax):
        ax.grid(axis="y",color=pale,lw=.45)

    a = fig.add_subplot(grid[0,0])
    title(a, "a", "Two archived profiles")
    rows = hk["records"]
    exemplar = rows[0]
    other = next(i for i,r in enumerate(rows) if not r["normalized"] and not r["resets"])
    for i, y0, colour in [(0,120,blue),(other,0,rust)]:
        x,y = examples[i]
        a.plot(x, y*100/y.max()+y0, lw=.48, color=colour)
        a.text(89, y0+95, f"Scan {i}", ha="right",va="top",color=colour,weight="bold")
    a.set(ylim=(-6,231), xlim=(0,90), yticks=[0,100,120,220], yticklabels=["0","100","0","100"],
          xlabel="2θ (°)",ylabel="Scaled intensity + offset", xticks=np.arange(0,91,15))

    right = grid[0,1].subgridspec(2,1,height_ratios=[3.3,1],hspace=.12)
    b = fig.add_subplot(right[0])
    e = fig.add_subplot(right[1],sharex=b)
    title(b, "b", "Half-height test in scan 0")
    x,y = examples[0]
    w = max((w for w in exemplar["windows"] if w["separation"] > 1.5*w["width"]),
            key=lambda w:w["height"])
    sl = slice(w["start"],w["stop"])
    x,y = x[sl],y[sl]
    def model(t):
        v = t-w["centre"]
        s = -4*np.log(2)/w["width"]**2
        return w["height"]*(np.exp(s*v**2)+.5*np.exp(s*(v-w["separation"])**2))
    line = np.linspace(x[0],x[-1],600)
    b.plot(line,model(line),color=blue,lw=1.2)
    b.plot(x[::2],y[::2],"o",color=blue,ms=2.4)
    b.plot(x[1::2],y[1::2],"o",mec=rust,mfc="white",ms=3,mew=.7)
    b.text(.97,.96,"●  Fit samples",ha="right",va="top",color=blue,transform=b.transAxes,fontsize=7.5)
    b.text(.97,.80,"○  Check samples",ha="right",va="top",color=rust,transform=b.transAxes,fontsize=7.5)
    b.set(ylabel="Intensity",ylim=(-2,1.1*y.max()),xlim=(x[0]-.005,x[-1]+.005))
    b.tick_params(axis="x",labelbottom=False)
    e.axhline(0,c=slate,lw=.55)
    e.plot(x[1::2],1000*(y-model(x))[1::2],"o",color=rust,ms=2.3)
    for sign in (-2,2):
        e.axhline(sign,ls="--",color=slate,lw=.6)
    e.set(ylim=(-2.5,2.5),yticks=[-2,0,2],xlabel="2θ (°)",ylabel="ΔI × 10³")

    c = fig.add_subplot(grid[1,0])
    title(c, "c", "Exact zeros across all scans")
    groups = [(lambda r:r["matches"] >= 3, "≥3", blue),
              (lambda r:0 < r["matches"] < 3, "1–2", green),
              (lambda r:not r["matches"] and r["normalized"], "0, scaled", slate),
              (lambda r:not r["normalized"] and not r["resets"], "0, other", rust),
              (lambda r:r["resets"], "Reset", ink)]
    labels = []
    for j,(test,label,col) in enumerate(groups):
        z = np.array([100*r["zero_share"] for r in rows if test(r)])
        labels.append(f"{label} ({len(z)})")
        # Deterministic vertical spread separates coincident markers, with no horizontal jitter.
        c.scatter(z,j+.46*((np.arange(len(z))*.618033989)%1-.5),s=5,color=col,alpha=.53,lw=0)
        c.plot(np.median(z),j,"D",ms=4.4,mec=ink,mfc="white",mew=.8)
    c.grid(axis="x",color=pale,lw=.45)
    c.set(xlim=(-3,101),ylim=(4.5,-.5),yticks=range(5),yticklabels=labels,
          xlabel="Points at exactly zero (%)")
    c.tick_params(axis="y",length=0)
    c.spines["left"].set_visible(False)

    d = fig.add_subplot(grid[1,1])
    title(d, "d", "Line widths in scan 0")
    ticks(d)
    angles = np.array([w["centre"] for w in exemplar["windows"]])
    widths = np.array([w["width"] for w in exemplar["windows"]])
    domain = np.linspace(min(angles),max(angles),300)
    predicted = np.sqrt(np.polyval(exemplar["width_fit"]["UVW"], np.tan(domain*R)))
    d.plot(domain, predicted, color=green, lw=1.1, label="Caglioti fit")
    d.scatter(angles, widths, s=15, lw=.9, edgecolor=blue, facecolor="white", zorder=3,label="Window fits")
    d.legend(loc="upper left",fontsize=7.5,handlelength=1.8,borderaxespad=.24)
    d.set(xlabel="2θ (°)", ylabel="FWHM (°)", xlim=(29,91), ylim=(.069,.099))
    fig.canvas.draw()
    bbox = fig.get_tightbbox(fig.canvas.get_renderer())
    require(bbox.x0 > 0 and bbox.y0 > 0 and bbox.x1 < fig.get_figwidth()
            and bbox.y1 < fig.get_figheight(), "figure labels outside canvas")
    path = OUTPUT/"hkust_b_profiles.png"
    fig.savefig(path,dpi=500,metadata={"Software":"opXRD profile check"})
    plt.close(fig)
    return dict(example=0, comparison=other, centre=w["centre"], dimensions_px=struct.unpack(">II",path.read_bytes()[16:24]))


def validate(r):
    """Fixed release checks. They are never used to select scans, fits or grids."""
    h, l = r["HKUST_B"], r["LBNL"]
    rows = h["records"]
    keys = ["three_plus","one_two","none_normalized","none_other","angle_resets"]
    fields = ["n","any_zero","zero_triplet","zero_Q25","over_30pct"]
    counts = [[h["partition"][name][k] for k in fields] for name in keys]
    require(counts == [[154,154,154,154,154], [94,94,94,94,83], [166,166,166,155,67],
                       [79,21,0,0,0], [6,0,0,0,0]], "Table S7 partition")
    require(h["is_simulated_false"] == 499 and h["one_or_more"] == 248 and
            all(t["zero_triplet"] == t["normalized"] == (t["zero_share"] > .01) for t in rows),
            "Table S7 floor and scale")
    total = h["totals"]["all"]
    require([total[k] for k in fields] == [499,435,414,403,304] and
            (total["zero_Q10"],total["zero_Q50"]) == (413,343), "Table S7 floor sensitivity")
    other = h["totals"]["other_increasing"]
    require((other["n"],other["zero_triplet"],other["zero_Q25"]) == (339,260,249), "Table S7 other scans")
    require(round(h["totals"]["normalized"]["roughness_range"][1]*100,3) == .006 and
            round(h["totals"]["other_scale"]["roughness_range"][0]*100,3) == .038,
            "baseline ranges")
    require(round(100*h["partition"]["three_plus"]["median_zero_share"],1) == 68.9 and
            h["fit_scans"] == 127 and round(h["median_max_width_error"]*100,3) == .022,
            "zero share or width law")
    require(h["flagged_windows"] == 1036 and h["max_check_error"] < .002 and
            round(h["median_epsilon"],6) == .002485 and
            [round(x,6) for x in h["free_ratio_min_median_max"]] == [.499867,.500000,.500143],
            "window and free-height evidence")
    ctl = r["controls"]
    require(ctl["real_noise_windows"] == [11,0] and ctl["planted_height_windows"] == [12,0]
            and [round(100*x,2) for x in ctl["change_width"]] == [.11,9.35], "perturbations")
    require((l["n"],l["frames"],l["review_frames"],l["grid_count"]) == (85,68322,2426,11)
            and l["refs"] == {"Cu":67, "10keV":13, "unresolved":5}, "Supplementary Note 1 denominators")
    expected = {k:["A33","A46","A48"] for k in ("A31","A42","A43","A44")}
    expected["A32"] = ["A45","A47"]
    require(l["native_peers"] == expected, "DAT grid memberships")
    for name in expected:
        run = l["runs"][name]
        geometry = (2600,54.98) if name == "A32" else (2850,59.98)
        require(run["xmin"] == 3 and (run["bins"],run["xmax"]) == geometry and
                run["conditional"] == "10keV" and run["native_frames"] > run["cu_frames"], name)
        require(all(z["lines"] <= z["null_95"] for z in l["anchor_check"][name]["tests"].values()),
                "substrate evidence changed")
    t = l["runs"]["A32"]
    require((t["n"],t["native_frames"],t["cu_frames"]) == (429,404,58), "A32 prior")
    require(all(l["roc"][k]["wins"] == l["roc"][k]["pairs"] == 871
                for k in ["axis_score","median_step","xmax"]), "trivial baselines")
    cu = l["roc"]["cu_score"]
    require((cu["wins"],cu["ties"],round(cu["auc"],3)) == (337,390,.611), "Cu AUC")
    require(l["calls"] == {"Ag":7,"Mo":4,"Cu":1} and l["false_alarm_rate"] == .15
            and all(l["runs"][k]["reference"] == "Cu" for k in l["alarms"]), "alarm counts")
    steps = [round(v["median_step"],4) for v in l["runs"].values() if v["reference"] == "Cu"]
    require(min(steps) == .0678 and max(x for x in steps if x < .1) == .0694
            and set(x for x in steps if x >= .1) == {.1404}, "step ranges")
    a = r["archive"]
    require(a["total"] == {"records":72756,"units":2847,"doublets":562,"Cu":518}
            and len(a["by_subset"]) == 10 and a["by_subset"]["CNRS"]["Cu"] == 90
            and a["by_subset"][HK]["Cu"] == 400, "wider screen")
    syn = r["simulated"]
    for key, expected, boundary in [("size_nm",[0,0,16,16,16,16],50),
                                    ("floor_deg",[16,16,16,6,0,0],.16)]:
        require([c["cu"] for c in syn[key]["cells"]] == expected and
                syn[key]["boundary90"] == boundary, key)
    for key, expected in [("sampling",[16,2,0]), ("voigt",[16,0,0])]:
        require([c["cu"] for c in syn[key]] == expected and
                [c["doublets"] for c in syn[key]] == expected, key)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="original opXRD ZIP")
    args = parser.parse_args()
    OUTPUT.mkdir(exist_ok=True, parents=True)
    inputs = {} if args.archive else INPUTS
    if args.archive:
        with args.archive.open("rb") as fp:
            fp.seek(-16_000_000, 2)
            require(sha(fp.read()) == INPUTS["central.tail"], "archive tail mismatch")
    for name, expected in inputs.items():
        require(file_hash(DATA/name) == expected, "input digest changed: "+name)
    with closing(Archive(args.archive)) as z:
        out, examples, grids = census(z, bool(args.archive))
    out["controls"] = controls(examples, grids, out["HKUST_B"], out["LBNL"]["runs"])
    print("Replaying Cu simulations",flush=True)
    out["simulated"] = dict(**simulations(), voigt=voigt_sampling())
    out["source"] = dict(archive="https://doi.org/10.5281/zenodo.15298026", inputs=inputs,
                         numeric_extracts=[] if args.archive else sorted(EXTRA),
                         roughness="median absolute second difference at low centres / scan maximum",
                         zero_floor="at least three consecutive exact zeros on a rising angle segment",
                         spacing_templates_A=TEMPLATES)
    validate(out)
    out["figure"] = evidence_figure(out["HKUST_B"],examples)
    require(out["figure"]["comparison"] == 12, "figure caption")
    (OUTPUT/"results.json").write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False)+"\n")
    print("Verified", out["archive"]["total"])
    print("HKUST-B", out["HKUST_B"]["totals"]["all"])
    print("DAT matches", out["LBNL"]["native_peers"])


if __name__ == "__main__":
    main()
