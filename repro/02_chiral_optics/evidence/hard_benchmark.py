"""Two disjoint scored cohorts. Lock sources and random seed first.
Predict from arrays in a fresh process. Join labels only after predictions exist.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
from scipy.stats import beta,binomtest

SOURCES = ['forward.py','fields.py','inverse.py','hard_benchmark.py']
PROTOCOLS = ['finished','growth']
CLASSES = ['K','LD','twist']


def dump(path,obj,mode='w'):
    with open(path,mode) as f:
        json.dump(obj,f,indent=2,allow_nan=False)
        f.write('\n')


def digest(x):
    return hashlib.sha256(x).hexdigest()


def hashes():
    return {p:digest(Path(p).read_bytes()) for p in SOURCES}


def freeze():
    dump('freeze.json',dict(seed=int.from_bytes(os.urandom(8),'big'),sources=hashes()),'x')


def plan(seed):
    rng = np.random.default_rng(seed)
    rows = []
    for group,kinds in [('main',['active']*60+['faint']*20+['LD']*80+['grains']*40+['helix']*40),
                        ('weak',['low']*120+['high']*120)]:
        for i,kind in enumerate(kinds):
            rows.append((int(rng.integers(100000,2**63)),group,kind,['FTO','ITO','glass'][i%3]))
    rng.shuffle(rows)
    assert len(set(x[0] for x in rows))==480
    return rows


def generate(seed):
    from forward import simulate,LAM
    obs,labels,depth = [],[],[]
    for s,group,kind,sub in plan(seed):
        y,m,info = simulate(s,kind,sub)
        obs.append(y)
        depth.append(m)
        truth = 'K' if kind in ['active','faint'] else ('LD' if kind=='LD' else 'twist')
        labels.append(dict(seed=s,cohort=group,truth=truth,**info))
    # Keep keys in this process. No identifiers or material data go to the solver.
    np.savez('.observations.npz',y=np.array(obs),depth=np.array(depth),lam=LAM)
    return labels


def predict():
    from inverse import classify
    obs = np.load('.observations.npz')
    lam = obs['lam']
    records = []
    for y,d in zip(obs['y'],obs['depth'],strict=True):
        row = dict(sha256=digest(y.tobytes()+d.tobytes()+lam.tobytes()))
        for p,s,m in [('finished',y[:,[0,-1]],d[-1:]),('growth',y,d)]:
            try:
                row[p] = classify(s,m,lam)
            except (ValueError,np.linalg.LinAlgError) as exc:
                row[p] = dict(decision='reject',reason=str(exc))
        records.append(row)
    dump('predictions.json',records)


def interval(k,n):
    return dict(k=k,n=n,ci95=[float(beta.ppf(.025,k,n-k+1)) if k else 0.,
                            float(beta.ppf(.975,k+1,n-k)) if k<n else 1.])


def summarize(rows):
    def group(rs):
        out = dict(n=len(rs))
        for p in PROTOCOLS:
            confusion = [[sum(r['truth']==a and r[p]['decision']==b for r in rs)
                          for b in CLASSES+['reject']] for a in CLASSES]
            calls = sum(c[0] for c in confusion)
            out[p] = dict(confusion=confusion,correct=sum(confusion[i][i] for i in range(3)),
                          calls=interval(calls,len(rs)))
        pairs = [[sum((r['finished']['decision']=='K')==a and (r['growth']['decision']=='K')==b
                      for r in rs) for b in [False,True]] for a in [False,True]]
        u,v = pairs[0][1],pairs[1][0]
        out.update(paired_calls=pairs,paired_p=float(binomtest(u,u+v).pvalue) if u+v else 1.)
        return out
    summary = {}
    for name in ['main','weak']:
        part = [r for r in rows if r['cohort']==name]
        summary[name] = group(part)
        for key in ['kind','sub']:
            for value in sorted(set(r[key] for r in part)):
                summary[name+'_'+value] = group([r for r in part if r[key]==value])
    return summary


def run():
    f = json.load(open('freeze.json'))
    if f['sources']!=hashes():
        raise RuntimeError('scored model changed')
    labels = generate(f['seed'])
    subprocess.run([sys.executable,__file__,'predict'],check=True)
    predictions = json.load(open('predictions.json'))
    if hashes()!=f['sources']:
        raise RuntimeError('sources changed during scoring')
    rows = [dict(**meta,**p) for meta,p in zip(labels,predictions,strict=True)]
    assert len(set(r['sha256'] for r in rows))==480
    report = summarize(rows)
    dump('benchmark.json',dict(freeze=f,summary=report,records=rows))
    for name,group in report.items():
        print(name,*(group[p]['confusion'] for p in PROTOCOLS),flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stage',choices=['freeze','predict','run'],default='run',nargs='?')
    args = parser.parse_args()
    {'freeze':freeze,'predict':predict,'run':run}[args.stage]()
