"""Replay the frozen experiment and compute the additional manuscript diagnostics.

python3 -B verify_final.py          # verify, never replace the reference data
python3 -B verify_final.py --write  # also generate the top-level results.json
python3 -B verify_final.py --refit  # additionally replay the optimizer

evidence/frozen.sha256 was frozen again on 25 December 2026, after the earlier set had been reproduced in full. One docstring
and one key name changed (round_trip_residual_max, formerly lossless_max). Every number stayed the same.
"""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
import sys

if not __debug__:
    raise RuntimeError('Assertions must be enabled')
sys.dont_write_bytecode = True
root = Path(__file__).resolve().parent
src = root / 'evidence'
scratch = TemporaryDirectory()
work = Path(scratch.name)
os.environ.update(HOME=str(work), TMPDIR=str(work), MPLCONFIGDIR=str(work / '.mpl'),
                  XDG_CACHE_HOME=str(work / '.cache'), PYTHONDONTWRITEBYTECODE='1',
                  PYTHONHASHSEED='0', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                  VECLIB_MAXIMUM_THREADS='1', MKL_NUM_THREADS='1')
sys.path.insert(0, str(src))
import numpy as np
from scipy.special import ndtr
import causal_impostor as ci
import forward as fw
from matched import sweep, matched


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def replay(refit):
    frozen = {name: sha for sha, name in
              (line.split() for line in (src/'frozen.sha256').read_text().splitlines())}
    for name, sha in frozen.items():
        original = root.parents[1]/'figures'/('02_'+name) if name.endswith('.png') else src/name
        # The generator recreates this large array from freeze.json. Check its
        # frozen hash after replay, and before replay too if supplied separately.
        if name != '.observations.npz' or original.exists():
            assert digest(original) == sha, name
        if name.endswith('.py') or name in ('initial.txt', 'freeze.json'):
            shutil.copyfile(original, work/name)
    def run(*cmd):
        subprocess.run([sys.executable, '-B', *cmd], cwd=work, check=True)
    if refit:
        run('causal_impostor.py')
    else:
        shutil.copyfile(src/'causal.json', work/'causal.json')
    run('hard_benchmark.py', 'run')
    run('verify_all.py')
    run('figures.py')
    for name, sha in frozen.items():
        assert digest(work/name) == sha, f'Replay differs: {name}'
    return json.loads((work/'results.json').read_text())


def distances(rows):
    # Replay the geometric part of the seeded simulation to recover all 15 gaps.
    values = []
    for r in rows:
        rng = np.random.default_rng(r['seed'])
        h = rng.uniform(96, 458)
        rng.choice([-1, 1])
        rng.uniform()
        if r['truth'] == 'K':
            rng.uniform()
        mats, w, tilt = fw.film(rng, r['kind'], r['angle_rad'], r['amplitude'])
        oxide, *_ = fw.support(rng, r['sub'])
        contact = min(rng.uniform(1., 4.), .35*w[0]*h)
        assert (h, tilt, contact) == (r['nm'], r['tilt'], r['contact_nm'])
        _, ends = fw.build(mats, w, contact, h, oxide)
        stops = (np.arange(1, 16) + rng.uniform(-.23, .23, 15))*h/16
        gaps = abs(stops[:, None]-ends[None, :-1]).min(axis=1)
        assert gaps.min() == r['min_gap_nm']
        values.append(gaps)
    a = np.array(values)
    assert a.shape == (480, 15) and a.min() > 0
    bins = [0, .05, .1, .25, .5, 1, 2]
    qs = [0, .05, .1, .25, .5, .75, .9, .95, 1]
    def stats(x):
        return dict(n=x.size, counts=np.histogram(x, bins+[np.inf])[0].tolist(),
                    quantiles_nm=np.quantile(x, qs).tolist())
    films = stats(a.min(axis=1))
    assert films['counts'] == [50, 42, 98, 112, 110, 43, 25]
    return dict(lower_edges_nm=bins, probabilities=qs, film_minima=films,
                all_stops=stats(a), gaps_nm_in_record_order=a.tolist())


def optics(designs):
    extra = {}
    band = np.linspace(435., 699., 1057)
    blue = np.linspace(400., 435., 141)
    for key, record in designs.items():
        x, g = np.array(record['parameters']), np.array(record['coupling'])
        # Recalculate every stored curve, physical bound and error from coordinates.
        assert ci.analyze(x, g, record['history']) == record, key
        strength = (x[:, :15].reshape(-1, 5)[:, 1:]**2).sum(1)
        out = extra[key] = dict(min_axis_strength=float(strength.min()))
        for lam in (ci.TRAIN, band):
            s, t = ci.series(x, lam, ci.Q, g, False)
            score = float(np.linalg.norm((s-t)/(9e-5+1.4e-4*abs(t))))
            out[str(len(lam))] = dict(s=score, error=float(ndtr(-score/2)))
        assert np.isclose(out['19']['s'], record['weighted_distance'], rtol=1e-12)
        def error(lam, q=ci.Q, params=x):
            s, t = ci.series(params, lam, q, g, False)
            return ci.metric(s-t)
        out['blue'] = error(blue)
        if key == 'D2':
            out['reversed'] = error(band, params=x[::-1])
            for angle in (20, 65):
                out[f'polar_{angle}'] = error(band, np.eye(2)*np.sin(np.deg2rad(angle)))
    d = extra['D2']
    assert ci.POLES[0] == 240 and ci.POLES[0] < band.min()
    assert round(d['19']['s'], 2) == 2.36 and round(d['1057']['s'], 1) == 17
    np.testing.assert_allclose([d[k]['max'] for k in ('blue','polar_20','polar_65','reversed')]
                               + [extra['scalar']['blue']['max']],
                               [3.02087e-4,1.80562e-3,1.27472e-3,1.81209e-3,1.04353e-3], rtol=5e-6)
    assert np.round(designs['scalar']['n_range'], 2).tolist() == [.72, 6.51]
    assert 1.8e-9 < extra['D2b']['min_axis_strength'] < 1.85e-9
    assert extra['scalar']['min_axis_strength'] == 4e-8
    return extra


def verify(data):
    rows = data['benchmark']['records']
    assert all(r[p]['waves'] == 19 for r in rows for p in ('finished','growth'))
    thresholds = sweep(rows)
    assert [[r['active'] for r in matched(thresholds, n).values()] for n in (1, 0)] == [[18, 58], [15, 58]]
    assert [list(t.values())[2:] for t in thresholds if t['threshold'] in (.00032,.001,.0015)] == [
        [67,15,55,5], [1,0,58,0], [7,5,34,0], [0,0,34,0], [1,4,15,0], [0,0,13,0]]
    counts = {}
    for key, pair in data['challenge'].items():
        counts[key] = {label: [dict(Counter(col)) for col in zip(*calls, strict=True)]
                       for label, calls in pair.items()}
        target, stack = counts[key]['target'], counts[key]['stack']
        assert stack[1] == {'twist': 64}
        if key in ('scalar','D2b'):
            assert target == [{'K':64}, {'K':63, 'twist':1}] and stack[0] == {'K':64}
        else:
            assert target[0].get('K') == 1 and 'K' not in target[1] and 'K' not in stack[0]
    gaps = distances(rows)
    optics_data = optics(data['causal'])
    data['additional'] = dict(post_hoc=thresholds, challenge_counts=counts,
                              distances=gaps, optics=optics_data)
    print(json.dumps({k:v for k,v in gaps.items() if not k.startswith('gaps_')}))
    print(json.dumps(counts))
    print(json.dumps(optics_data))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refit', action='store_true')
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = replay(args.refit)
    verify(data)
    sys.path.insert(0, str(root.parent))
    from printed.common import Paper
    from printed.optics import optics
    errors = []
    papers = root.parents[1] / "papers"
    optics(*(Paper(p.name, p.read_text(), errors) for p in
             (papers/"02_impostor_films.md", papers/"02_impostor_films_supplement.md")), replay=data)
    assert not errors, "\n".join(errors)
    payload = json.dumps(data, indent=2, allow_nan=False)+'\n'
    path = root/'results.json'
    if args.write:
        path.write_text(payload)
    assert path.read_text() == payload, 'Final results differ'
    print('Verified frozen replay, figures, derived diagnostics and results.json')
