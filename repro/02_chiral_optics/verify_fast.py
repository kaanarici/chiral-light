"""Recheck the scored decisions, synthetic controls and one seeded optical film."""
import json
import os
from pathlib import Path
import sys

import numpy as np

root = Path(__file__).resolve().parent
os.chdir(root/'evidence')
sys.path.insert(0, str(root/'evidence'))
import hard_benchmark as bench
import verify_all as checks
from matched import matched, sweep
from layer_tables import table


def verify():
    data = json.loads((root/'results.json').read_text())
    b = json.loads(Path('benchmark.json').read_text())
    frozen = json.loads(Path('results.json').read_text())
    assert frozen == {k: v for k, v in data.items() if k != 'additional'}
    for p in data['pitch']:
        assert len(p['calls']) == 32 and set(p['calls']) <= {'twist', 'K', 'LD', 'reject'}
        assert [p['twist'], p['K'], p['rejects']] == [p['calls'].count(k) for k in ('twist', 'K', 'reject')]
    assert [p['pitch'] for p in data['pitch']] == [20,40,60,80,100,120,140,160,200,240,320,480,640]
    assert b == data['benchmark']
    assert b['freeze'] == json.loads(Path('freeze.json').read_text())
    assert b['freeze']['sources'] == bench.hashes()
    rows = b['records']
    assert len(rows) == len({r['sha256'] for r in rows}) == 480
    assert bench.summarize(rows) == b['summary']
    points = sweep(rows)
    assert points == data['additional']['post_hoc']
    assert [[r['active'] for r in matched(points, n).values()] for n in (1, 0)] == [[18, 58], [15, 58]]
    assert (root/'layer_tables.csv').read_text() == table()
    predictions = json.loads(Path('predictions.json').read_text())
    for row, pred in zip(rows, predictions, strict=True):
        assert all(row[k] == pred[k] for k in ('sha256', *bench.PROTOCOLS))
    designs = json.loads(Path('causal.json').read_text())
    assert designs == data['causal']
    stack = designs['D2']
    ci = checks.ci
    actual, target = ci.series(np.array(stack['parameters']), ci.TRAIN, ci.Q, np.array(stack['coupling']))
    peaks = np.abs(actual-target).max(axis=(1,2,3,4))
    np.testing.assert_allclose(peaks, stack['curves']['prefix_peak'], rtol=1e-9, atol=1e-12)
    print(f'Growth stops: {peaks[:-1].min():.9f} to {peaks[:-1].max():.9f}, finished {peaks[-1]:.9f}')
    physics = checks.physics()
    saved = data['checks']['physics']
    assert physics['ranks'] == saved['ranks']
    # Residuals at rounding level differ between machines, so each saved one must meet the limit of the live check.
    residuals = saved['round_trip_residual_max']
    assert len(residuals) == len(physics['round_trip_residual_max']) == 5 and 0 < min(residuals) and max(residuals) < 1e-10
    synthesis = checks.check_synthesis(designs)
    assert synthesis.keys() == data['checks']['synthesis'].keys()
    for name, value in synthesis.items():
        old = data['checks']['synthesis'][name]
        assert 0 < old['solver_gap'] < 1e-10
        np.testing.assert_allclose([old['independent'][k] for k in ('max', 'rms')],
                                   [value['independent'][k] for k in ('max', 'rms')], rtol=1e-6)
    assert physics['faults'].keys() == saved['faults'].keys()
    for key, value in physics['faults'].items():
        np.testing.assert_allclose(value, saved['faults'][key], atol=1e-12, rtol=1e-8)
    row = rows[0]
    y, d, _ = checks.fw.simulate(row['seed'], row['kind'], row['sub'])
    lam = checks.ci.TRAIN
    assert bench.digest(y.tobytes()+d.tobytes()+lam.tobytes()) == row['sha256']
    assert checks.classify(y, d, lam) == row['growth']
    assert checks.classify(y[:, [0, -1]], d[-1:], lam) == row['finished']
    for fault in ('nonfinite','zero transmission'):
        invalid = y.copy()
        if fault == 'nonfinite':
            invalid.flat[0] = np.nan
        else:
            invalid[..., :2, 2:] = 0
        try:
            checks.classify(invalid, d, lam)
        except ValueError as exc:
            assert str(exc) == ('invalid exposure' if fault == 'nonfinite' else 'transmission')
        else:
            raise AssertionError(f'accepted {fault}')
    bad = dict(row, growth=dict(row['growth'], decision='invalid'))
    try:
        sweep([bad, *rows[1:]])
    except ValueError as e:
        assert 'Frozen decision mismatch' in str(e)
    else:
        raise AssertionError('corrupted prediction accepted')
    print(f'PASS 02 {len(rows)} films, 1057 wavelengths, matched thresholds, seeded replay and faults')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    verify()
