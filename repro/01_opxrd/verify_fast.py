"""Check the bundled tables against each other and against the stored summaries. No diffraction pattern is read,
except the two mean profiles bundled for Figure 1."""
import csv
import json
import re
import math
from collections import Counter
from types import SimpleNamespace

import numpy as np
from scipy.signal import find_peaks

import reproduce_all as check
from peak_fits.fit_peaks import validate

ROOT = check.ROOT


def rows(name):
    with (ROOT/'overlay'/name).open(newline='') as f:
        yield from csv.DictReader(f)


def decision(row):
    classification = 'Cu' if row['grid'] == 'Cu' else row['peak']
    action, axis = {'Cu': ('recover_q', '1.54439'), '10keV': ('retain', '1.23984'),
                    'unresolved': ('review', '')}[classification]
    check.require((row['classification'], row['action'], row['axis_wavelength']) ==
                  (classification, action, axis), 'invalid overlay decision')


def figure_profiles(runs):
    """The two profiles of Figure 1c,d sit on the grids of runs 0 and 39, give their endpoint peaks and align in q."""
    with (ROOT/'figure1_profiles.csv').open(newline='') as f:
        points = list(csv.DictReader(f))
    q = {}
    for run, wavelength in (('0', check.KA2), ('39', check.BEAM)):
        x, y = np.array([[float(r['stored_two_theta_deg']), float(r['mean_intensity'])] for r in points if r['run'] == run]).T
        row = next(r for r in runs if r['subset'] == check.A and r['run'] == int(run))
        assert check.sha(x.tobytes()) == row['grid_sha256']
        found = check.peak_test(x, y)
        assert found['peak'] == row['peak'], run
        for k in ('cu_angle', 'cu_score', 'native_angle', 'native_score'):
            assert (found[k] is None and row[k] is None) or math.isclose(float(found[k]), float(row[k]), rel_tol=5e-3), (run, k)
        p, _ = find_peaks(y, prominence=0.1*np.ptp(y))
        q[run] = 4*np.pi*np.sin(np.radians(x[p]/2))/wavelength
    guides = np.array([0.901, 1.001, 1.410, 1.726, 1.987, 2.223, 2.436, 2.811, 2.982])
    a, b = (np.array([v[abs(v - g).argmin()] for g in guides]) for v in (q['0'], q['39']))
    assert len(set(a)) == len(set(b)) == 9 and np.allclose((a + b)/2, guides, atol=1e-3)
    assert 0.015 < max(abs(a/b - 1)) < 0.016


def alloy_fit(usc, stored):
    """Refit the cell edge against the aluminium fraction, from the bundled table."""
    x, a = np.array([[float(r['al_fraction']), float(r['fcc_a_from_43'])] for r in usc]).T
    slope, intercept = np.polyfit(x, a, 1)
    residual = a - intercept - slope*x
    error = math.sqrt(sum(residual**2)/(len(x) - 2)*(1/len(x) + x.mean()**2/sum((x - x.mean())**2)))
    for value, key in ((slope, 'slope_A'), (intercept, 'intercept_A'), (np.corrcoef(x, a)[0, 1], 'pearson_r')):
        assert math.isclose(value, stored[key], rel_tol=1e-9), key
    assert [min(x), max(x)] == stored['fraction_range'] and f'{error:.4f}' == '0.0009'


def verify():
    result = json.loads((ROOT/'reproduce_summary.json').read_text())
    seen, names = {}, set()
    totals, unique, sizes, distinct = Counter(), Counter(), Counter(), Counter()
    for row in rows('patterns.csv'):
        name, key, digest = row['file'], row['pattern_sha256'], row['file_sha256']
        assert name not in names and all(re.fullmatch('[a-f0-9]{64}', x) for x in (key, digest))
        names.add(name)
        source = check.subset(name)
        rep, raw = seen.setdefault(key, (name, digest))
        assert rep == row['representative'] and digest == raw and check.subset(rep) == source
        sizes[source] += 1
        distinct[source] += name == rep
        if source in (check.A, check.B):
            group, _ = check.indices(name)
            totals[source, group] += 1
            unique[source, group] += name == rep
    assert len(names) == result['inspected'] and len(seen) == result['distinct']
    assert distinct == result['distinct_by_subset']
    assert all(n == result['archive_subsets'][s] for s, n in sizes.items())
    assert dict(sizes - distinct) == result['duplicates']['extra']

    supplement = json.loads((ROOT/'peak_fits/results.json').read_text())
    validate(supplement)
    hkust = {name for name in names if check.subset(name) == 'HKUST-B'}
    assert hkust == {record['member'] for record in supplement['HKUST_B']['records']}
    records = supplement['HKUST_B']['records']
    histogram = Counter(str(r['matches']) for r in records if not r['resets'])
    assert histogram == supplement['HKUST_B']['hit_histogram']
    runs = list(rows('runs.csv'))
    assert Counter((r['subset'], int(r['run'])) for r in runs) == dict.fromkeys(totals, 1)
    for r in runs:
        decision(r)
        stored = supplement['LBNL']['runs'][r['subset'][-1]+r['run']]
        for field, key in [('entries', 'n'), ('n_angles', 'bins'), ('format', 'file_format'),
                           ('grid_sha256', 'grid_sha256'), ('classification', 'reference')]:
            assert r[field] == str(stored[key]), (field, r['subset'], r['run'])
        for k in ('run', 'entries', 'new_distinct', 'blocks_Cu', 'blocks_native', 'blocks_unresolved'):
            r[k] = int(r[k])
        for k in ('cu_angle', 'native_angle', 'roundtrip_error', 'replay_error_deg',
                  'q_error_mean', 'q_error_beam', 'q_error_ka1', 'q_error_ka2'):
            r[k] = float(r[k]) if r[k] else None
        r['distinct_endpoint'] = {'True': True, 'False': False}[r['distinct_endpoint']]
        group = r['subset'], r['run']
        assert r['entries'] == totals[group] and r['new_distinct'] == unique[group]
    archive = SimpleNamespace(sizes=result['archive_subsets'])
    for key, value in check.run_totals(runs, archive).items():
        assert value == result['wavelength'][key], key
    check.verify_published(result, runs)
    emp = list(rows('empa.csv'))
    for role in ('candidate', 'positive', 'negative'):
        group = [r for r in emp if r['role'] == role]
        baseline = result['empa'][role]
        assert len(group) == baseline['n'] and sum(r['hit']=='True' for r in group) == baseline['hits']
    usc = list(rows('usc.csv'))
    assert len(usc) == result['usc']['al_sg25']
    # Every aluminium entry is a flag for review. No replacement label is supplied.
    assert {(r['action'], r['deposited_al_spacegroup']) for r in usc} == {('review', '25')}
    assert [int(r['index']) for r in usc if int(r['n_al'])] == result['usc']['any_hits']
    for r in usc:
        angle = math.radians(float(r['peak_111_deg']) / 2)
        cell = check.KA1 * math.sqrt(3) / (2 * math.sin(angle))
        assert math.isclose(cell, float(r['fcc_a_from_43']), rel_tol=1e-12)
    alloy_fit(usc, result['usc']['alloy_check'])
    figure_profiles(runs)
    review = next(r for r in runs if r['action'] == 'review')
    try:
        decision(dict(review, action='recover_q', axis_wavelength='1.54439'))
    except ValueError as e:
        assert str(e) == 'invalid overlay decision'
    else:
        raise AssertionError('accepted a forced correction')
    print(f'PASS 01 {len(names)} table rows, {len(seen)} distinct hashes, {len(runs)} runs, aluminium fit and Figure 1 profiles recomputed, forced correction rejected')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    verify()
