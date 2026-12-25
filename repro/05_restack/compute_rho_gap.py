"""Zero-gap MoOCl2 slabs, normal incidence, air entrance and 1.45 exit.

Uses the Fig. 1b permittivity deposited by Chen (doi:10.6084/m9.figshare.31180018.v1) and the four
contrasts at -45 and +45 degrees that article 05 cites from Fig. S20 of Zhang et al.
(doi:10.1038/s41467-026-77478-0). After a local extraction it also uses the unrounded markers.
"""
from moo_data import LOCAL, local_inputs
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
CITED = {600: (-.732, .500), 650: (-.644, .420)}  # contrast at -45 and +45 degrees


def reflection(n, wavelength, depth, exterior, reference):
    front = (reference - n) / (reference + n)
    back = (n - exterior) / (n + exterior)
    trip = back * np.exp(4j * np.pi * n * depth / wavelength)
    return (front + trip) / (1 + front * trip)


def cavity(n, wavelength, depths, reference):
    r = reflection(n, wavelength, depths[0], 1, reference)
    s = reflection(n, wavelength, depths[1], 1.45, reference)
    # D = a + b cos(2 theta). Evaluate at parallel and crossed axes.
    parallel = np.prod(1 - r * s)
    crossed = np.prod(1 - r * s[::-1])
    a, b = (parallel + crossed) / 2, (parallel - crossed) / 2
    # z = exp(2i theta), so 2zD = b z^2 + 2a z + b.
    roots = np.roots([b, 2*a, b])
    rho, = roots[abs(roots) < 1]
    product = max(abs(r)) * max(abs(s))
    assert abs(rho) <= product < 1
    return rho, product


def lower_bound(minus, plus, extra):
    # Fold the -45 degree reading and allow 1 degree and some extra contrast per setting.
    low, high = plus + extra, -minus - extra
    assert 0 < low < high < 1
    c, s = np.cos(np.deg2rad(88)), np.sin(np.deg2rad(88))
    k = (1 + c*c) / s**2
    g = (1 - low*high*k) / np.sqrt((1-low**2)*(1-high**2))
    u = (g-k) * s**2 / (2*c**2)
    return np.sqrt(u) / (1 + np.sqrt(1+u))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with np.load(ROOT/'inputs/mo_source.npz') as data:
        tensor = data['fig1B']
    floors = json.loads((ROOT/'results/restack/proof.json').read_text())['rho_floor']
    for nm, (minus, plus) in CITED.items():
        for extra, floor in floors[str(nm)].items():
            # The bound falls when the readings move together, so the rounding of the cited values gives a range.
            ends = [lower_bound(minus + s*.0005, plus + s*.0005, float(extra)) for s in (1, -1)]
            assert min(ends) - .001 < floor < max(ends), (nm, extra, floor, ends)
    if local_inputs():
        with (LOCAL/'mo_s20.csv').open() as f:
            markers = {(int(r['nm']), int(r['angle'])): float(r['cd']) for r in csv.DictReader(f)
                       if r['kind'] == 'experiment' and r['threshold'] == '100'}
        for nm, cited in CITED.items():
            exact = [markers[nm, a] for a in (-45, 45)]
            assert tuple(np.round(exact, 3)) == cited
            for extra, floor in floors[str(nm)].items():
                assert np.floor(1000*(lower_bound(*exact, float(extra)) - 1e-9))/1000 == floor
        print('PASS floors from the extracted markers')
    else:
        print('PASS stored floors against the four cited markers. SKIP the unrounded markers (run --extract).')
    for depths, limits in [((70, 230), (.0786, .1334)), ((230, 70), (.0738, .1423))]:
        values = []
        for nm in range(500, 676):
            eps = [np.interp(nm, tensor[:, 0], tensor[:, j] + 1j*tensor[:, j+1]) for j in (1, 3)]
            roots, products = zip(*(cavity(np.sqrt(eps), nm, depths, ref)
                                    for ref in (1., 1.45, 2., 3.)))
            np.testing.assert_allclose(roots, roots[0], rtol=0, atol=1e-12)
            values.append(abs(roots[0]))
            if nm in (600, 650):
                assert np.ptp(products) > .01
                floor = floors[str(nm)]['0.05']
                assert floor == {600:.705, 650:.640}[nm] and values[-1]*6 < floor
                assert round(values[-1], 3) == {(600,70):.107, (600,230):.089,
                                               (650,70):.105, (650,230):.077}[nm, depths[0]]
                print(f"{nm} nm {depths} P(1,1.45,2,3)", *(f"{v:.3f}" for v in products),
                      f"|rho| {values[-1]:.6f}, bound > {floor:.3f}")
        print(f"500–675 nm, {depths}, 1 nm step: {min(values):.7f}–{max(values):.7f}")
        assert tuple(np.round([min(values), max(values)], 4)) == limits


if __name__ == '__main__':
    main()
