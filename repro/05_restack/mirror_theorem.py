"""Test the mirror theorem and its extensions on random layers, and six comparisons that are not mirror pairs.

Every layer has a full 3x3 permittivity. The fields come from a 4x4 matrix
exponential of Maxwell's equations written for this test only. It shares no code
with optics.py or restack_optics.py. Time factor exp(-i w t), light along +z,
plane of incidence x-z. The mirror M reverses y. The two settings of a pair are
turned by random laboratory angles where the case allows it, to reduce correlated rounding.

python3 -B mirror_theorem.py          first 400 stacks of each case, all stored points (about 15 s)
python3 -B mirror_theorem.py --full   all 2000 stacks of each case, in up to six processes
"""
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / 'results/restack'
D2R = np.pi / 180
K0 = 2 * np.pi / 600.  # 1/nm. Scaling depth and wavelength together changes nothing.
N, SHORT, SHOWN = 2000, 400, 400


def turn(eps, angle):
    c, s = np.cos(angle), np.sin(angle)
    R = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.]])
    return R @ eps @ R.T


def expm(X):
    """Scaling and squaring with a Taylor series."""
    k = max(0, int(np.ceil(np.log2(max(np.linalg.norm(X, 1), 1e-300)))) + 3)
    X = X / 2**k
    out = term = np.eye(4) + 0j
    for j in range(1, 19):
        term = term @ X / j
        out = out + term
    for _ in range(k):
        out = out @ out
    return out


def generator(e, xi):
    """d/dz (Ex, Ey, Hx, Hy) = i k0 A (Ex, Ey, Hx, Hy)."""
    # Ez = -(xi Hy + ezx Ex + ezy Ey)/ezz, Hz = xi Ey
    ez = -np.array([e[2, 0], e[2, 1], 0, xi]) / e[2, 2]
    unit = np.eye(4)
    dx = e[0, 0] * unit[0] + e[0, 1] * unit[1] + e[0, 2] * ez
    dy = e[1, 0] * unit[0] + e[1, 1] * unit[1] + e[1, 2] * ez
    return np.array([unit[3] + xi * ez, -unit[2], xi**2 * unit[1] - dy, dx])


def ports(n, xi):
    """Forward p and s modes with unit power along z. Backward modes reverse H."""
    q = np.sqrt(n * n - xi * xi)
    p = np.array([q / n, 0, 0, n]) / np.sqrt(q)
    s = np.array([0, 1, -q, 0]) / np.sqrt(q)
    return np.array([p, s]).T, np.array([p * [1, 1, -1, -1], s * [1, 1, -1, -1]]).T


def scatter(layers, xi=0., azimuth=0., front=1., back=1.45):
    """Transmission and reflection amplitudes, columns p and s.

    The admittance H = Y E is carried from the back face to the front, one layer
    at a time, which avoids multiplying all layer propagators into one matrix.
    """
    leave, _ = ports(back, xi)
    Y, through = leave[2:] @ np.linalg.inv(leave[:2]), np.eye(2) + 0j
    for eps, depth in layers[::-1]:
        F = expm(-1j * K0 * depth * generator(turn(eps, -azimuth), xi)) @ np.vstack([np.eye(2), Y])
        inverse = np.linalg.inv(F[:2])
        Y, through = F[2:] @ inverse, through @ inverse
    forward, backward = ports(front, xi)
    R = np.linalg.solve(Y @ backward[:2] - backward[2:], forward[2:] - Y @ forward[:2])
    return np.linalg.solve(leave[:2], through @ (forward[:2] + backward[:2] @ R)), R


LEFT = np.array([1, 1j]) / 2**.5
RIGHT = LEFT.conj()


def power(J, state):
    return float((abs(J @ state)**2).sum())


def contrast(a, b):
    return (a - b) / (a + b)


def loss(rng, block, levels=(0., .05, 1.)):
    """Random positive semidefinite absorption."""
    B = rng.normal(size=(3, 3)) * block
    return (B @ B.T) * rng.choice(levels)


BLOCK = np.array([[1, 0, 1], [0, 1, 0], [1, 0, 1.]])  # unchanged by y -> -y


def sheet(rng, mirror=True):
    """One to three layers sharing the vertical mirror. The optic axis may tilt inside it.

    mirror=False gives one absorbing layer that keeps z -> -z and inversion, so it is
    achiral, but whose refraction and absorption axes differ, so no mirror contains z.
    """
    out = []
    for _ in range(rng.integers(1, 4) if mirror else 1):
        block = BLOCK if mirror else np.array([[1, 1, 0], [1, 1, 0], [0, 0, 1.]])
        A = rng.normal(size=(3, 3)) * block
        real = np.diag(rng.uniform([-12, -4, 1.5], [12, 16, 9])) + (A + A.T) / 2
        real[2, 2] = abs(real[2, 2]) + 1
        out.append((real + 1j * loss(rng, block, *(() if mirror else ((.05, 1.),))), rng.uniform(5, 150)))
    return out


def stack(sheets, angles, spacers):
    out = []
    for layers, angle, (n, depth) in zip(sheets, angles, spacers, strict=True):
        out += [(turn(eps, angle), d) for eps, d in layers]
        out.append((n * n * np.eye(3) + 0j, depth))
    return out


def media(rng, n):
    return [(rng.uniform(1, 2.5), rng.uniform(0, 400)) for _ in range(n)]


def pair(rng, mirror=True):
    return [sheet(rng, mirror), sheet(rng, mirror)], media(rng, 2), rng.uniform(2, 88) * D2R


def view(rng, sheets, spacers, angle, xi=0., azimuth=0.):
    """Scatter from a pair turned rigidly, together with the beam, by a random angle."""
    frame = rng.uniform(0, 2 * np.pi)
    return scatter(stack(sheets, [frame, frame + angle], spacers), xi, frame + azimuth)


def normal(rng, sheets, spacers, angles):
    T, _ = scatter(stack(sheets, np.asarray(angles) + rng.uniform(0, 2 * np.pi), spacers))
    return power(T, LEFT), power(T, RIGHT)


# Each case returns C(+theta) and C(-theta).
def two_sheets(rng):
    s, m, t = pair(rng)
    return [contrast(*normal(rng, s, m, [0, a])) for a in (t, -t)]


def reflected(rng):
    s, m, t = pair(rng)
    out = []
    for a in (t, -t):
        _, R = view(rng, s, m, a)
        out.append(contrast(power(R, LEFT), power(R, RIGHT)))
    return out


def many_sheets(rng):
    n = rng.integers(3, 7)
    s, m = [sheet(rng) for _ in range(n)], media(rng, n)
    angles = np.r_[0, rng.uniform(-90, 90, n - 1)] * D2R
    return [contrast(*normal(rng, s, m, sign * angles)) for sign in (1, -1)]


def patches(rng, change=False):
    """Two to five thickness patches that add in power."""
    s, m, t = pair(rng)
    n = rng.integers(2, 6)
    scales, weight = rng.uniform(.8, 1.2, (n, 2)), rng.dirichlet(np.ones(n))
    other = rng.dirichlet(np.ones(n)) if change else weight
    out = []
    for a, w in ((t, weight), (-t, other)):
        total = sum(q * np.array(normal(rng, [[(e, d * f) for e, d in layers] for layers, f in zip(s, scale)], m, [0, a]))
                    for q, scale in zip(w, scales))
        out.append(contrast(*total))
    return out


def in_plane_beam(rng):
    """Oblique beam inside the mirror plane of the entrance sheet."""
    s, m, t = pair(rng)
    xi = np.sin(rng.uniform(1, 70) * D2R)
    out = []
    for a in (t, -t):
        T, _ = view(rng, s, m, a, xi)
        out.append(contrast(power(T, LEFT), power(T, RIGHT)))
    return out


def centred_cone(rng):
    """Rays placed symmetrically about the mirror plane, powers added."""
    s, m, t = pair(rng)
    xi = np.sin(rng.uniform(5, 60) * D2R)
    half = rng.uniform(0, 180, 3) * D2R
    out = []
    for a in (t, -t):
        rays = [view(rng, s, m, a, xi, q)[0] for q in (*half, *-half)]
        out.append(contrast(*(sum(power(T, state) for T in rays) for state in (LEFT, RIGHT))))
    return out


def crossed_axes(rng):
    """Achiral sheets whose refraction and absorption axes are not parallel: no vertical mirror."""
    s, m, t = pair(rng, mirror=False)
    return [contrast(*normal(rng, s, m, [0, a])) for a in (t, -t)]


def elliptical(rng):
    """Up to 20% linear polarization, fixed to the entrance sheet."""
    s, m, t = pair(rng)
    states = []
    for hand in (1, -1):
        share, axis = rng.uniform(.05, .2), rng.uniform(0, np.pi)
        a, b = np.sqrt((1 + share * np.cos(2 * axis)) / 2), np.sqrt((1 - share * np.cos(2 * axis)) / 2)
        u = np.clip(share * np.sin(2 * axis) / (2 * a * b), -1, 1)
        states.append(np.array([a, b * (u + 1j * hand * np.sqrt(1 - u * u))]))
    out = []
    for a in (t, -t):
        T, _ = scatter(stack(s, [0, a], m))
        out.append(contrast(*(power(T, state) for state in states)))
    return out


def tilted_beam(rng):
    """One ray 10 degrees off normal, 45 degrees out of the entrance mirror plane."""
    s, m, t = pair(rng)
    out = []
    for a in (t, -t):
        T, _ = view(rng, s, m, a, np.sin(10 * D2R), 45 * D2R)
        out.append(contrast(power(T, LEFT), power(T, RIGHT)))
    return out


def magnetized(rng):
    """Magnetization along the beam reverses under the mirror. Gyration 0.1."""
    s, m, t = pair(rng)
    gyration = .1 * np.array([[0, 1j, 0], [-1j, 0, 0], [0, 0, 0]])
    s = [[(e + gyration, d) for e, d in layers] for layers in s]
    return [contrast(*normal(rng, s, m, [0, a])) for a in (t, -t)]


def misplaced(rng):
    """The second setting is 1 degree off."""
    s, m, t = pair(rng)
    return [contrast(*normal(rng, s, m, [0, a])) for a in (t, -t + D2R)]


INSIDE = dict(two_sheets=two_sheets, reflected_power=reflected, three_to_six_sheets=many_sheets,
              fixed_thickness_patches=patches, oblique_in_mirror_plane=in_plane_beam, centred_cone=centred_cone)
OUTSIDE = dict(crossed_absorption_axes=crossed_axes, elliptical_light=elliptical, tilted_single_ray=tilted_beam,
               patch_weights_change=lambda rng: patches(rng, True), magnetized_sheets=magnetized,
               one_degree_misplacement=misplaced)


def angular_law(rng):
    """Eq. (2) for two slabs with common linear axes, against a direct solve of the cavity."""
    def disk(limit):
        return np.sqrt(rng.uniform(0, limit, 2)) * np.exp(2j * np.pi * rng.random(2))
    r, s, t, u = disk(.98), disk(.98), disk(1), disk(1)
    t, u = t * np.sqrt(1 - abs(r)**2), u * np.sqrt(1 - abs(s)**2)
    theta = np.linspace(-np.pi / 2, np.pi / 2, 61)
    total = []
    for a in theta:
        R = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
        x = np.linalg.solve(np.eye(2) - np.diag(r) @ R.T @ np.diag(s) @ R, np.diag(t))
        J = np.diag(u) @ R @ x
        total.append([power(J, LEFT), power(J, RIGHT)])
    C = contrast(*np.array(total).T)
    # 2 |D|^2 T = m + n cos 2theta +- p sin 2theta, from the four entries of the adjugate
    e = np.array([[u[0] * t[0] * (1 - r[1] * s[1]), u[0] * t[1] * (1 - r[0] * s[1])],
                  [u[1] * t[0] * (1 - r[1] * s[0]), u[1] * t[1] * (1 - r[0] * s[0])]])
    A, B = (abs(np.diag(e))**2).sum(), abs(e[0, 1])**2 + abs(e[1, 0])**2
    p = (e[0, 0] * e[0, 1].conj() - e[1, 1].conj() * e[1, 0]).imag
    alpha, beta = 2 * p / (A + B), (A - B) / (A + B)
    law = alpha * np.sin(2 * theta) / (1 + beta * np.cos(2 * theta))
    # The same two numbers from two sheets without reflection.
    D2 = (1 + np.hypot(alpha, beta)) / 2
    D1 = beta / D2
    phase = -np.arcsin(alpha / (D2 * np.sqrt(1 - D1**2)))
    plain = []
    for a in theta:
        R = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
        J = np.diag(np.sqrt([1 + D2, 1 - D2])) @ R @ np.diag([np.sqrt(1 + D1), np.sqrt(1 - D1) * np.exp(1j * phase)])
        plain.append(contrast(power(J, LEFT), power(J, RIGHT)))
    return abs(C - law).max(), abs(np.array(plain) - law).max(), np.hypot(alpha, beta), alpha, beta


def solver_checks(rng):
    """Uniform slab against the Airy formula and energy conservation in lossless stacks."""
    airy = energy = 0.
    for _ in range(100):
        n, d, xi = rng.uniform(1.2, 4) + 1j * rng.uniform(0, 1), rng.uniform(5, 300), rng.uniform(0, .95)
        T, _ = scatter([(n * n * np.eye(3), d)], xi)
        q = [np.sqrt(v * v - xi * xi + 0j) for v in (1., n, 1.45)]
        for k, Y in enumerate(([1 / q[0], n * n / q[1], 1.45**2 / q[2]], q)):
            r1, r2 = (Y[0] - Y[1]) / (Y[0] + Y[1]), (Y[1] - Y[2]) / (Y[1] + Y[2])
            z = np.exp(1j * K0 * q[1] * d)
            amplitude = 4 * Y[0] * Y[1] / (Y[0] + Y[1]) / (Y[1] + Y[2]) * z / (1 + r1 * r2 * z * z)
            airy = max(airy, abs(abs(T[k, k])**2 - abs(amplitude)**2 * (Y[2] / Y[0]).real))
        s, m, t = pair(rng)
        s = [[(e.real + 0j, d) for e, d in layers] for layers in s]
        T, R = scatter(stack(s, [0, t], m), xi, 1.)
        energy = max(energy, abs(T.conj().T @ T + R.conj().T @ R - np.eye(2)).max())
    return dict(airy=airy, energy=energy)


def reflectance(n):
    """Unpolarized reflectance of the stacks behind two_sheets."""
    rng, out = np.random.default_rng(2026), []
    for _ in range(n):
        s, m, t = pair(rng)
        for a in (t, -t):
            _, R = view(rng, s, m, a)
        out.append((abs(R)**2).sum() / 2)
    return out


def sample(seed, name, n):
    rng = np.random.default_rng(2026 + seed)
    return np.array([{**INSIDE, **OUTSIDE}[name](rng) for _ in range(n)])


def run(n):
    result, points = {}, []
    names = [*INSIDE, *OUTSIDE]
    with ProcessPoolExecutor(6) as pool:
        samples = list(pool.map(sample, range(len(names)), names, [n] * len(names)))
    for name, C in zip(names, samples):
        even = abs(C.sum(1)) / 2
        assert np.isfinite(C).all()
        result[name] = dict(inside=name in INSIDE, stacks=n, median_abs_contrast=float(np.median(abs(C[:, 0]))),
                            median_even=float(np.median(even)), max_even=float(even.max()))
        points += [dict(case=name, plus=f'{a:.6f}', minus=f'{b:.6f}', even=f'{e:.2e}')
                   for (a, b), e in zip(C[:SHOWN], even)]
    R = reflectance(n)
    result['two_sheets']['reflectance_median_max'] = [float(np.median(R)), float(max(R))]
    rng = np.random.default_rng(1869)
    law = np.array([angular_law(rng) for _ in range(n)])
    result['angular_law'] = dict(stacks=n, max_error=float(law[:, 0].max()), max_error_without_reflection=float(law[:, 1].max()),
                                 max_radius=float(law[:, 2].max()))
    result['solver'] = solver_checks(np.random.default_rng(7))
    return result, points


def check(result):
    for name, r in result.items():
        if 'inside' in r:
            assert r['median_abs_contrast'] > .005, name
            assert r['max_even'] < 1e-11 if r['inside'] else r['median_even'] > 1e-4, name
    law = result['angular_law']
    assert max(law['max_error'], law['max_error_without_reflection']) < 1e-11 and law['max_radius'] < 1
    assert max(result['solver'].values()) < 1e-11


if __name__ == '__main__':
    full = {'--full', '--write'} & set(sys.argv)
    result, points = run(N if full else SHORT)
    check(result)
    if '--write' in sys.argv:
        (OUT / 'mirror.json').write_text(json.dumps(result, indent=1) + '\n')
        with (OUT / 'mirror_points.csv').open('w') as f:
            w = csv.DictWriter(f, fieldnames=points[0], lineterminator='\n')
            w.writeheader()
            w.writerows(points)
    saved = json.loads((OUT / 'mirror.json').read_text())
    check(saved)
    assert saved.keys() == result.keys()
    with (OUT / 'mirror_points.csv').open() as f:
        rows = {name: [r for r in csv.DictReader(f.seek(0) or f) if r['case'] == name] for name in {**INSIDE, **OUTSIDE}}
    for name, old in rows.items():
        new = [r for r in points if r['case'] == name]
        assert len(old) == SHOWN
        assert len(new) == SHOWN
        for key in ('plus', 'minus'):
            np.testing.assert_allclose([float(r[key]) for r in new], [float(r[key]) for r in old], atol=2e-6, rtol=0)
        a, b = ([float(r['even']) for r in z] for z in (new, old))
        if name in OUTSIDE:
            np.testing.assert_allclose(a, b, rtol=.006, atol=1e-13)
        else:  # rounding errors, which may differ between machines
            assert max(b) < 1e-12 and .2 < np.median(b)/np.median(a) < 5
    if full:
        for name in rows:
            assert saved[name]['stacks'] == N
            for key in ('median_abs_contrast', *(() if name in INSIDE else ('median_even', 'max_even'))):
                np.testing.assert_allclose(result[name][key], saved[name][key], rtol=1e-6)
        np.testing.assert_allclose(result['two_sheets']['reflectance_median_max'], saved['two_sheets']['reflectance_median_max'], rtol=1e-6)
    n = result['two_sheets']['stacks']
    print(f"PASS mirror theorem: {len(INSIDE) * n} pairs in {len(INSIDE)} mirror-related groups, largest even part "
          f"{max(result[k]['max_even'] for k in INSIDE):.1e}. {len(OUTSIDE)} changed comparisons all give nonzero medians. "
          f"Angular law on {n} cavities within {result['angular_law']['max_error']:.1e}")
