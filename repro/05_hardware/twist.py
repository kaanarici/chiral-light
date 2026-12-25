"""Numerical angular minimax fits. Each wavelength gets its own origin when free."""

import csv
import hashlib
import io
import zipfile

import numpy as np
import openpyxl
from data import LOCAL
from scipy.optimize import minimize


def sheet(b, name):
    w = openpyxl.load_workbook(b, data_only=True, read_only=True)
    s = [x for x in w.worksheets if x.title.strip() == name][0]
    return [r for r in s.iter_rows(values_only=True)]


con = lambda c: (10 ** (np.asarray(c, float) / 32980) - 1) / (10 ** (np.asarray(c, float) / 32980) + 1)


def emin(th, C, tol, free=False, span=15):
    "exact: a sin x - c b cos x = c solved in closed form; tolerance handled at the interval ends"
    t = np.radians(2 * np.asarray(th, float))
    C = np.asarray(C, float)
    tol = np.broadcast_to(tol, C.shape)

    def shift(al, be, z):
        x0 = t + np.radians(2 * z)
        f = al * np.sin(x0) / (1 + be * np.cos(x0))
        best = np.full(C.shape, 90.0)
        best[np.abs(f - C) <= tol] = 0
        for c in (C - tol, C + tol):
            r = np.hypot(al, c * be)
            s = np.where(r > 0, c / np.maximum(r, 1e-300), 9.0)
            ok = np.abs(s) <= 1
            y = np.arcsin(np.clip(s, -1, 1))
            p = np.arctan2(c * be, al)
            for x in (p + y, p + np.pi - y):
                w = np.abs((x - x0 + np.pi) % (2 * np.pi) - np.pi) / 2 * 180 / np.pi
                best = np.where(ok, np.minimum(best, w), best)
        return best.max() + (0 if al * al + be * be <= 1 else 100 * (al * al + be * be - 1))

    k = np.abs(C).argmax()
    A = C[k] / np.sin(t[k])
    S = []
    for al in A * np.linspace(0.8, 1.3, 26):
        for be in np.linspace(-0.7, 0.7, 29):
            for z in np.arange(-span, span + 0.1, 1.0) if free else (0.0,):
                S.append((shift(al, be, z), al, be, z))
    S.sort(key=lambda x: x[0])
    out = (99,)
    for s in S[:12]:
        fn = (
            (lambda p: shift(p[0] * A, p[1], p[2]) if abs(p[2]) <= span else 99)
            if free
            else (lambda p: shift(p[0] * A, p[1], 0.0))
        )
        x0 = [s[1] / A, s[2]] + ([s[3]] if free else [])
        n = len(x0)
        r = minimize(
            fn,
            x0,
            method="Nelder-Mead",
            options=dict(
                maxiter=500,
                xatol=1e-6,
                fatol=1e-6,
                initial_simplex=np.array(
                    [x0]
                    + [[x0[j] + (0.03 if j < 2 else 0.5) * (i == j) for j in range(n)] for i in range(n)]
                ),
            ),
        )
        if r.fun < out[0]:
            out = (float(r.fun), float(r.x[0] * A), float(r.x[1]), float(r.x[2]) if free else 0.0)
    return out


def markers():
    with (LOCAL / "mo_s20.csv").open() as f:
        rows = [
            r
            for r in csv.DictReader(f)
            if r["threshold"] == "100" and r["cd"] and abs(float(r["angle"])) < 89
        ]
    out = {}
    for nm in ("600", "650"):
        for kind in ("experiment", "calculation"):
            angles, values = map(
                np.array,
                zip(
                    *sorted(
                        (float(r["angle"]), float(r["cd"]))
                        for r in rows
                        if r["nm"] == nm and r["kind"] == kind
                    )
                ),
            )
            out[kind + " " + nm] = emin(angles, values, 0.0542 * np.abs(values) + 0.001, True)[0]
    return out


def scan(path):
    with path.open("rb") as f:
        if (
            hashlib.file_digest(f, "sha256").hexdigest()
            != "019e7485015e36a7517ff3b00779d8dc4aa617e0a1d0497e8e415c9646229bd1"
        ):
            raise ValueError("Unexpected Chu source archive")
    with zipfile.ZipFile(path) as z:

        def read(n, tab, a, b):
            R = sheet(io.BytesIO(z.read("Source Data/" + n + ".xlsx")), tab)
            return np.array([r[a:b] for r in R[1:] if isinstance(r[a], (int, float))], float)

        T = read("Supplementary Fig. 16", "Sheet1", 3, 16)
        angles = read("Supplementary Fig. 16", "Sheet1", 0, 2)[:, 0]
        rot = read("Supplementary Fig. 15", "Supplementary Fig. 15 b", 0, 14)
        single = read("Fig.3", "Fig. 3a", 0, 2)
    np.testing.assert_array_equal(angles, np.arange(-75, 91, 15))
    for a in (rot, single):
        np.testing.assert_array_equal(a[:, 0], T[:, 0])
    band = (T[:, 0] >= 500) & (T[:, 0] <= 750)
    R = con(rot[band, 1:])
    phi = np.radians(np.arange(0, 181, 15))
    X = np.stack([np.ones(13), np.cos(2 * phi), np.sin(2 * phi)], 1)
    mean = np.linalg.lstsq(X, R.T, rcond=None)[0][0]
    spread = np.median(np.ptp(R, axis=1) / 2 / abs(mean))
    floor = np.percentile(abs(single[band, 1]), 95)
    S = T[:, 1:]
    P, Q = S[:, 6:11], S[:, 4::-1]
    ratio = np.sqrt(np.mean((P + Q) ** 2) / np.mean((P - Q) ** 2))
    # Shared origin on every tenth strong spectrum, normalized by the global peak.
    F = S[(T[:, 0] >= 400) & (abs(S).max(1) > 0.3 * abs(S).max())][::10] / abs(S).max()

    def residual(o):
        t = np.deg2rad(angles) + np.deg2rad(o)
        u, v = np.sin(2 * t), np.cos(2 * t)
        errors = []
        for y in F:
            a, b = np.linalg.lstsq(np.c_[u, -y * v], y, rcond=None)[0]
            errors.append(a * u / (1 + b * v) - y)
        return np.sqrt(np.mean(np.square(errors)))

    grid = np.arange(-10, 10.01, 0.1)
    errors = np.array([residual(o) for o in grid])
    rows = {}
    for nm in range(500, 751, 50):
        c = con(S[T[:, 0] == nm][0])
        swapped = c.copy()
        swapped[[2, 8]] = c[[8, 2]]
        tol = 0.0542 * abs(c) + con(5.72)
        e, _, _, origin = emin(angles, c, tol, True)
        rows[str(nm)] = [
            emin(angles, c, tol)[0],
            e,
            origin,
            emin(angles, swapped, tol, True)[0],
        ]
    ranges = {
        k: [round(float(f(v)), 3) for f in (min, max)]
        for k, v in zip(("labelled_zero", "free_zero", "origin", "swapped_45"), zip(*rows.values()))
    }
    # Values per wavelength stay out of the output because the article allows no derivatives.
    return dict(
        ratio=round(float(ratio), 4),
        spread=round(float(spread), 4),
        floor_mdeg=round(float(floor), 2),
        shared=[round(float(grid[errors.argmin()]), 1), round(float(errors[100]), 3), round(float(errors.min()), 3)],
        ranges=ranges,
    )
