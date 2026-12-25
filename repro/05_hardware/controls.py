"""Independent controls for S20 fits and for other stacks from the same paper."""

import csv
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from data import LOCAL, A, even, odd, s20
from fits import D2R, model, run, signal
from optics import bilayer_row
from PIL import Image


def planted():
    y, h = s20()
    out = {}
    # planted effects and null: bilayer = best 'none' fit, noise = reading error, then rank single effects
    _, _, x0 = run(y, h, ["none"], 1, starts=3)
    rng = np.random.default_rng(11)
    ns = lambda C: np.where(np.isfinite(y), C + rng.normal(0, h / 2), np.nan)
    cand = [
        ("origin", 0, "plate"),
        ("gain", 0, "plate"),
        ("plate_turned", 0, "plate"),
        ("polariser_turned", 0, "pol"),
        ("polariser_turned", 1, "pol"),
        ("angle_scatter", 0, "plate"),
    ]
    x0 = x0[:108]
    truth = {
        "null": ([], [], 0, "plate"),
        "origin 2": (["origin"], [2.0], 0, "plate"),
        "gain .02": (["g"], [0.02], 0, "plate"),
        "plate 5 fixed": (["p", "d0", "d1"], [40.0, 5.0, 1.0], 0, "plate"),
        "polariser 5 fixed": (["p", "d0", "d1"], [40.0, 5.0, 1.0], 0, "pol"),
        "polariser 5 rotating": (["p", "d0", "d1"], [40.0, 5.0, 1.0], 1, "pol"),
    }
    for n, (nm, v, r, c) in truth.items():
        s = ns(model(np.r_[x0, v], nm, r, c))
        res = {}
        for e, rr, cc in cand:
            o, _, _ = run(s, h, [e], 1, rr, cc, starts=3)
            res["%s rot%d" % (e, rr)] = round(o["chi2"])
        out[n] = min(res, key=res.get)
    return out


def measurements():
    y, h = s20()
    rms = lambda z: np.sqrt(np.nanmean(z**2))
    result = dict(
        even=rms(even(y)),
        odd=rms(odd(y)),
        ratio=rms(even(y)) / rms(odd(y)),
        floor=np.nanmean(h) / 2**0.5 / rms(odd(y)),
        zero=rms(y[:, 6]),
    )
    G = np.arange(-10, 10.01, 0.1)

    def s20o(o):
        th = np.deg2rad(A + o)
        r = []
        for y_ in y:
            g = np.isfinite(y_)
            X = np.c_[np.sin(2 * th), -y_ * np.cos(2 * th)][g]
            c = np.linalg.lstsq(X, y_[g], rcond=None)[0]
            r.append((c[0] * np.sin(2 * th[g]) / (1 + c[1] * np.cos(2 * th[g])) - y_[g]))
        return np.sqrt(np.mean(np.concatenate(r) ** 2)), [np.sqrt(np.mean(q**2)) for q in r]

    errors = np.array([s20o(o)[0] for o in G])
    result["shared_origin"] = [G[errors.argmin()], errors[100], errors.min()]
    for d1, d2 in ((70, 230), (230, 70)):
        # Minimize the odd-part discrepancy over the thickness grid and both sign conventions.
        candidates = []
        for phi in (90 - A, A):
            m = bilayer_row(np.arange(500, 676, 5)[:, None], phi, d1, d2)
            if d1 == 70 and np.array_equal(phi, 90 - A):
                result["nominal"] = rms(odd(m[..., 3] / m[..., 0]) - odd(y))
            for a in np.linspace(0.9, 1.1, 11):
                for b in np.linspace(0.9, 1.1, 11):
                    m = bilayer_row(np.arange(500, 676, 5)[:, None], phi, d1 * a, d2 * b)
                    candidates.extend(rms(sign * odd(m[..., 3] / m[..., 0]) - odd(y)) for sign in (1, -1))
        result[str(d1) + " first"] = min(candidates)
    return result


def other_stacks(o):
    out = {}
    with tempfile.TemporaryDirectory() as tmp:
        prefix = Path(tmp) / "image"
        subprocess.run(
            ["pdfimages", "-f", "27", "-l", "27", "-png", LOCAL.parent / "moo_si.pdf", prefix], check=True
        )
        a = np.array(Image.open(str(prefix) + "-002.png").convert("RGB")).astype(int)

    def trace(a, x0, x1, l0, l1, y0, v0, y1, v1, col, tol, lam, ylim):
        r = []
        for l in lam:
            x = int(round(x0 + (l - l0) / (l1 - l0) * (x1 - x0)))
            s = a[ylim[0] : ylim[1], x - 4 : x + 5]
            m = abs(s - np.array(col)).max(-1) < tol
            yy = np.nonzero(m)[0]
            r.append(np.nan if len(yy) < 5 else v0 + (np.median(yy) + ylim[0] - y0) / (y1 - y0) * (v1 - v0))
        return np.array(r)

    # crop.png offset 1500, shown at 1/1.396: frame x 150->943, y 160 (1.0) -> 822 (-0.1)
    s = 2792 / 2000
    fx = [1500 + 151 * s, 1500 + 942 * s]
    fy = [160 * s, 822 * s]
    lam = np.arange(505, 676, 10.0)
    C90 = trace(
        a, *fx, 500, 700, fy[0], 1.0, fy[1], -0.1, (243, 170, 170), 14, lam, (int(660 * s), int(775 * s))
    )
    C0 = trace(
        a, *fx, 500, 700, fy[0], 1.0, fy[1], -0.1, (246, 198, 198), 10, lam, (int(700 * s), int(790 * s))
    )
    f = [
        r
        for r in csv.DictReader(open(LOCAL / "mo_fig4.csv"))
        if r["threshold"] == "52" and r["panel"] == "C" and int(r["nm"]) <= 675
    ]
    d = {(int(r["nm"]), int(r["angle"])): float(r["cd"]) for r in f}
    n4 = np.array(sorted({k[0] for k in d}), float)
    E4 = np.array([(d[k, 60] + d[k, -60]) / 2 for k in n4])

    def st(o, lam):
        r = []
        for n, sg in (("L", 1.0), ("R", -1.0)):
            q, u = [np.interp(lam, [500, 600, 675], v)[:, None] for v in o["q_u"][n]]
            r.append((q, u, sg * np.sqrt(np.maximum(0, 1 - q * q - u * u))))
        return r

    def cd(lam, Th, d1, d2, S, psi):
        m = bilayer_row(lam[:, None], np.atleast_1d(Th)[None], d1, d2)
        R = [m[..., k] for k in range(4)]
        x, y_ = signal(R, S[0], psi), signal(R, S[1], psi)
        return (x - y_) / (x + y_)

    psi = np.arange(0, 180, 2.0) * D2R
    r = []
    for p in psi:
        c = cd(n4, [60, -60], 55, 165, st(o, n4), p)
        r.append(np.sqrt(np.mean((c.mean(1) - E4) ** 2)))
    i = int(np.argmin(r))
    out["fig4c"] = dict(
        null_rms=float(np.sqrt(np.mean(E4**2))),
        best_rms=float(min(r)),
        median_rms=float(np.median(r)),
        azimuth=float(np.rad2deg(psi[i])),
    )
    r = []
    for p in psi:
        c = cd(lam, [0, 90], 63, 182, st(o, lam), p)
        r.append(np.sqrt(np.nanmean((c - np.stack([C0, C90], 1)) ** 2)))
    i = int(np.argmin(r))
    out["S19fit"] = dict(
        null_rms=float(np.sqrt(np.nanmean(np.stack([C0, C90]) ** 2))),
        best_rms=float(min(r)),
        median_rms=float(np.median(r)),
        azimuth=float(np.rad2deg(psi[i])),
    )
    return out
