"""Fit B: published tensor, thickness free within +-10 %. Compares the even part (five +- pairs) and the 0 and -90 deg panels."""

import numpy as np
from data import A, W, even, odd, s20
from fits import D2R, plate, quartz_dn, score, signal
from optics import bilayer_row
from scipy.optimize import least_squares

y, h = s20()
L36 = W[:, None]


def rows(d1, d2, phi, gap=0.0, ng=1.0, sc=(1, 1)):
    # phi: twist between like axes (deg), shape (36 or 1, 12)
    m = bilayer_row(L36, phi, d1, d2, gap=gap, ngap=ng, scale=sc)
    return [m[..., k] for k in range(4)]


def twist(lab, conv):
    return 90 - lab if conv == "90-" else lab


def predict(q, conv, rot, cfg, per=None):
    lab = A[None] + q.get("origin", 0) + (per if q.get("_per") == "a" else 0)
    ph = twist(lab, conv)
    k = dict(gap=0.0, ng=1.0)
    d1, d2, sc = q["d1"], q["d2"], (1, 1)
    if q.get("_per") in ("gap1", "gap1.5"):
        k = dict(gap=np.maximum(per, 0)[None], ng=1.0 if q["_per"] == "gap1" else 1.5)
    if q.get("_per") == "thick1":
        d1 = d1 + per[None]
    if q.get("_per") == "thick2":
        d2 = d2 + per[None]
    if q.get("_per") == "strain1":
        sc = (1 + per[None], 1)
    if q.get("_per") == "strain2":
        sc = (1, 1 + per[None])
    R = rows(d1, d2, ph, sc=sc, **k)
    az = 0 if rot == 0 else -ph * D2R * rot
    p = q.get("p", 0) * D2R
    if "l0" in q:
        de = np.pi / 2 * (575 + q["l0"]) / L36 * quartz_dn(L36) / quartz_dn(575 + q["l0"])
    else:
        de = np.pi / 2 + (q.get("e0", 0) + q.get("e1", 0) * (L36 - 587.5) / 87.5) * D2R
    f = np.pi / 4
    ea, eb = q.get("ea", 0) * D2R, q.get("eb", 0) * D2R
    if cfg == "pol":
        Sa, Sb = plate(de, p + f + ea, p), plate(de, p - f + eb, p)
    else:
        Sa, Sb = plate(de, p, p - f + ea), plate(de, p, p + f + eb)
    Sa, Sb = Sb, Sa  # so that a is the V>0 state, as in the no-plate baseline
    if not any(z in q for z in ("e0", "l0")):
        Sa, Sb = (0.0, 0.0, 1.0), (0.0, 0.0, -1.0)
    a, b = signal(R, Sa, az), signal(R, Sb, az)
    if q.get("_per") == "stray":
        a, b = a + np.maximum(per, 0)[None], b + np.maximum(per, 0)[None]
    g = q.get("g", 0)
    C = ((1 + g) * a - (1 - g) * b) / ((1 + g) * a + (1 - g) * b)
    return C


def evec(C):
    return np.concatenate([even(C), C[:, [6, 0]]], 1)


def run(
    shared,
    bd,
    conv="90-",
    rot=0,
    cfg="plate",
    base=(70, 230),
    per=None,
    perb=0,
    sgn=1,
    starts=4,
    seed=0,
    wl=slice(None),
    free_d=True,
):
    n = len(shared)
    bd = np.array(bd, float)
    rng = np.random.default_rng(seed)
    E = evec(y)
    w = np.sqrt(np.nanmean(h) ** 2 / 2 + 0.01**2)
    best = None
    one = per in ("gap1", "gap1.5", "stray")
    m = 12 if per else 0
    lo = np.r_[[0.9, 0.9], -bd, (np.zeros(m) if one else -perb * np.ones(m))]
    hi = np.r_[[1.1, 1.1], bd, perb * np.ones(m)]
    if not free_d:
        lo[:2], hi[:2] = 0.9999, 1.0001

    def full(x):
        q = dict(zip(shared, x[2 : 2 + n]), d1=base[0] * x[0], d2=base[1] * x[1], _per=per)
        return sgn * predict(q, conv, rot, cfg, x[2 + n :] if per else None)

    ok = np.isfinite(E)
    mk = np.zeros_like(ok)
    mk[wl] = True
    use = ok & mk
    f = lambda x: ((evec(full(x)) - E) / w)[use]
    for k in range(starts):
        x0 = lo + (hi - lo) * rng.uniform(0.1, 0.9, len(lo))
        s = least_squares(
            f, x0, bounds=(lo, hi), x_scale=np.maximum(hi - lo, 1e-9), max_nfev=40, ftol=1e-6, xtol=1e-6
        )
        if best is None or s.cost < best.cost:
            best = s
    C = full(best.x)
    o = score(C, y)
    o.update(
        chi2=float(2 * best.cost),
        npar=len(lo),
        d=[float(base[0] * best.x[0]), float(base[1] * best.x[1])],
        par=dict(zip(shared, best.x[2 : 2 + n].round(3).tolist())),
        per=best.x[2 + n :].round(3).tolist(),
    )
    o["odd_rms"] = float(np.sqrt(np.nanmean((odd(C) - odd(y)) ** 2)))
    if wl != slice(None):
        r = evec(C) - E
        hold = ok & ~mk
        o["holdout_removed"] = float(1 - (r[hold] ** 2).sum() / (E[hold] ** 2).sum())
    return o, C


SH = {
    "origin": (["origin"], [2], [5]),
    "gain": (["g"], [0.02], [0.05]),
    "plate": (["p", "e0", "e1"], [90, 5, 5], [90, 10, 10]),
    "plate_az": (["p", "e0", "e1", "ea", "eb"], [90, 5, 5, 1, 1], [90, 10, 10, 3, 3]),
    "zero": (["p", "l0"], [90, 75], [90, 75]),
}


def add(*k):
    return tuple(sum((SH[j][i] for j in k), []) for i in range(3))


PER = {
    "a": (1, 3),
    "gap1": (10, 30),
    "gap1.5": (10, 30),
    "thick1": (4, 10),
    "thick2": (4, 10),
    "stray": (0.05, 0.15),
    "strain1": (0.02, 0.05),
    "strain2": (0.02, 0.05),
}
