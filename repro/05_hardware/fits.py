"""Fit A (material-free): each wavelength has its own free bilayer (D1,D2,phase); an effect adds few shared numbers."""

import numpy as np
from data import A, W, even
from scipy.optimize import least_squares

D2R = np.pi / 180
L36 = W[:, None]
TH = A[None]


def quartz_dn(l):  # Ghosh 1999 dispersion of crystal quartz, l in nm
    x = (np.asarray(l) / 1000) ** 2
    no = np.sqrt(1.28604141 + 1.07044083 * x / (x - 1.00585997e-2) + 1.10202242 * x / (x - 100))
    ne = np.sqrt(1.28851804 + 1.09509924 * x / (x - 1.02101864e-2) + 1.15662475 * x / (x - 100))
    return ne - no


def plate(delta, p, f):
    """Stokes after polarizer at azimuth p and retarder: the axis f has phase delta relative to its orthogonal axis (slow axis for positive delta), all rad."""
    c, s = np.cos(2 * f), np.sin(2 * f)
    a, b = np.cos(2 * p), np.sin(2 * p)
    q = a * c + b * s
    u = -a * s + b * c  # frame of plate
    u2, v = u * np.cos(delta), -u * np.sin(delta)
    return q * c - u2 * s, q * s + u2 * c, v


def row(D1, D2, ph, th):
    c, s = np.cos(2 * th), np.sin(2 * th)
    r = np.sqrt(1 - D1**2)
    return 1 + D1 * D2 * c, D1 + D2 * c, r * np.cos(ph) * D2 * s, r * np.sin(ph) * D2 * s


def signal(R, S, az):
    c, s = np.cos(2 * az), np.sin(2 * az)
    return R[0] + R[1] * (S[0] * c + S[1] * s) + R[2] * (-S[0] * s + S[1] * c) + R[3] * S[2]


# effect: name -> (parameter names, first range, wider range), our assumptions; angles in deg

EFF = {
    "none": ([], [], []),
    "origin": (["origin"], [2], [5]),
    "gain": (["g"], [0.02], [0.05]),
    "plate_turned": (["p", "d0", "d1"], [90, 5, 5], [90, 10, 10]),  # polarizer fixed, plate turned +-45
    "polariser_turned": (["p", "d0", "d1"], [90, 5, 5], [90, 10, 10]),  # plate fixed, polarizer turned +-45
    "plate_azimuth": (["p", "d0", "d1", "ea", "eb"], [90, 5, 5, 1, 1], [90, 10, 10, 3, 3]),
    "zero_order_turned": (["p", "l0"], [90, 75], [90, 75]),
    "zero_order_pol": (["p", "l0"], [90, 75], [90, 75]),
    "angle_scatter": (["a%d" % i for i in range(12)], [1] * 12, [3] * 12),
}
DA = np.zeros(12)  # fixed per-assembly angle corrections (deg), e.g. from the photographs


def model(x, names, rot, cfg):
    D1, D2, ph = x[:36, None], x[36:72, None], x[72:108, None]
    q = dict(zip(names, x[108:]))
    g = lambda k: q.get(k, 0.0)
    th = (
        (TH + DA) * D2R
        + g("origin") * D2R
        + (np.array([g("a%d" % i) for i in range(12)]) * D2R if "a0" in q else 0)
    )
    R = row(D1, D2, ph, th)
    az = rot * th
    p = g("p") * D2R
    if "l0" in q:
        l0 = 575 + q["l0"]
        de = np.pi / 2 * l0 / L36 * quartz_dn(L36) / quartz_dn(l0)
    else:
        de = np.pi / 2 + (g("d0") + g("d1") * (L36 - 587.5) / 87.5) * D2R
    f = np.pi / 4
    if cfg == "pol":
        Sa = plate(de, p + f + g("ea") * D2R, p)
        Sb = plate(de, p - f + g("eb") * D2R, p)
    else:
        Sa = plate(de, p, p - f + g("ea") * D2R)
        Sb = plate(de, p, p + f + g("eb") * D2R)
    if not ("d0" in q or "l0" in q):
        Sa, Sb = (0.0, 0.0, 1.0), (0.0, 0.0, -1.0)
    a, b = signal(R, Sa, az), signal(R, Sb, az)
    G = g("g")
    C = ((1 + G) * a - (1 - G) * b) / ((1 + G) * a + (1 - G) * b)
    return C


def score(C, y):
    e, m = even(y), even(C)
    r = e - m
    ok = np.isfinite(r)
    return dict(
        even_removed=float(1 - (r[ok] ** 2).sum() / (e[ok] ** 2).sum()),
        even_rms=float(np.sqrt((r[ok] ** 2).mean())),
        all_rms=float(np.sqrt(np.nanmean((C - y) ** 2))),
        res0_90=[float(np.sqrt(np.nanmean((C[:, i] - y[:, i]) ** 2))) for i in (6, 0)],
    )


def run(
    y,
    h,
    parts,
    level=1,
    rot=0,
    cfg="plate",
    starts=6,
    seed=0,
):
    names, bd = [], []
    for e in parts:
        names += EFF[e][0]
        bd += EFF[e][level]
    bd = np.array(bd, float)
    w = np.sqrt(h**2 + 0.01**2)
    ok = np.isfinite(y)
    rng = np.random.default_rng(seed)
    best = None
    use = ok
    neg = (
        np.array([0.0 if n[0] == "b" and n[1:].isdigit() else -1.0 for n in names])
        if names
        else np.zeros(0)
    )
    lo = np.r_[-0.999 * np.ones(72), -np.pi * np.ones(36) * 1.5, bd * neg]
    hi = np.r_[0.999 * np.ones(72), np.pi * np.ones(36) * 1.5, bd]

    def f(x):
        r = ((model(x, names, rot, cfg) - y) / w)[use]
        r = np.r_[r, 1e-3 * x[:36], 1e-3 * x[72:108]]
        return r

    # sparsity: a wavelength's own three numbers touch only that row
    ri = np.where(use)[0]

    def jac(x):
        f0 = f(x)
        J = np.zeros((len(f0), len(x)))
        st = 1e-6
        for k in range(3):  # all wavelengths perturbed together
            z = x.copy()
            s = np.where(z[36 * k : 36 * k + 36] + st < hi[36 * k : 36 * k + 36], st, -st)
            z[36 * k : 36 * k + 36] += s
            d = f(z) - f0
            J[np.arange(len(ri)), ri + 36 * k] = d[: len(ri)] / s[ri]
        n = len(ri)
        J[np.arange(n, n + 36), np.arange(36)] = 1e-3
        J[np.arange(n + 36, n + 72), np.arange(72, 108)] = 1e-3
        for j in range(108, len(x)):
            z = x.copy()
            s = st if z[j] + st < hi[j] else -st
            z[j] += s
            J[:, j] = (f(z) - f0) / s
        return J

    for k in range(starts):
        x0 = np.r_[
            rng.uniform(-0.4, 0.4) * np.ones(36),
            rng.choice([-1, 1]) * rng.uniform(0.5, 0.95) * np.ones(36),
            rng.choice([-1, 1]) * rng.uniform(0.8, 2.3) * np.ones(36),
            np.where(neg == 0, rng.uniform(0.1, 0.8, len(names)), rng.uniform(-0.8, 0.8, len(names))) * bd,
        ]
        # odd part of the data is positive for th>0: choose the phase sign that agrees
        x0[72:108] = abs(x0[72:108]) * np.sign(x0[36])
        s = least_squares(
            f,
            x0,
            jac=jac,
            bounds=(lo, hi),
            x_scale=np.r_[np.ones(108), np.maximum(bd, 1e-9)],
            max_nfev=80,
            ftol=1e-7,
            xtol=1e-7,
            gtol=1e-7,
        )
        if best is None or s.cost < best.cost:
            best = s
    C = model(best.x, names, rot, cfg)
    o = score(C, y)
    o.update(
        chi2=float(2 * best.cost),
        n=int(use.sum()),
        shared=len(names),
        par=dict(zip(names, best.x[108:].round(4).tolist())),
        D1=best.x[:36:7].round(2).tolist(),
        D2=best.x[36:72:7].round(2).tolist(),
        phase=np.rad2deg(best.x[72:108:7]).round(0).tolist(),
    )
    return o, C, best.x
