"""How large must the error of the incoming polarization be? Generic: each of the two 'circular' states has a linear Stokes
part (q,u), linear in wavelength and then clipped to length M. A = free bilayer, B = published tensor. Layouts: first film fixed, second film fixed."""

import numpy as np
import tensor
from data import A, W, odd, s20
from fits import D2R, row, score, signal
from scipy.optimize import least_squares

y, h = s20()
x = ((W - 587.5) / 87.5)[:, None]


def states(p, M):
    v = np.tanh(p).reshape(2, 2, 2) * M / 2  # state, component, (constant, slope): |component|<=M
    out = []
    for k, s in ((0, 1.0), (1, -1.0)):
        q, u = (v[k, c, 0] + v[k, c, 1] * x for c in (0, 1))
        m = np.sqrt(q * q + u * u)
        f = np.minimum(1, M / np.maximum(m, 1e-12))
        q, u = q * f, u * f
        out.append((q, u, s * np.sqrt(1 - q * q - u * u)))
    return out


def ratio(R, S, az, g=0):
    a, b = signal(R, S[0], az), signal(R, S[1], az)
    return ((1 + g) * a - (1 - g) * b) / ((1 + g) * a + (1 - g) * b)


def tensor_(M, rot, starts=4, cols=None, origin=0.0, gb=0.0, seed=0):
    E = tensor.evec(y)
    w = np.sqrt(np.nanmean(h) ** 2 / 2 + 0.01**2)
    ok = np.isfinite(E)
    use = ok.copy()
    if cols is not None:
        use[:] = False
        use[:, cols] = ok[:, cols]
    rng = np.random.default_rng(seed)
    best = None

    def C(z):
        ph = 90 - A[None] - z[2] * origin
        R = tensor.rows(70 * z[0], 230 * z[1], ph)
        return ratio(R, states(z[4:], M), -ph * D2R if rot else 0.0, z[3] * gb)

    f = lambda z: np.r_[((tensor.evec(C(z)) - E) / w)[use], 0.02 * z[4:]]
    lo = np.r_[0.9, 0.9, -1, -1, -4 * np.ones(8)]
    hi = np.r_[1.1, 1.1, 1, 1, 4 * np.ones(8)]
    for _ in range(starts):
        s = least_squares(
            f,
            np.r_[rng.uniform(0.95, 1.05, 2), rng.uniform(-0.3, 0.3, 2), rng.normal(0, 0.7, 8)],
            bounds=(lo, hi),
            max_nfev=40,
            ftol=1e-6,
            xtol=1e-6,
        )
        if best is None or s.cost < best.cost:
            best = s
    c = C(best.x)
    o = score(c, y)
    o["odd_rms"] = float(np.sqrt(np.nanmean((odd(c) - odd(y)) ** 2)))
    o["d"] = [70 * best.x[0], 230 * best.x[1]]
    S = states(best.x[4:], M)
    o["q_u"] = {
        n: [[float(S[k][c_][i, 0]) for i in (0, 20, 35)] for c_ in (0, 1)] for k, n in ((0, "L"), (1, "R"))
    }
    return o, c


def fitA_(M, rot, starts=4, origin=0.0, seed=0):
    w = np.sqrt(h**2 + 0.01**2)
    ok = np.isfinite(y)
    rng = np.random.default_rng(seed)
    best = None
    ri = np.where(ok)[0]
    n = len(ri)

    def C(z):
        th = A[None] * D2R + z[108] * origin * D2R
        R = row(z[:36, None], z[36:72, None], z[72:108, None], th)
        return ratio(R, states(z[109:], M), rot * th if rot else 0.0)

    f = lambda z: np.r_[((C(z) - y) / w)[ok], 1e-3 * z[:36], 1e-3 * z[72:108], 0.02 * z[109:]]

    def jac(z):
        f0 = f(z)
        J = np.zeros((len(f0), len(z)))
        st = 1e-6
        for k in range(3):
            q = z.copy()
            s = np.where(q[36 * k : 36 * k + 36] > 0, -st, st)
            q[36 * k : 36 * k + 36] += s
            d = f(q) - f0
            J[np.arange(n), ri + 36 * k] = d[:n] / s[ri]
        J[np.arange(n, n + 36), np.arange(36)] = 1e-3
        J[np.arange(n + 36, n + 72), np.arange(72, 108)] = 1e-3
        for j in range(108, len(z)):
            q = z.copy()
            q[j] += (s := -st if q[j] > 0 else st)
            J[:, j] = (f(q) - f0) / s
        return J

    lo = np.r_[-0.999 * np.ones(72), -4.7 * np.ones(36), -1, -4 * np.ones(8)]
    for _ in range(starts):
        d2 = rng.choice([-1, 1])
        x0 = np.r_[
            rng.uniform(-0.4, 0.4) * np.ones(36),
            d2 * rng.uniform(0.5, 0.95) * np.ones(36),
            d2 * rng.uniform(0.8, 2.3) * np.ones(36),
            0,
            rng.normal(0, 0.7, 8),
        ]
        s = least_squares(f, x0, jac=jac, bounds=(lo, -lo), max_nfev=80, ftol=1e-7, xtol=1e-7)
        if best is None or s.cost < best.cost:
            best = s
    c = C(best.x)
    o = score(c, y)
    o["D2"] = float(np.mean(best.x[36:72]))
    o["phase_deg"] = np.rad2deg(best.x[72:108:7]).round(0).tolist()
    return o, c
