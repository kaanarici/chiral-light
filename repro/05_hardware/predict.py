"""Table 3. Rotate the stack in the fixed incident Stokes frame."""

import numpy as np
from fits import D2R, plate, signal
from optics import bilayer_row

w = np.array([500.0, 550.0, 600.0, 650.0])
psi = np.arange(0, 180, 15.0)


def cd(Th, d1, d2, S, ps):
    m = bilayer_row(w[:, None], np.atleast_1d(Th)[None], d1, d2)
    R = [m[..., k] for k in range(4)]
    a, b = signal(R, S[0], -ps * D2R), signal(R, S[1], -ps * D2R)
    return (a - b) / (a + b)


def predict(inputs):
    out = {}
    sol = []
    for name, o in inputs.items():
        if "q_u" in o:
            S = [
                tuple(np.interp(w, [500, 600, 675], o["q_u"][n][c])[:, None] for c in (0, 1)) for n in "LR"
            ]
            sol.append(
                (name, [(q, u, s * np.sqrt(1 - q * q - u * u)) for (q, u), s in zip(S, (1, -1))], o["d"])
            )
        else:
            q = o["par"]
            p = q["p"] * D2R
            de = np.pi / 2 + (q["e0"] + q["e1"] * (w[:, None] - 587.5) / 87.5) * D2R
            f = np.pi / 4
            sol.append(
                (name, [plate(de, p, p + f + q["eb"] * D2R), plate(de, p, p - f + q["ea"] * D2R)], o["d"])
            )
    rows = []
    for n, S, d in sol:
        lin = [np.hypot(s[0], s[1]).ravel() for s in S]
        s187 = np.array([cd(0.0, 187.0, 1e-6, S, p)[:, 0] for p in psi])
        s43 = np.array([cd(0.0, 43.0, 1e-6, S, p)[:, 0] for p in psi])
        tw = {l: np.array([cd(90 - l, *d, S, p)[:, 0] for p in psi]) for l in (-45, 45)}
        e0 = (tw[45][0] + tw[-45][0]) / 2
        j = 6
        eav = ((tw[45][0] + tw[45][j]) + (tw[-45][0] + tw[-45][j])) / 4
        averaged = {}
        for l in (45, -45):
            m = bilayer_row(w, 90 - l, *d)
            R = [m[..., k] for k in range(4)]
            # Add the powers at 0 and 90 degrees for each hand before forming the contrast.
            a, b = (sum(signal(R, [np.ravel(v) for v in s], -p * D2R) for p in (0, 90)) for s in S)
            averaged[l] = (a - b) / (a + b)
        rows.append(
            dict(
                name=n,
                linear_part_600=[float(l[2]) for l in lin],
                single187_swing=float(np.ptp(s187[:, 2])),
                single43_swing=float(np.ptp(s43[:, 2])),
                m45=float(tw[-45][0][2]),
                m45_turned90=float(tw[-45][j][2]),
                p45=float(tw[45][0][2]),
                p45_turned90=float(tw[45][j][2]),
                swing_m45=float(np.ptp(tw[-45][:, 2])),
                swing_p45=float(np.ptp(tw[45][:, 2])),
                even_before=e0.tolist(),
                even_after_90_average=eav.tolist(),
                even_after_90_power_average=((averaged[45] + averaged[-45]) / 2).tolist(),
            )
        )
    out["polarization"] = rows
    # unpolarised transmission at +-45 for film-change explanations
    T = lambda d1, d2, l: bilayer_row(600.0, 90 - l, d1, d2)[0]
    out["thickness"] = {
        "T +45 / T -45 for d1 60 vs 80 nm": float(T(60.0, 230.0, 45) / T(80.0, 230.0, -45)),
        "C +45, -45": [
            float((lambda m: m[3] / m[0])(bilayer_row(600.0, 90 - l, d, 230.0)))
            for l, d in ((45, 60.0), (-45, 80.0))
        ],
    }
    t = T(70.0, 230.0, 45.0)
    out["stray"] = {
        "share needed to turn 0.732 into 0.500, of incident": float(t * (0.732 / 0.5 - 1)),
        "bilayer T600": float(t),
    }
    return out


def summaries(fits):
    """Best score per error and range, and the test with planted errors."""
    z = fits["zhang"]
    best = {}
    for label, score in z["sweep"].items():
        effect, level, *layout = label.split()
        key = effect + " " + level
        if key not in best or score[0] > best[key][0]:
            best[key] = score
    null = z["scatter"]
    reference = z["controls"]["linear 0.3"][0]
    p = (1 + sum(v >= reference for v in null)) / (len(null) + 1)
    expected = {
        "origin 2": "origin rot0",
        "gain .02": "gain rot0",
        "plate 5 fixed": "plate_turned rot0",
        "polariser 5 fixed": "polariser_turned rot0",
        "polariser 5 rotating": "polariser_turned rot1",
    }
    wins = sum(z["planted"][k] == v for k, v in expected.items())
    return dict(best=best, scatter=[len(null), max(null), reference, p], recovered=wins)
