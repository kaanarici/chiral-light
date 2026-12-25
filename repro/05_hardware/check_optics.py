"""Known-solution tests of optics.py, each written without using its layer algebra."""

import numpy as np
from optics import D2R, bilayer_row, eps_xy, stack

out = {}
rng = np.random.default_rng(1)
# 1 isotropic absorbing slab, oblique, against Airy summation
w, n, d, no = 600.0, 2.3 + 0.4j, 130.0, 1.45
err = []
for th in (0, 20, 45, 70):
    xi = np.sin(th * D2R)
    J = stack([(n**2, n**2, n**2, 0.3, d)], w, xi, 1.0, no)
    q = [np.sqrt(m * m - xi * xi + 0j) for m in (1.0, n, no)]
    N = (1.0, n, no)
    t = {}
    for pol in "ps":
        Y = [N[i] ** 2 / q[i] if pol == "p" else q[i] for i in range(3)]
        r1, r2 = (Y[0] - Y[1]) / (Y[0] + Y[1]), (Y[1] - Y[2]) / (Y[1] + Y[2])
        t1, t2 = 2 * Y[0] / (Y[0] + Y[1]), 2 * Y[1] / (Y[1] + Y[2])
        z = np.exp(2j * np.pi * q[1] * d / w)
        t[pol] = abs(t1 * t2 * z / (1 + r1 * r2 * z * z)) ** 2 * (Y[2] / Y[0]).real
    err += [abs(abs(J[0, 0]) ** 2 - t["p"]), abs(abs(J[1, 1]) ** 2 - t["s"]), abs(J[0, 1])]
out["airy_max"] = float(max(err))


# 2 normal incidence bilayer against a scattering-matrix solver built on Fresnel coefficients
def alt(w, th, d1, d2, no=1.45):
    ex, ey = eps_xy(w)
    n = np.sqrt(np.array([ex, ey]))
    c, s = np.cos(th * D2R), np.sin(th * D2R)

    def side(ext, d):
        q = (1 - n) / (1 + n)
        b = (n - ext) / (n + ext)
        z = np.exp(2j * np.pi * n * d / w)
        de = 1 + q * b * z * z
        return np.diag((q + b * z * z) / de), np.diag(4 * np.sqrt(ext) * n * z / ((1 + n) * (n + ext) * de))

    r, t = side(1.0, d1)
    sg, u = side(no, d2)
    R = np.array([[c, s], [-s, c]])
    f = np.linalg.solve(np.eye(2) - r @ R.T @ sg @ R, t)
    return u @ R @ f


e = []
G = []
for w in (500, 560, 600, 675):
    for th in rng.uniform(-90, 90, 8):
        J = alt(w, th, 70, 230)
        P = [np.sum(abs(J @ np.array([1, k * 1j]) / 2**0.5) ** 2) for k in (1, -1)]
        m = bilayer_row(w, th)
        e += [abs(P[0] - m[0] - m[3]), abs(P[1] - m[0] + m[3])]
out["normal_vs_scattering_max"] = float(max(e))
# 3 lossless energy balance, oblique, twisted, with gap
e = []
for _ in range(40):
    a = rng.uniform(1.5, 6, 6)
    L = [
        (a[0] + 0j, a[1] + 0j, a[2] + 0j, rng.uniform(0, 3), rng.uniform(20, 300)),
        (1.0 + 0j, 1.0 + 0j, 1.0 + 0j, 0.0, 25.0),
        (a[3] + 0j, a[4] + 0j, a[5] + 0j, rng.uniform(0, 3), rng.uniform(20, 300)),
    ]
    J, r = stack(L, 600.0, np.sin(rng.uniform(0, 75) * D2R), 1.0, 1.45, True)
    e.append(abs(J.conj().T @ J + r.conj().T @ r - np.eye(2)).max())
out["energy_max"] = float(max(e))
# 4 reciprocity: transmission through the reversed stack is the transpose (s,p sign convention for reversed z)
ex, ey = eps_xy(600.0)
xi = np.sin(35 * D2R)
A = [(ex, ey, 4.41, 0.4, 70.0), (ex, ey, 4.41, 1.3, 230.0)]
J1 = stack(A, 600.0, xi, 1.0, 1.45)
sgn = np.diag([1, -1])
J2 = stack([(a, b, c, -p, d) for a, b, c, p, d in A[::-1]], 600.0, xi, 1.45, 1.0)
out["reciprocity"] = float(min(abs(J1 - J2.T).max(), abs(J1 - sgn @ J2.T @ sgn).max()))
# 5 symmetry statements
th = np.array([15, 30, 45, 60, 75.0])
b = lambda s, xi, az: (lambda m: m[..., 3] / m[..., 0])(bilayer_row(600.0, s * th, xi=xi, azi=az))
az = np.arange(0, 360, 15.0)[:, None]
f = lambda s, xi: bilayer_row(600.0, s * th, xi=xi, azi=az)
out["normal_even_part"] = float(abs(b(1, 0, 0) + b(-1, 0, 0)).max())
out["c2z_k_vs_minus_k"] = float(abs(b(1, 0.3, 20.0) - b(1, 0.3, 200.0)).max())
P, Mm = f(1, 0.7).mean(0), f(-1, 0.7).mean(0)
out["centred_cone_even_part"] = float(abs(P[:, 3] / P[:, 0] + Mm[:, 3] / Mm[:, 0]).max())
# Reverse the twist sense instead of pairing the two opposite twists.
out["fault_wrong_twist_sense"] = float(abs(b(1, 0, 0) - b(-1, 0, 0)).max())
