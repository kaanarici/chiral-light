"""Cavity roots with a second published MoOCl2 permittivity (Margaryan et al. 2026), and the CC BY 4.0 PEDOT twist scan.

The arrays named extinction (as in the archive folders) hold the transmission contrast
(T_L - T_R)/(T_L + T_R), dimensionless, from measured percent transmittance."""
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
RAD = math.pi / 180.0

# Parameters cited from Table S1 of Margaryan et al., npj 2D Mater. Appl. 10, 42 (2026), doi:10.1038/s41699-026-00681-6,
# an article under CC BY-NC-ND 4.0. Its equation (3) prints the damping term of the Tauc-Lorentz oscillator with a minus
# sign, which gives real poles above threshold. We use the usual plus sign.
TL = [(29.661, 3.797, 0.794, 2.788), (14.884, 3.390, 0.319, 2.399), (43.196, 3.656, 3.512, 2.872)]
LX = [(10.936, 0.200, 0.807), (9.414, 3.578, 0.410)]
LY = [
    (7.728, 4.102, 0.488),
    (69.976, 6.221, 0.050),
    (1.003, 1.035, 0.405),
    (13.871, 3.856, 0.327),
    (7.819, 3.655, 0.349),
    (16.627, 4.886, 0.879),
]


def tl_dispersion(E, A, f, g, b):
    p = math.sqrt(f * f - g * g / 4.0)
    roots = [E, -E] + [s * p + 1j * t * g / 2.0 for s in (1, -1) for t in (1, -1)]
    c = A * f * g
    total = 0.0
    for i, r in enumerate(roots):
        d = 1.0
        for j, v in enumerate(roots):
            if i != j:
                d = d * (r - v)
        total -= c * (r - b) ** 2 / d * np.log(np.abs(b - r) if i < 2 else b - r)
    return 2.0 / math.pi * total.real + 1j * c * np.maximum(E - b, 0.0) ** 2 / E / ((f * f - E * E) ** 2 + (g * E) ** 2)


def tl_quad_check(e_scalar, A, f, g, b):
    def u(x):
        return A * f * g * (x - b) ** 2 / ((x * x - f * f) ** 2 + (g * x) ** 2) / (x + e_scalar)

    a = quad(u, b, 12.0, weight="cauchy", wvar=e_scalar, epsabs=2e-12, epsrel=2e-12)[0]
    tail = quad(lambda x: u(x) / (x - e_scalar), 12.0, np.inf, epsabs=1e-13)[0]
    return (a + tail) * 2.0 / math.pi


def margaryan_tensor(w):
    E = 1239.84198 / w
    lor = lambda terms: sum(s / (v * v - E * (E + 1j * d)) for s, v, d in terms)
    tl = sum(tl_dispersion(E, *p) for p in TL)
    return np.array([2.464 - 26.685 / (E * (E + 0.05j)) + lor(LX) + tl, 1.362 + lor(LY)]), tl


def characteristic(n, depth, w):
    phi = 2.0 * math.pi * depth * n / w
    u = -1j * np.sin(phi)
    return np.cos(phi), u / n, u * n


def boundary_det(n, w, d1, d2, t, ni=1.0, no=1.45):
    u, v, h = characteristic(n, d1, w)
    e, f = ni * u + h, u + ni * v
    u, v, h = characteristic(n, d2, w)
    q, r = u + v * no, h + u * no
    m = lambda i, j: e[i] * q[j] + f[i] * r[j]
    c, s = math.cos(t), math.sin(t)
    a, b, cc, ee = c * m(0, 0), -s * m(0, 1), s * m(1, 0), c * m(1, 1)
    return a * ee - b * cc


def poles(n, w, d1, d2):
    dp = boundary_det(n, w, d1, d2, 0.0)
    dx = boundary_det(n, w, d1, d2, math.pi / 2.0)
    z = (dx - dp) / (dx + dp)
    rho = z / (1.0 + np.sqrt(1.0 - z * z))
    assert float(np.max(np.abs(boundary_det(n, w, d1, d2, 0.71) / ((dp + dx) / 2.0) - (1.0 - z * math.cos(1.42))))) < 1e-10
    products = []
    max_err = 0.0
    for ref in (1.0, 1.45, 2.0, 3.0):
        def r_iso(thick, load):
            a = np.tan(2.0 * math.pi * thick * n / w)
            y = n * (load - 1j * n * a) / (n - 1j * load * a)
            return (ref - y) / (ref + y)

        u, v = r_iso(d1, 1.0), r_iso(d2, 1.45)
        P = np.abs(u).max(axis=0) * np.abs(v).max(axis=0)
        products.append(P)
        p = np.prod(1.0 - u * v, axis=0)
        q = np.prod(1.0 - u * v[::-1], axis=0)
        for pa_, qa_, x in zip(p, q, rho):
            pair = np.roots([pa_ - qa_, 2.0 * (pa_ + qa_), pa_ - qa_])
            max_err = max(max_err, float(abs(pair[np.argmin(np.abs(pair))] - x)))
        assert bool(np.all((np.abs(rho) < P) & (P < 1.0)))
    assert max_err < 1e-10
    return np.abs(rho), np.array(products).T, max_err


def three_jones(p, t_deg):
    x, y = 1.0, np.array([[1j], [-1j]])
    for k in range(3):
        c, s = np.cos(t_deg * RAD * k), np.sin(t_deg * RAD * k)
        u = (c * x + s * y) * np.exp(p[k] + (1j * p[3 + k] if k < 2 else 0.0))
        v = c * y - s * x
        x, y = c * u - s * v, s * u + c * v
    l_int, r_int = np.abs(x) ** 2 + np.abs(y) ** 2
    return (l_int - r_int) / (l_int + r_int)


def summary():
    w = np.arange(500.0, 676.0, 1.0)
    e2, tl_vec = margaryan_tensor(w)
    assert float(e2.imag.min()) > 0.0
    # Cauchy principal-value quadrature check at 600 and 650 nm
    quad_err = max(
        abs(float(tl_vec[nm - 500].real) - sum(tl_quad_check(1239.84198 / nm, *p) for p in TL))
        for nm in (600, 650)
    )
    assert quad_err < 1e-11
    book = np.load(HERE.parent / "05_restack/inputs/mo_source.npz")
    w5 = np.arange(500.0, 676.0, 5.0)
    eps1 = np.array([np.interp(w5, book["fig1B"][:, 0], book["fig1B"][:, j] + 1j * book["fig1B"][:, j + 1]) for j in (1, 3)])
    ratio_minus_one = np.abs((e2[:, ::5] / eps1 - 1.0).real).max(axis=1).tolist()

    orders_out = {}
    for d1 in (70, 230):
        a, p, err_ref = poles(np.sqrt(e2), w, float(d1), float(300 - d1))
        anchors = {}
        for nm, flr in ((600, 0.705), (650, 0.640)):
            idx = nm - 500
            anchors[str(nm)] = dict(
                abs_rho=round(float(a[idx]), 9),
                P=[round(float(v), 6) for v in p[idx]],
                floor_over_rho=round(float(flr / a[idx]), 6),
            )
        orders_out[f"{d1}_{300 - d1}"] = dict(
            anchors=anchors,
            band_min=[int(w[int(a.argmin())]), round(float(a.min()), 8)],
            band_max=[int(w[int(a.argmax())]), round(float(a.max()), 8)],
            reference_invariant_error=float(f"{err_ref:.3e}"),
        )

    # CC BY 4.0 PEDOT twist scan (Zenodo 13318776)
    z = np.load(HERE / "pedot_ccby.npz")
    wit = json.loads((HERE / "pedot_witness.json").read_text())["polymer extinction"]
    grid = z["grid_nm"]
    pa = z["angles_deg"]
    rms = lambda u: float(np.sqrt(np.mean(u * u)))
    pedot_out = {}
    for label, arr in (("extinction", z["extinction"]), ("reflection", z["reflection"])):
        sz = arr.shape[1] // 2
        aa, bb = arr[:, :sz], arr[:, -sz:][:, ::-1]
        pk = np.abs(aa - bb).max(axis=1)
        use = np.where(pk >= 0.3 * pk.max())[0]
        ids = sorted(set([int(pk.argmax()), *use[np.rint(np.linspace(0, len(use) - 1, 4)).astype(int)]]))
        pedot_out[label] = dict(
            n=len(use),
            even_over_odd=round(rms((aa + bb)[use]) / rms((aa - bb)[use]), 6),
            slice_nm=[int(grid[i]) for i in ids],
        )
        if label == "extinction":
            shifts = []
            for p_vec, y in zip(wit, arr[ids], strict=True):
                p_arr = np.array(p_vec)
                e_ang = p_arr[5:-2]
                peak = float(np.max(np.abs(y)))
                pred = three_jones(p_arr, pa + e_ang + p_arr[-2])
                assert float(np.max(np.abs(pred - y))) / peak < 0.05
                # Swapping the labels of the strongest pair must break the saved prediction (no refit)
                fault = y.copy()
                j_max = int(np.argmax(np.abs(y - y[::-1])))
                fault[j_max], fault[-1 - j_max] = fault[-1 - j_max], fault[j_max]
                assert float(np.max(np.abs(pred - fault))) / peak > 0.05
                shifts.append(round(float(p_arr[-1]), 4))
            pedot_out[label]["witness_shifts_deg"] = shifts
    return dict(
        second_tensor=dict(
            quadrature_error=float(f"{quad_err:.3e}"),
            max_abs_real_ratio_minus_one=[round(x, 4) for x in ratio_minus_one],
            orders=orders_out,
        ),
        pedot_ccby=pedot_out,
    )
