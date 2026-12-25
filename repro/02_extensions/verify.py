"""Live electrodynamic checks and blind-score recounts for Article 02: simulated stacks with tabulated indices, resonant stacks and growth drift.

Run `python3 -B repro/02_extensions/verify.py` from the repository root (`--write` updates `live` in `results.json`).
Uses only stdlib, NumPy, SciPy, and python-flint.
"""
from __future__ import annotations
import json
import math
import os
import random
import sys
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    sys.exit("Assertions required")
for _k in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"

import flint
from flint import arb, acb, acb_mat
import numpy as np
from scipy.linalg import expm, logm
from scipy.optimize import least_squares, minimize

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE.parent / "02_chiral_optics" / "evidence"
sys.path[:0] = [str(EVIDENCE), str(HERE.parent)]
from fields import generator as field_generator  # noqa: E402
from inverse import Q as Q2, recover  # noqa: E402
from printed.stored import differences, rounded, sizes  # noqa: E402

I2 = np.eye(2)
J2 = np.array([[0.0, -1.0], [1.0, 0.0]])
C2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
PAULI4 = [
    np.eye(2, dtype=complex),
    np.diag([1.0, -1.0]).astype(complex),
    np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex),
    np.array([[0.0, -1j], [1j, 0.0]], dtype=complex),
]


def norm_mueller(j: np.ndarray) -> np.ndarray:
    jh = j.conj().T
    m = np.array([[np.trace(a @ j @ c @ jh).real for c in PAULI4] for a in PAULI4])
    return m / m[0, 0]


def gen_normal(eps2: np.ndarray, k_scalar: complex) -> np.ndarray:
    ki = k_scalar * I2
    return np.block([[1j * C2 @ (-1j * ki), 1j * C2], [-1j * C2 @ eps2, -1j * C2 @ (1j * ki)]])


def trans_normal(P: np.ndarray, ns: float = 1.52) -> np.ndarray:
    A = np.block([[I2, -(P[:2, :2] - P[:2, 2:] @ J2)], [ns * J2, -(P[2:, :2] - P[2:, 2:] @ J2)]])
    rhs = np.vstack([P[:2, :2] + P[:2, 2:] @ J2, P[2:, :2] + P[2:, 2:] @ J2])
    return np.linalg.solve(A, rhs)[:2]


def check_bilayer_and_levers() -> dict:
    def rot_c(vals, ang):
        R = np.array([[math.cos(ang), -math.sin(ang), 0.0], [math.sin(ang), math.cos(ang), 0.0], [0.0, 0.0, 1.0]])
        C = np.eye(6, dtype=complex)
        C[:3, :3] = R @ np.diag(vals) @ R.T
        return C

    A = rot_c([3.6, 2.9, 3.1], 0.0)
    B = rot_c([3.6, 2.9, 3.1], 0.7)
    k = 2.0 * math.pi / 550.0
    rows = []
    for d in (16.0, 8.0, 4.0, 2.0):
        g = np.array([
            logm(expm(1j * k * (d / 2.0) * field_generator(A, q)) @ expm(1j * k * (d / 2.0) * field_generator(B, q)))
            / (1j * k * d)
            for q in Q2
        ])
        K = recover(g)[:3, 3:] / 1j
        rows.append([d, float(abs(K[0, 0] + K[1, 1])), float(abs(np.trace(K))), float(np.linalg.norm(K[:2, :2]))])
    arr = np.array(rows)
    exponents = np.log2(arr[:-1, 1:] / arr[1:, 1:])
    assert exponents[-1, 1] > 2.99 and exponents[-1, 2] < 1.01, exponents

    e_d2 = json.loads((EVIDENCE / "causal.json").read_text())["D2"]["errors"]
    over_normal = float(e_d2["growth"]["max"] / e_d2["normal"]["max"])
    over_fit = float(e_d2["growth"]["max"] / e_d2["band"]["max"])
    assert 36.0 < over_normal < 36.4 and 2625.0 < over_fit < 2635.0
    return dict(
        exponents_last_step=[float(x) for x in exponents[-1]],
        growth_over_normal=over_normal,
        growth_over_fit=over_fit,
    )


def check_kmax_transmission() -> dict:
    def jones_ratios(t):
        return np.array([t[0, 0] - t[1, 1], t[0, 1] + t[1, 0], t[1, 0] - t[0, 1]]) / (t[0, 0] + t[1, 1])

    def run_case(no: float, ne: float, d_nm: float, back: float):
        rng = np.random.default_rng(3)
        x = 2.0 * math.pi * d_nm / 555.0
        n = 0.5 * (no + ne)
        dn = abs(ne - no)
        phi = n * x
        kmax_4port = dn**2 * (phi**2 - math.sin(phi) ** 2) / (8.0 * n**2 * x)
        kmax_t = dn**2 * (phi - math.sin(phi)) / (2.0 * n**2 * x)
        e0 = 0.5 * (no**2 + ne**2)

        def stack_p(ang, w):
            P = np.eye(4, dtype=complex)
            for a, h in zip(ang, w):
                R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
                P = expm(gen_normal(R @ np.diag([ne**2, no**2]) @ R.T, 0.0) * (x * h)) @ P
            return P

        def fit_k(t_target):
            g = jones_ratios(t_target)

            def resid(v):
                eps = np.array([[e0 + v[0] + 1j * v[1], v[2] + 1j * v[3]], [v[2] + 1j * v[3], e0 - v[0] - 1j * v[1]]])
                t_hom = trans_normal(expm(gen_normal(eps, v[4] + 1j * v[5]) * x), ns=back)
                diff = jones_ratios(t_hom) - g
                return np.r_[diff.real, diff.imag]

            sol = least_squares(resid, np.zeros(6), xtol=1e-13, ftol=1e-13, gtol=1e-13)
            assert np.max(np.abs(sol.fun)) < 1e-10
            return abs(sol.x[4] + 1j * sol.x[5])

        best = 0.0
        for N in (6, 6, 3):
            def unpack(y):
                w = np.exp(y[N:] - np.max(y[N:]))
                return y[:N], w / np.sum(w)

            y0 = np.r_[np.linspace(0.0, rng.uniform(0.8, 2.2), N), rng.normal(size=N) * 0.2]
            res = minimize(lambda y: -fit_k(trans_normal(stack_p(*unpack(y)), ns=back)) / kmax_4port,
                           y0, method="L-BFGS-B", options=dict(maxiter=25, eps=1e-5))
            best = max(best, float(-res.fun))
        return dict(
            kmax_4port=kmax_4port,
            kmax_low_index_T=kmax_t,
            ratio_over_4port=best,
            ratio_over_low_index_T=best * kmax_4port / kmax_t,
        )

    calcite_30 = run_case(1.66, 1.486, 30.0, 1.52)
    calcite_108 = run_case(1.66, 1.486, 108.0, 1.52)
    rutile_30 = run_case(2.65, 2.95, 30.0, 1.0)
    assert calcite_30["ratio_over_4port"] > 3.7 and calcite_108["ratio_over_4port"] > 1.15
    assert rutile_30["ratio_over_low_index_T"] > 1.10
    return dict(calcite_30nm=calcite_30, calcite_108nm=calcite_108, rutile_30nm_air=rutile_30)


def trans_back_normal(P: np.ndarray, ns: float = 1.52) -> np.ndarray:
    """Back-to-front (substrate -> film -> air) transmission at normal incidence (P maps front z=0 to back z=D)."""
    # At z=0 (air, -z outgoing): E = t_b, H = -J2 t_b. At z=D (substrate, -z incoming + +z reflected):
    # E(D) = e_in + r_b, H(D) = -ns J2 e_in + ns J2 r_b => P [t_b; -J2 t_b] = [I + r_b; ns J2 (-I + r_b)].
    M_t = np.vstack([P[:2, :2] - P[:2, 2:] @ J2, P[2:, :2] - P[2:, 2:] @ J2])
    A = np.block([[M_t[:2], -I2], [M_t[2:], -ns * J2]])
    rhs = np.vstack([I2, -ns * J2])
    return np.linalg.solve(A, rhs)[:2]


def check_tabulated_t0_stack() -> dict:
    """Five crystal and ITO layers with mixed interfaces. Slabs run from air to glass: light from air meets the ITO first."""
    payload = json.loads((HERE / "stack_t0.json").read_text())
    ns = float(payload["substrate_n"])
    # The order is physical: the first slab is isotropic ITO, and slab and layer lists agree in thickness.
    pure = payload["slices_air_to_glass"][0][::2]
    layers = payload["layer_thicknesses_nm_air_to_glass"]
    assert payload["materials_air_to_glass"] == ["ITO", "GeS2", "MoOCl2", "GeS2", "rutile"]
    assert np.allclose(pure[0]["eps_re"], pure[0]["eps_re"][0][0] * np.eye(3), atol=1e-12) and len(pure) == 5
    assert np.allclose([s["d_nm"] for s in pure], layers, atol=1e-9)
    d_tot = float(payload["total_thickness_nm"])
    chiral_misfits = []
    flip_odds = []
    flip_surviving = []        # joint size of circular birefringence and circular dichroism
    flip_even_cd = []          # circular dichroism alone
    ordinary_floors = []
    F_flip = np.diag([1.0, -1.0])

    for lam, slices in zip(payload["wavelengths_nm"], payload["slices_air_to_glass"], strict=True):
        x_tot = 2.0 * math.pi * d_tot / lam
        P_front = np.eye(4, dtype=complex)
        for sl in slices:
            e = np.array(sl["eps_re"]) + 1j * np.array(sl["eps_im"])
            e2 = e[:2, :2] - np.outer(e[:2, 2], e[2, :2]) / e[2, 2]
            P_front = expm(gen_normal(e2, 0.0) * (2.0 * math.pi * sl["d_nm"] / lam)) @ P_front

        t_front = trans_normal(P_front, ns=ns)
        m_front = norm_mueller(t_front)
        # Physical 180-deg flip around x reverses propagation (substrate -> air) and reflects y: J_flip = F t_back F
        t_back = F_flip @ trans_back_normal(P_front, ns=ns) @ F_flip
        # Rotate-and-flip protocol: 4-azimuth average (0, 45, 90, 135 deg) of (CB, CD) on front vs flipped back
        vec_f, vec_b = [], []
        for deg in (0.0, 45.0, 90.0, 135.0):
            a = math.radians(deg)
            R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
            mf = norm_mueller(R @ t_front @ R.T)
            mb = norm_mueller(R @ t_back @ R.T)
            vec_f.append([0.5 * (mf[1, 2] - mf[2, 1]), 0.5 * (mf[0, 3] + mf[3, 0])])
            vec_b.append([0.5 * (mb[1, 2] - mb[2, 1]), 0.5 * (mb[0, 3] + mb[3, 0])])
        mf_avg, mb_avg = np.mean(vec_f, axis=0), np.mean(vec_b, axis=0)
        flip_odds.append(0.5 * float(np.linalg.norm(mf_avg - mb_avg)))
        flip_surviving.append(0.5 * float(np.linalg.norm(mf_avg + mb_avg)))
        flip_even_cd.append(0.5 * abs(float(mf_avg[1] + mb_avg[1])))

        # Fit homogeneous scalar-K slab at this wavelength
        e0 = 4.5
        sc = t_front / (t_front[0, 0] + t_front[1, 1])
        g_target = np.array([t_front[0, 0] - t_front[1, 1], t_front[0, 1] + t_front[1, 0], t_front[1, 0] - t_front[0, 1]]) / (
            t_front[0, 0] + t_front[1, 1]
        )

        def chiral_resid(v):
            eps = np.array([[e0 + v[0] + 1j * v[1], v[2] + 1j * v[3]], [v[2] + 1j * v[3], e0 - v[0] - 1j * v[1]]])
            th = trans_normal(expm(gen_normal(eps, v[4] + 1j * v[5]) * x_tot), ns=ns)
            g = np.array([th[0, 0] - th[1, 1], th[0, 1] + th[1, 0], th[1, 0] - th[0, 1]]) / (th[0, 0] + th[1, 1])
            d = g - g_target
            return np.r_[d.real, d.imag]

        sol = least_squares(chiral_resid, np.zeros(6), xtol=1e-14, ftol=1e-14, gtol=1e-14)
        v = sol.x
        eps_fit = np.array([[e0 + v[0] + 1j * v[1], v[2] + 1j * v[3]], [v[2] + 1j * v[3], e0 - v[0] - 1j * v[1]]])
        m_chiral = norm_mueller(trans_normal(expm(gen_normal(eps_fit, v[4] + 1j * v[5]) * x_tot), ns=ns))
        chiral_misfits.append(float(np.max(np.abs(m_chiral - m_front))))

        # Symmetry lower bound for a homogeneous nonmagnetic K=0 slab.
        # The numerical Jones fit below supplies a matching upper bound
        # within the larger symmetric-Jones class, not a slab realization.
        H = np.diag([1., 1., 1., -1.])
        lower = np.max(np.abs(m_front-H@m_front.T@H))/2
        def sym_misfit(u):
            j_sym = np.array([[0.5 + u[0] + 1j * u[1], u[2] + 1j * u[3]], [u[2] + 1j * u[3], 0.5 - u[0] - 1j * u[1]]])
            return float(np.max(np.abs(norm_mueller(j_sym) - m_front)))

        q = np.array([
            0.5 * (sc[0, 0] - sc[1, 1]).real,
            0.5 * (sc[0, 0] - sc[1, 1]).imag,
            0.5 * (sc[0, 1] + sc[1, 0]).real,
            0.5 * (sc[0, 1] + sc[1, 0]).imag,
        ])
        for _ in range(3):
            simplex = np.vstack([q] + [q + 0.003 * np.eye(4)[i] for i in range(4)])
            q = minimize(sym_misfit, q, method="Nelder-Mead",
                         options=dict(xatol=1e-9, fatol=1e-11, maxiter=2000, initial_simplex=simplex)).x
        assert abs(sym_misfit(q)-lower) < 1e-10
        ordinary_floors.append(float(lower))

    assert max(chiral_misfits) < 1e-14
    assert max(flip_odds) < 1e-14 and max(flip_surviving) > 3e-3
    assert 0.00429 <= max(ordinary_floors) <= 0.00431
    return dict(
        chiral_misfit_below=1e-14,
        flip_odd_joint_cb_cd_norm_below=1e-14,
        flip_even_joint_cb_cd_norm_max=max(flip_surviving),
        flip_even_cd_max=max(flip_even_cd),
        ordinary_symmetric_jones_floor=max(ordinary_floors),
        ordinary_floor_by_wavelength=ordinary_floors,
    )


def check_mueller_ranks() -> dict:
    flint.ctx.prec = 256

    def run_rank(mode: str, naz: int, beta_deg: float) -> dict:
        rng = random.Random(5)
        pi = arb.pi()
        b = (arb(str(beta_deg)) * pi / arb(180)).sin()
        k0d = arb(2) * pi * arb(28) / arb(435)
        ns = arb("1.52")
        u = lambda s: arb(str(rng.uniform(-s, s)))

        def eps0():
            e = [[acb(0)] * 3 for _ in range(3)]
            for i in range(3):
                e[i][i] = acb(arb("2.6") + u(0.5), arb("0.05") + abs(u(0.04)))
                for j in range(i):
                    val = acb(u(0.3), u(0.02))
                    e[i][j] = e[j][i] = val
            return acb_mat(e)

        E = [eps0(), eps0()]
        K = [acb_mat(3, 3), acb_mat(3, 3)]
        I4 = acb_mat([[int(i == j) for j in range(4)] for i in range(4)])

        def rot(p):
            c, s = acb(p.cos()), acb(p.sin())
            return acb_mat([[c, -s, 0], [s, c, 0], [0, 0, 1]])

        def gen(e, k):
            ii = acb(0, 1)
            x = k * ii
            z = k.transpose() * (-ii)
            d = z[2, 2] * x[2, 2] - e[2, 2]
            Ai = acb_mat([[x[2, 2], -1], [-e[2, 2], z[2, 2]]]) * (acb(1) / d)
            Bm = acb_mat([[-z[2, 0], acb(b) - z[2, 1], 0, 0], [-e[2, 0], -e[2, 1], -x[2, 0], -acb(b) - x[2, 1]]])
            L = Ai * Bm
            F = acb_mat(6, 4)
            F[0, 0] = F[1, 1] = F[3, 2] = F[4, 3] = acb(1)
            for j in range(4):
                F[2, j] = L[0, j]
                F[5, j] = L[1, j]
            F1 = acb_mat([[F[q, j] for j in range(4)] for q in range(3)])
            F2 = acb_mat([[F[3 + q, j] for j in range(4)] for q in range(3)])
            Bmat = z * F1 + F2
            Dmat = e * F1 + x * F2
            G = acb_mat(4, 4)
            for j in range(4):
                G[1, j] = -ii * Bmat[0, j]
                G[0, j] = ii * Bmat[1, j] + ii * acb(b) * F[2, j]
                G[3, j] = ii * Dmat[0, j]
                G[2, j] = -ii * Dmat[1, j] + ii * acb(b) * F[5, j]
            return G

        def modes(n, sg):
            c = (arb(1) - (b / n) ** 2).sqrt()
            p = acb_mat([[acb(sg * c)], [0], [0], [acb(n)]])
            s = acb_mat([[0], [acb(1)], [acb(-sg * n * c)], [0]])
            return p, s

        pi_, si = modes(arb(1), 1)
        pr, sr = modes(arb(1), -1)
        pt, st = modes(ns, 1)

        def solve(P):
            w2, w3 = P * pr, P * sr
            M = acb_mat([[pt[r, 0], st[r, 0], -w2[r, 0], -w3[r, 0]] for r in range(4)])
            Minv = M.inv()
            s0, s1 = Minv * (P * pi_), Minv * (P * si)
            t = acb_mat([[s0[0, 0], s1[0, 0]], [s0[1, 0], s1[1, 0]]])
            rr = acb_mat([[s0[2, 0], s1[2, 0]], [s0[3, 0], s1[3, 0]]])
            return rr, t

        S = [
            acb_mat([[1, 0], [0, 1]]),
            acb_mat([[1, 0], [0, -1]]),
            acb_mat([[0, 1], [1, 0]]),
            acb_mat([[0, acb(0, -1)], [acb(0, 1), 0]]),
        ]

        def mueller(J):
            Jh = acb_mat([[J[j, i].conjugate() for j in range(2)] for i in range(2)])
            o = []
            for a in S:
                JA = a * J
                for c in S:
                    q = JA * c * Jh
                    o.append((q[0, 0] + q[1, 1]).real / arb(2))
            return [v / o[0] for v in o[1:]]

        def full(E_, K_, ang=None):
            o = []
            for a in range(naz):
                ph = pi * arb(a) / arb(naz) + arb("0.13")
                R = rot(ph)
                Rt = R.transpose()
                P = acb_mat(I4)
                for l in (0, 1):
                    U = (gen(R * E_[l] * Rt, R * K_[l] * Rt) * acb(k0d)).exp()
                    P = P * U
                    r, tt = solve(P)
                    arms = (r,) if mode == "R" else (r, tt)
                    for arm, J in enumerate(arms):
                        if ang is not None:
                            r2 = lambda q: acb_mat([[acb(q.cos()), acb(-q.sin())], [acb(q.sin()), acb(q.cos())]])
                            J = r2(ang[l][arm]) * J * r2(ang[l][2])
                        o += mueller(J)
            return o

        h = arb(10) ** (-22)
        cols = []
        par = [(l, "e", i, j) for l in (0, 1) for i in range(3) for j in range(i + 1)] + [
            (l, "k", i, j) for l in (0, 1) for i in range(3) for j in range(3)
        ]
        for l, kind, i, j in par:
            for z in (acb(h, 0), acb(0, h)):
                out_pm = []
                for sgn in (1, -1):
                    e = [acb_mat(x) for x in E]
                    k = [acb_mat(x) for x in K]
                    dz = z * sgn
                    if kind == "e":
                        e[l][i, j] += dz
                        if i != j:
                            e[l][j, i] += dz
                    else:
                        k[l][i, j] += dz
                    out_pm.append(full(e, k))
                cols.append([(x - y) / (arb(2) * h) for x, y in zip(*out_pm)])

        dr = []
        arms_idx = ([0] if mode == "R" else [0, 1]) + [2]
        for l in (0, 1):
            for w in arms_idx:
                A = [[arb(0)] * 3 for _ in (0, 1)]
                B = [[arb(0)] * 3 for _ in (0, 1)]
                A[l][w] = h
                B[l][w] = -h
                dr.append([(x - y) / (arb(2) * h) for x, y in zip(full(E, K, A), full(E, K, B))])

        def rank_gs(C):
            V = [list(c) for c in C]
            Q = []
            for _ in range(min(len(V), len(V[0]))):
                n = [sum(x * x for x in v) for v in V]
                idx = max(range(len(V)), key=lambda q: float(n[q].mid()))
                pn = n[idx].sqrt()
                if float(pn.mid()) < 1e-50:
                    break
                w = [x / pn for x in V.pop(idx)]
                if float(pn.mid()) > 1e-26:
                    Q.append(w)
                for q in range(len(V)):
                    for _r in (0, 1):
                        d = sum(x * y for x, y in zip(V[q], w))
                        V[q] = [x - d * y for x, y in zip(V[q], w)]
                if not V:
                    break
            return len(Q), Q

        eps, kk = cols[:24], cols[24:]
        r0, Q0 = rank_gs(eps)
        r1, _ = rank_gs(cols)
        d0, Qd0 = rank_gs(eps + dr)
        d1, _ = rank_gs(eps + dr + kk)
        iso = [sum((kk[2 * (3 * i + i) + 18 * l][m] for l in (0, 1) for i in range(3)), arb(0)) for m in range(len(cols[0]))]

        def resid(v, Q):
            w = list(v)
            for _ in (0, 1):
                for q in Q:
                    d = sum(x * y for x, y in zip(w, q))
                    w = [x - d * y for x, y in zip(w, q)]
            return float(sum(x * x for x in w).sqrt().mid())

        n0 = float(sum(x * x for x in iso).sqrt().mid())
        a, b_ = (resid(iso, Q0), resid(iso, Qd0)) if n0 > 1e-30 else (0.0, 0.0)
        return dict(
            k_directions_fixed=int(r1 - r0),
            k_directions_drift=int(d1 - d0),
            iso_signal_retention=b_ / a if a > 1e-12 else 0.0,
        )

    out = dict(
        R0_normal=run_rank("R", 1, 0.0),
        R1_70deg=run_rank("R", 1, 70.0),
        R2_70deg=run_rank("R", 2, 70.0),
        R6_70deg=run_rank("R", 6, 70.0),
        RT3_45deg=run_rank("RT", 3, 45.0),
    )
    for k in ("R0_normal", "R1_70deg", "R2_70deg"):
        assert out[k]["k_directions_fixed"] == 0 and out[k]["k_directions_drift"] == 0
    for k in ("R6_70deg", "RT3_45deg"):
        assert out[k]["k_directions_fixed"] == 36 and out[k]["k_directions_drift"] == 36
    assert 0.78 <= out["R6_70deg"]["iso_signal_retention"] <= 0.79
    assert 0.38 <= out["RT3_45deg"]["iso_signal_retention"] <= 0.39
    return out


def check_drift_recount(frozen_thresholds: dict) -> dict:
    z = np.load(HERE / "drift_scores.npz")
    act = z["test_act"].astype(bool)
    kind = z["test_kind"]

    def score(split: str, geom: str, ver: str) -> tuple[np.ndarray, np.ndarray]:
        a = z[f"{split}_{geom}_{ver}_a"]
        C = z[f"{split}_{geom}_{ver}_C"]
        chi2 = z[f"{split}_{geom}_{ver}_chi2"]
        q = np.array([math.sqrt(float(a[i] @ np.linalg.inv(C[i] + 9e-10 * np.eye(3)) @ a[i])) for i in range(len(a))])
        return q, chi2

    out = {}
    for geom in ("RT3", "R6"):
        for ver in ("new", "nodrift"):
            tag = f"{geom}_{ver}"
            cuts = []
            for cal in ("calib", "ocalib"):
                q_cal, chi_cal = score(cal, geom, ver)
                mask = z["calib_nodrift"] if (cal == "calib" and ver == "nodrift") else z[f"{cal}_amp0"]
                s = np.where(chi_cal < 1.2, q_cal, -1.0)[mask]
                cuts.append(float(np.sort(s)[::-1][round(0.01 * len(s))]))
            recomp_th = max(cuts)
            frozen_th = float(frozen_thresholds[tag])
            assert abs(recomp_th - frozen_th) < 1e-9, (tag, cuts, recomp_th, frozen_th)

            q_test, chi_test = score("test", geom, ver)
            ok = chi_test < 1.2
            call = ok & (q_test > frozen_th)

            def group_stats(*kinds):
                m = np.isin(kind, kinds)
                ma = m & act
                mi = m & (~act)
                has_inact = int(mi.sum()) > 0
                return dict(
                    active_found=int(call[ma].sum()),
                    active_n=int(ma.sum()),
                    active_refused=int((~ok[ma]).sum()),
                    inactive_false=int(call[mi].sum()) if has_inact else None,
                    inactive_n=int(mi.sum()) if has_inact else None,
                    inactive_refused=int((~ok[mi]).sum()) if has_inact else None,
                )

            out[tag] = dict(
                threshold=frozen_th,
                clean_and_columns=group_stats("clean", "columns"),
                rear_full_and_partial=group_stats("rear", "part"),
                drift_and_wander=group_stats("drift", "wander"),
                depth_profiles=dict(
                    **group_stats("ramp", "reversal", "block"),
                    reversal_found=int(call[(kind == "reversal") & act].sum()),
                    block_found=int(call[(kind == "block") & act].sum()),
                ),
                combined=group_stats("combined"),
                all=dict(
                    active_found=int(call[act].sum()),
                    active_n=int(act.sum()),
                    active_refused=int((~ok[act]).sum()),
                    inactive_false=int(call[~act].sum()),
                    inactive_n=int((~act).sum()),
                    inactive_refused=int((~ok[~act]).sum()),
                ),
            )
    assert out["RT3_new"]["all"]["active_found"] == 199 and out["RT3_new"]["all"]["inactive_false"] == 0
    assert out["R6_new"]["all"]["active_found"] == 156 and out["R6_new"]["all"]["inactive_false"] == 0
    assert out["RT3_nodrift"]["all"]["inactive_false"] == 46 and out["R6_nodrift"]["all"]["inactive_false"] == 67
    return out


def check_inband_cotton_and_real_mueller(*, peak_ratio_only=False, curves_only=False):
    hc = 1239.841984
    band = np.arange(435.0, 699.1, 0.25)
    az4 = (0.0, 45.0, 90.0, 135.0)
    cp = hc / 510.0 + np.array([0.02, -0.02])
    poles = np.r_[hc / 240.0, hc / 380.0, cp]
    widths = np.r_[0.36 * poles[0], 0.60 * poles[1], 0.04, 0.04]
    for p, w in zip(poles, widths, strict=True):
        assert np.all(np.roots([1, 1j*w, -p*p]).imag < 0)
    I3 = np.eye(3)
    sig4 = np.array(PAULI4)

    def tr(a):
        return a.swapaxes(-2, -1)

    def response(l, p, w):
        u = hc / l[:, None]
        return p**2 / (p**2 - u * (u + 1j * w))

    def passive6(e, k=0.0, m=1.0):
        C = np.zeros((len(e), 6, 6), dtype=complex)
        C[:, :3, :3] = e
        C[:, :3, 3:] = np.asarray(1j * k)[..., None, None] * I3
        C[:, 3:, :3] = -C[:, :3, 3:]
        C[:, 3:, 3:] = np.asarray(m)[..., None, None] * I3
        return np.linalg.eigvalsh((C - tr(C).conj()) / (2j))[:, 0]

    def optical(l, p, w, g, f):
        x = hc / l[:, None] / p
        L = response(l, p, w)
        return f * L.sum(1), (x * L) @ np.array([g, -g][: len(p)]), 1.0 + (1.06 * g * g / f) * (1.0 + x * x * L).sum(1)

    def gcd(e, k, m=1.0):
        return 2.0 * k.imag / np.sqrt(0.5 * (e[:, 0, 0] + e[:, 1, 1]) * m).imag

    def target(l, g=None):
        if g is None:
            e0, k0, m0 = target(np.linspace(480.0, 545.0, 651), 1e-5)
            g = 1e-7 / float(np.max(np.abs(gcd(e0, k0, m0))))
        de, k, m = optical(l, cp, 0.04, g, 0.02)
        ep = de + response(l, poles[:2], widths[:2]) @ np.array([0.46, 0.13])
        return np.diag([3.4, 2.78, 3.07]) + ep[:, None, None] * I3, k, m

    def decode_ideal(x, l):
        if x.shape[1] == 17:
            raw = x[:, :15].reshape(-1, 3, 5)
            v = 1.001 + 6.999 / (1.0 + np.exp(-raw[:, :, 0]))
            eps = v[:, None, :] + np.einsum("aij,nj->ani", raw[:, :, 1:] ** 2, response(l, poles, widths))
            ca, sa = np.cos(x[:, -2]), np.sin(x[:, -2])
            Q = np.zeros((len(x), 1, 3, 3))
            Q[:, 0, 0, 0] = ca
            Q[:, 0, 0, 1] = -sa
            Q[:, 0, 1, 0] = sa
            Q[:, 0, 1, 1] = ca
            Q[:, 0, 2, 2] = 1.0
            d = np.exp(1.65 * np.tanh(x[:, -1]))
            return [(float(h), e, 0.0, 1.0) for h, e in zip(108.0 * d / d.sum(), (Q * eps[:, :, None, :]) @ tr(Q))], None
        L = np.zeros((len(x), 5, 3, 3))
        L[:, :, [0, 1, 2, 1, 2, 2], [0, 1, 2, 0, 0, 1]] = x[:, :30].reshape(len(x), 5, 6)
        residues = L @ tr(L)
        d = np.exp(1.65 * np.tanh(x[:, -1]))
        eps = I3 + np.einsum("nf,afij->anij", np.c_[np.ones(len(l)), response(l, poles, widths)], residues)
        return [(float(h), e, 0.0, 1.0) for h, e in zip(108.0 * d / d.sum(), eps)], residues

    def pade6(A):
        s = max(0, int(np.ceil(np.log2(np.max(np.sum(np.abs(A), axis=-1)) / 0.55))))
        A = A / (2**s)
        Q = A @ A
        U = np.eye(4)
        even = U + Q @ ((5.0 / 44.0) * U + Q @ ((1.0 / 792.0) * U + Q / 665280.0))
        odd = A @ (0.5 * U + Q @ (U / 66.0 + Q / 15840.0))
        P = np.linalg.solve(even - odd, even + odd)
        for _ in range(s):
            P = P @ P
        return P

    def advance(l, h, e, k, m, q=0.0):
        G = np.zeros((len(l), 4, 4), dtype=complex)
        G[:, 0, 1] = -1j * k
        G[:, 1, 0] = 1j * k
        G[:, 0, 2] = G[:, 1, 3] = m
        G[:, 2:, :2] = e[:, :2, :2]
        G[:, 2, 3] = -1j * k
        G[:, 3, 2] = 1j * k
        den = e[:, 2, 2] - k * k / m
        Z = np.zeros((len(l), 4), dtype=complex)
        Z[:, :2] = -e[:, 2, :2]
        Z[:, 1] -= 1j * k * q / m
        Z[:, 2] = -q
        Z /= den[:, None]
        G[:, 0] += q * Z
        G[:, 2:] += e[:, :2, 2, None] * Z[:, None]
        G[:, 3] -= np.asarray(1j * k * q / m)[..., None] * Z
        G[:, 3, 1] -= q * q / m
        return pade6((2j * np.pi * h / l)[:, None, None] * G)

    def ports(n, q):
        c = math.sqrt(n * n - q * q)
        y = np.diag([n / math.sqrt(c), math.sqrt(c)])
        v = np.linalg.inv(y)
        return np.block([[v, v], [y, -y]])

    def scatter(l, layers, angle=0.0, az=0.0, n=1.0, ns=1.52):
        q = n * math.sin(math.radians(angle))
        rad = math.radians(az)
        ca, sa = math.cos(rad), math.sin(rad)
        rot = np.array([[ca, -sa, 0.0], [sa, ca, 0.0], [0.0, 0.0, 1.0]])
        P = ports(n, q)
        for h, e, k, m in reversed(layers):
            P = advance(l, h, rot.T @ e @ rot, k, m, q) @ P
        P = np.linalg.inv(ports(ns, q)) @ P
        B = P[:, :2, 2:]
        rear = np.linalg.inv(P[:, 2:, 2:])
        refl = -rear @ P[:, 2:, :2]
        return P[:, :2, :2] + B @ refl, refl, rear, B @ rear

    def mueller_batch(j):
        out = (j[:, None] @ sig4 @ tr(j[:, None]).conj()).reshape(-1, 4, 4)
        M = tr((out @ sig4.conj().reshape(4, 4).T).real)
        return M / M[:, :1, :1]

    z = np.load(HERE / "cotton_designs.npz")
    L20, res20 = decode_ideal(z["twenty_layers"], band)
    e_t, k_t, m_t = target(band)
    tar20 = [(108.0, e_t, k_t, m_t)]
    assert round(float(np.max(np.abs(gcd(e_t,k_t,m_t)))),4) == 0.0100
    min_target_eig = float(passive6(e_t, k_t, m_t).min())
    min_layer_eig = float(min(np.linalg.eigvalsh(e.imag).min() for _, e, _, _ in L20))
    assert min_target_eig > 4.8e-9 and min_layer_eig > 8.2e-3 and float(np.linalg.eigvalsh(res20).min()) > -1e-12
    # Planted fault: removing magnetic dissipation violates 6x6 passivity
    assert float(passive6(e_t[:5], k_t[:5], 1.0).min()) < 0.0

    H_sym = np.diag([1.0, 1.0, 1.0, -1.0])
    grid_max = 0.0
    t_rms_sq, n_vals = 0.0, 0
    sym_bound_0 = 0.0
    for angle in (0.0, 30.0, 60.0, 55.0, 65.0, 75.0):
        port = int(angle in (55.0, 65.0, 75.0))
        for az in (az4 if angle else (0.0,)):
            ms = mueller_batch(scatter(band, L20, angle, az)[port])
            mt = mueller_batch(scatter(band, tar20, angle, az)[port])
            diff = np.abs(ms - mt)
            grid_max = max(grid_max, float(diff.max()))
            t_rms_sq += float(np.sum((ms[:, :, :] - mt[:, :, :]) ** 2))
            n_vals += ms.size
            if angle == 0.0:
                if curves_only:
                    return np.column_stack([band, *((m[:, 0, 3] + m[:, 3, 0])/2 for m in (mt, ms))])
                if peak_ratio_only:
                    return np.abs(ms[:, 0, 3]).max() / np.abs(mt[:, 0, 3]).max()
                sym_bound_0 = float(np.max(np.abs(mt - H_sym @ tr(mt) @ H_sym)) / 2.0)

    # The same stack at settings outside the fit, and the share of the target's coupling at the fitted settings
    def gap(angle, az, port, first=L20, second=tar20):
        return float(np.abs(mueller_batch(scatter(band, first, angle, az)[port]) - mueller_batch(scatter(band, second, angle, az)[port])).max())
    uncoupled = [(108.0, e_t, 0 * k_t, m_t)]
    opposite = {f"T{a:.0f}_az{az:.0f}": gap(a, az, 0) for a in (30.0, 60.0) for az in (180.0, 225.0, 270.0, 315.0)}
    normal_r, steep_t = gap(0.0, 0.0, 1), gap(80.0, 225.0, 0)
    coupling_r = max(gap(a, az, 1, tar20, uncoupled) for a in (55.0, 65.0, 75.0) for az in az4)
    coupling_t = min(gap(a, az, 0, tar20, uncoupled) for a in (0.0, 30.0, 60.0) for az in (az4 if a else (0.0,)))
    opp_t60_225 = float(np.abs(mueller_batch(scatter(band, L20, 60.0, 225.0)[0]) - mueller_batch(scatter(band, tar20, 60.0, 225.0)[0])).max())
    low_r15_22p5 = float(np.abs(mueller_batch(scatter(band, L20, 15.0, 22.5)[1]) - mueller_batch(scatter(band, tar20, 15.0, 22.5)[1])).max())
    extra_t_max = max(
        float(np.abs(mueller_batch(scatter(band, L20, ang, az)[0]) - mueller_batch(scatter(band, tar20, ang, az)[0])).max())
        for ang in (15.0, 45.0, 70.0)
        for az in (22.5, 67.5, 112.5)
    )
    extra_r70_max = max(
        float(np.abs(mueller_batch(scatter(band, L20, 70.0, az)[1]) - mueller_batch(scatter(band, tar20, 70.0, az)[1])).max())
        for az in (22.5, 67.5, 112.5)
    )
    assert abs(grid_max - 8.07388e-4) < 2e-8 and abs(sym_bound_0 - 6.33976e-3) < 2e-7
    assert opp_t60_225 > 6.4e-3 and low_r15_22p5 > 5.2e-3 and extra_t_max < 8.5e-4 and extra_r70_max < 6.2e-4

    assert n_vals == 1057 * 21 * 16
    # M00 is identically one after normalization, leaving 15 scored entries.
    assert math.isclose(math.sqrt(t_rms_sq/(n_vals*15/16)), 7.949205e-5, rel_tol=1e-6)
    # Check the 10-layer, two-face normal-incidence design on the 1,057-point grid.
    L10_t0, _ = decode_ideal(z["ten_layers_normal"], band)
    t0_f_s, _, t0_b_s, _ = scatter(band, L10_t0, 0.0, 0.0)
    t0_f_t, _, t0_b_t, _ = scatter(band, tar20, 0.0, 0.0)
    peak_10_t0 = max(
        float(np.abs(mueller_batch(t0_f_s) - mueller_batch(t0_f_t)).max()),
        float(np.abs(mueller_batch(t0_b_s) - mueller_batch(t0_b_t)).max()),
    )
    assert abs(peak_10_t0 - 5.270e-5) < 2e-7

    # Measured Mueller data (Warsaw CC0 + PTB CC BY 4.0) & exact 3-plate K=0 Jones factorization
    rm = np.load(HERE / "real_mueller_cc.npz")
    pauli16 = np.array([np.kron(x, y.conj()) for x in sig4 for y in sig4]).reshape(16, 16) / 4.0
    uw_meds = []
    max_3plate_err = 0.0
    for M_raw in rm["uw_M"]:
        bright = M_raw[:, 0, 0] >= 0.1
        M = M_raw / M_raw[:, :1, :1]
        H_coh = (M.reshape(-1, 16) @ pauli16).reshape(-1, 4, 4)
        w, V = np.linalg.eigh(H_coh)
        uw_meds.append(float(np.median(w[bright, 0])))
        # Dominant coherency eigenvector -> 3-plate K=0 exact factorization D(r) [[v,w],[w,v]] D(t)
        J_dom = V[bright, :, -1].reshape(-1, 2, 2)
        phi = 0.3183
        U = np.array([[math.cos(phi), -math.sin(phi)], [math.sin(phi), math.cos(phi)]])
        A = U.T @ J_dom @ U
        a, b, c, d = A.reshape(-1, 4).T
        vv, ww = np.sqrt(a * d), np.sqrt(b * c)
        rr = np.sqrt(a * b / (vv * ww))
        tt = a / (vv * rr)
        B = np.stack([vv, ww, ww, vv], 1).reshape(-1, 2, 2)
        J3 = U @ (B * np.stack([rr, 1.0 / rr], 1)[:, :, None] * np.stack([tt, 1.0 / tt], 1)[:, None, :]) @ U.T
        max_3plate_err = max(max_3plate_err, float(np.abs(mueller_batch(J_dom) - mueller_batch(J3)).max()))
    ptb_rms = [float(np.sqrt(np.mean(X * X))) for X in rm["ptb_cross"]]
    assert -0.0157 < min(uw_meds) < -0.0155 and -0.0111 < max(uw_meds) < -0.0110
    assert max_3plate_err < 1e-11
    assert 0.00218 < min(ptb_rms) < 0.00220 and 0.00476 < max(ptb_rms) < 0.00477

    return dict(
        ideal_20layer_rt_peak=grid_max,
        target_normal_ordinary_bound=sym_bound_0,
        target_6x6_min_eig=min_target_eig,
        layer_min_electric_loss=min_layer_eig,
        out_of_grid_T60_az225_peak=opp_t60_225,
        out_of_grid_R15_az22p5_peak=low_r15_22p5,
        out_of_grid_T_15_45_70_max=extra_t_max,
        out_of_grid_R70_max=extra_r70_max,
        opposite_azimuth_peaks=opposite,
        normal_reflection_peak=normal_r,
        T80_az225_peak=steep_t,
        largest_coupling_change_in_fitted_reflection=coupling_r,
        smallest_coupling_change_in_fitted_transmission=coupling_t,
        ideal_10layer_t0_both_ways_peak=peak_10_t0,
        warsaw_cc0_cloude_median_range=[min(uw_meds), max(uw_meds)],
        three_plate_jones_factorization_error_below=1e-11,
        ptb_ccby_cross_rms_min_med_max=[
            min(ptb_rms),
            float(np.median(ptb_rms)),
            max(ptb_rms),
        ],
    )


def check_chromatic_fto_blind() -> dict:
    z = np.load(HERE / "chromatic_blind.npz")
    th = float(z["threshold"])
    s_cal = z["cal_scores"]
    assert len(s_cal) == 144 and int((s_cal >= 0).sum()) == 144 and abs(float(s_cal.max()) - th) < 1e-8

    # Live Cholesky+QR score check on the 10 bundled 66x66 covariance matrices
    w = np.arange(11) * 26.4 + 435.0
    ts = [w / (w * w - 320.0**2)]
    for center in range(520, 621, 20):
        for distance in (28, 45):
            a, b = center - distance, center + distance
            ts.append(a * w / (w * w - a * a - 0.1j * a * w) - b * w / (w * w - b * b - 0.1j * b * w))
    designs = np.zeros((13, 66, 3))
    for j, t in enumerate(ts):
        for m in range(3):
            designs[j, m::6, m] = t.real
            designs[j, m + 3::6, m] = t.imag
    designs = designs.reshape(13, 11, 2, 3, 3).transpose(0, 1, 3, 2, 4).reshape(13, 66, 3)
    sample, scores = z["sample_idx"], z["blind_scores"]
    assert sample.shape == (10,) and np.issubdtype(sample.dtype, np.integer) and len(set(sample.tolist())) == 10
    assert sample.min() >= 0 and sample.max() < len(scores) == len(z["blind_case"]) == len(z["blind_chi"]) == 384
    assert z["sample_k"].shape == (10, 66) and z["sample_V"].shape == (10, 66, 66) and z["sample_chi"].shape == (10,)
    assert z["ramp_scores"].shape == (20,)
    replayed = 0
    for idx, k_vec, v_mat, chi in zip(sample, z["sample_k"], z["sample_V"], z["sample_chi"], strict=True):
        assert float(chi) < 1.2 and float(chi) == float(z["blind_chi"][int(idx)])
        L = np.linalg.cholesky(v_mat + np.eye(66) * 3.0e-9)
        q = np.linalg.solve(L, k_vec)
        u = np.linalg.solve(L, designs)
        Q = np.linalg.qr(u, mode="reduced")[0]
        sc = float(np.linalg.norm(q @ Q, axis=1).max())
        assert abs(sc - float(scores[int(idx)])) < 1e-10
        replayed += 1

    s = z["blind_scores"]
    c = z["blind_case"]
    act = c[:, -1].astype(bool)
    call = s > th
    assert int((s < 0).sum()) == 0

    def sub_counts(mask):
        return [int((call & mask & act).sum()), int((mask & act).sum()), int((call & mask & (~act)).sum()), int((mask & (~act)).sum())]

    all_c = sub_counts(np.ones(len(c), dtype=bool))
    cotton_c = sub_counts(c[:, 3] == 1)
    ordinary_c = sub_counts(c[:, 3] == 0)
    cot_rev = sub_counts((c[:, 3] == 1) & (c[:, 4] == 1))
    ord_rev = sub_counts((c[:, 3] == 0) & (c[:, 4] == 1))
    cot_uni = sub_counts((c[:, 3] == 1) & (c[:, 4] == 0))
    ord_uni = sub_counts((c[:, 3] == 0) & (c[:, 4] == 0))
    by_sub = {name: sub_counts(c[:, 1] == i) for i, name in enumerate(("glass", "FTO", "ITO"))}
    fp_f_le_1 = int((call & (~act) & (z["blind_f"] <= 1.0)).sum())
    ramp_false = int((z["ramp_scores"] > th).sum())
    assert all_c == [168, 192, 5, 192] and cotton_c[:2] == [96, 96] and ord_rev[:2] == [27, 48] and ramp_false == 0

    return dict(
        scores_replayed=replayed,
        threshold=th,
        all=dict(tp=all_c[0], P=all_c[1], fp=all_c[2], N=all_c[3], fp_with_rear_le_1=fp_f_le_1),
        by_substrate={k: dict(tp=v[0], P=v[1], fp=v[2], N=v[3]) for k, v in by_sub.items()},
        cotton_all=dict(tp=cotton_c[0], P=cotton_c[1], fp=cotton_c[2], N=cotton_c[3]),
        offband_all=dict(tp=ordinary_c[0], P=ordinary_c[1], fp=ordinary_c[2], N=ordinary_c[3]),
        cotton_reversal_found=[cot_rev[0], cot_rev[1]],
        offband_reversal_found=[ord_rev[0], ord_rev[1]],
        cotton_uniform_found=[cot_uni[0], cot_uni[1]],
        offband_uniform_found=[ord_uni[0], ord_uni[1]],
        supplemental_ramp_false=[ramp_false, len(z["ramp_scores"])],
    )


def check_second_order_bound(rows) -> list:
    """Eq. (S4) at 108 nm and 555 nm. The amplitude n*dn of the equation is half the difference of the two in-plane
    permittivities. rms_index squared is their mean, and index_difference is that of the two refractive indices."""
    x = 2.0 * math.pi * 108.0 / 555.0
    out = []
    for r in rows:
        n, dn = r["rms_index"], r["index_difference"]
        dn *= math.sqrt(1.0 - (dn / (2.0 * n)) ** 2)
        k = dn**2 * ((n * x) ** 2 - math.sin(n * x) ** 2) / (8.0 * n**2 * x)
        assert abs(k - r["kmax_108nm"]) < 1e-9 * k, r["material"]
        out.append(k)
    return out


def compute(archived) -> dict:
    return dict(
        input_sizes=sizes(HERE, "stack_t0.json", "cotton_designs.npz", "drift_scores.npz", "chromatic_blind.npz", "real_mueller_cc.npz",
                          "cotton_comparisons.csv", "nanotube_fits.csv", "rt3_sweeps.csv"),
        second_order_bound_555nm=check_second_order_bound(archived["second_order_bound_555nm"]),
        bilayer_commutator=check_bilayer_and_levers(),
        kmax_transmission=check_kmax_transmission(),
        tabulated_t0_stack=check_tabulated_t0_stack(),
        mueller_two_step_ranks=check_mueller_ranks(),
        drift_blind_recount=check_drift_recount(archived["frozen_thresholds"]),
        inband_cotton_and_real_mueller=check_inband_cotton_and_real_mueller(),
        chromatic_fto_blind=check_chromatic_fto_blind(),
    )


def main():
    stored = json.loads((HERE / "results.json").read_text())
    live = compute(stored["archived"])
    if sys.argv[1:] == ["--write"]:
        stored["live"] = rounded(live)
        (HERE / "results.json").write_text(json.dumps(stored, indent=1, allow_nan=False) + "\n")
    elif sys.argv[1:]:
        sys.exit("Usage: python3 -B repro/02_extensions/verify.py [--write]")
    else:
        wrong = differences(live, stored["live"])
        if wrong:
            sys.exit("Results differ from results.json:\n" + "\n".join(wrong[:20]))

    bc = live["bilayer_commutator"]
    t0 = live["tabulated_t0_stack"]
    rk = live["mueller_two_step_ranks"]
    dr = live["drift_blind_recount"]
    ic = live["inband_cotton_and_real_mueller"]
    cb = live["chromatic_fto_blind"]
    print(
        f"PASS 02 extensions: Tr K exponent {bc['exponents_last_step'][1]:.4f}, "
        f"tabulated-index 0-deg symmetry bound {t0['ordinary_symmetric_jones_floor']:.6f}, "
        f"in-band Cotton 20-layer T+R {ic['ideal_20layer_rt_peak']:.6e} (az225 {ic['out_of_grid_T60_az225_peak']:.6f}, "
        f"PTB {ic['ptb_ccby_cross_rms_min_med_max'][0]:.4f}-{ic['ptb_ccby_cross_rms_min_med_max'][2]:.4f}), "
        f"Mueller ranks R1={rk['R1_70deg']['k_directions_drift']}/36 RT3={rk['RT3_45deg']['k_directions_drift']}/36, "
        f"blind drift RT3 {dr['RT3_new']['all']['active_found']}/200 ({dr['RT3_new']['all']['inactive_false']}/280 false), "
        f"chromatic glass and coatings {cb['all']['tp']}/{cb['all']['P']} ({cb['all']['fp']}/{cb['all']['N']} false)"
    )
    print(
        "ARCHIVED multi-hour stack searches and simulator sweeps (SOURCES.md): "
        "Supplementary Table S4 misfits of the oblique simulated stacks, re-optimized tilted ideal stacks, "
        "blind counts with static calibration, tolerance sweeps, and 1/wavelength chromatic drift probe."
    )


if __name__ == "__main__":
    main()
