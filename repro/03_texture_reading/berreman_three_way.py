"""Checks with the 4x4 solver: 60 degree spectra, flat twisted stacks, thin films, modulator strain and replicate traces.
Coverage: the two base tables hold 24 diffraction readings x 36 optical settings each, archived and spot-checked here. The
extra tables (other thicknesses, calibration moved by two standard deviations) cover six readings, and the 500 nm
thickness test at 516 nm covers four."""
import json
from pathlib import Path
import numpy as np
import berreman_solver as sv
import berreman_tilted as tl
import flat_twist as fl
import flat_search as S
import flat_survivors as V
from printed.stored import differences

HERE = Path(__file__).resolve().parent


def rg(v):
    return [float(np.min(v)), float(np.max(v))]


def summary():
    out = {}
    # 1. Two-route 4x4 vs 3x3 solver check + planted faults (unflipped back face & acausal KK bump)
    kx = np.sin(np.pi / 3)
    a = np.array([0.5, 0.3, np.sqrt(0.66)])
    F = np.diag([1.0, -1.0])
    I = np.eye(3)
    Z = np.zeros((3, 3))
    g = (
        sv.uniaxial((2.3 + 0.45j) ** 2, (2.0 + 0.1j) ** 2, a),
        sv.uniaxial(1 + 0.01j, 1 + 0.02j, a),
        sv.uniaxial(0.01 + 0.02j, 0.05j, a),
        3.1,
    )
    f, b = sv.stack([g], kx)[0], sv.stack([g], kx, True)[0]
    routes = max(abs(f - sv.modes3(*g[:3], kx, 3.1)[0]).max(), abs(b - sv.modes3(*g[:3], kx, 3.1, True)[0]).max())
    recip = abs(b - F @ f.T @ F).max()
    fault = abs(sv.stack([g], kx, True, False)[0] - F @ f.T @ F).max()
    loss = (sv.uniaxial(5.3, 4.0, a), I, sv.uniaxial(0.02, 0.05, a), 2.0)
    P = sv.propagate(sv.tangential(*loss[:3], kx), loss[3])
    t, r = sv.match(P, kx, False)
    t = t / sv.outer(kx)[:, None]
    energy = abs(t.conj().T @ t + r.conj().T @ r - np.eye(2)).max()
    L = 1.0 / (2.45**2 - fl.EV**2 - 0.04j * fl.EV) * 0.3
    kk = lambda n: abs(fl.KK @ n.imag - (n.real - n.real[380]))[100:].max()
    bump = L + 0.15 * np.exp(-((fl.EV - 2.3) / 0.05) ** 2)
    assert max(routes, recip, energy) < 1e-13 and fault > 1e-2 and kk(L) < 0.03 < 0.1 < kk(bump)
    out["solver_checks"] = dict(
        two_routes_reciprocity_and_energy_below=1e-13,
        fault_unflipped_back=float(fault),
        kk_causal=float(kk(L)),
        fault_kk_acausal=float(kk(bump)),
    )

    # 2. Ranges over 24 diffraction readings x 36 optical settings (tensor and grains), with three readings recomputed
    base = {k: np.load(HERE / f"table_{k}_base.npz")["base"] for k in ("tensor", "grains")}
    extra = {k: np.load(HERE / f"table_{k}_extra.npz") for k in ("tensor", "grains")}
    K = [str(k) for k in np.load(HERE / "table_tensor_base.npz")["keys"]]
    live = 0.0
    for kind, tex in (("tensor", 7), ("tensor", 23), ("grains", 23)):
        for w, i in enumerate((200, 216)):
            p = tl.predict(kind, tex, i)
            live = max(live, *(abs(p[k] - base[kind][w, tex, j]).max() for j, k in enumerate(K)))
    assert live < 1e-3
    env = {k: {w: {n: rg(base[k][j][:, m]) for m, n in enumerate(K)} for j, w in enumerate(("500", "516"))} for k in base}
    c516_2sd_ceil = max(
        float(extra[k][s][1][:, 0].max())
        for k in base
        for s in extra[k].files
        if s.startswith("sd")
    )
    c516_dH500_ceil = max(
        float(tl.predict("tensor", tex, 216, dH=500.0)["A_C"].max())
        for tex in (0, 18, 22, 23)
    )
    c500_tensor_by_dH = {"250": float(base["tensor"][0][:, 0].min())}
    for s in sorted(extra["tensor"].files):
        if s.startswith("dH"):
            c500_tensor_by_dH[s[2:]] = float(extra["tensor"][s][0][:, 0].min())
    assert c516_2sd_ceil < -25.0 and c516_dH500_ceil < -20.0
    out["oblique_envelopes"] = env
    out["C60_516_weakest_2sd_and_dH500"] = [c516_2sd_ceil, c516_dH500_ceil]
    out["C60_500_tensor_floor_by_dH"] = c500_tensor_by_dH

    # 3. 0.3 M (M) at 60 deg, 500 nm thickness sensitivity
    m_cd, m_sd = tl.CD["M"][200], tl.SD["M"][200]

    def mtest(z):
        ok = abs(z[:, 6] - m_cd) <= 2 * m_sd                       # 500 nm only
        return dict(
            A=rg(z[:, 1]),
            B=rg(z[:, 4]),
            gap=float(z[:, 1].min() - z[:, 4].max()),
            settings_matching_M_at_0=[int(ok.sum()), int(ok.size)],
        )

    both = {
        k: int(((abs(base[k][0][:, 6] - m_cd) <= 2 * m_sd) & (abs(base[k][1][:, 6] - tl.CD["M"][216]) <= 2 * tl.SD["M"][216])).sum())
        for k in base
    }
    out["settings_matching_M_at_500_and_516"] = both
    m60 = {
        k: dict(dH250=mtest(base[k][0]), **{s: mtest(extra[k][s][0]) for s in sorted(extra[k].files) if s.startswith("dH")})
        for k in base
    }
    assert m60["tensor"]["dH250"]["gap"] > 31.6 > m60["tensor"]["dH300"]["gap"]
    out["M60_500"] = m60

    # 4. 0.5 deg PEM static-strain bias & 0/90 deg beam-axis pairing with detector polarization sensitivity
    ep = np.radians(0.5)
    fC = tl.Film("C", "grains", 0, 500.0, g=tl.GRID[[7]])
    fH = tl.Film("H", "grains", 0, 500.0, g=tl.GRID[[7]])
    (kC, _), (kp, ka), _ = tl.calibrate([fC, fH], 200)
    # Build full 4x4 Mueller for racemic, R, S on C at 60 deg
    n0, dn0, rho0 = (fC.g[:, j, None] for j in range(3))
    k_all = np.c_[kC.mean(1), kC]
    hand3 = np.array([0.0, -1.0, 1.0])
    eo, ee = (n0 + 1j * k_all) ** 2, (n0 - dn0 + 1j * rho0 * k_all) ** 2
    P3, A3 = kp[:, None] * hand3, ka[:, None] * hand3
    mo, me = 1 + 1j * P3**2 / eo.imag, 1 + 1j * A3**2 / ee.imag
    az = 2 * np.pi * (np.arange(fC.naz) + 0.5) / fC.naz
    st, ct = np.sqrt(1 - fC.c2)[:, None], np.sqrt(fC.c2)[:, None]
    ax = np.stack(np.broadcast_arrays(st * np.cos(az), st * np.sin(az), ct), -1)
    ten = [tuple(x[..., None, None] for x in p) for p in ((eo, ee), (mo, me), (1j * P3, 1j * A3))]
    lay = [tuple(sv.uniaxial(u, v, ax) for u, v in ten) + (fC.q[:, None, None, None],)]
    M_faces = np.stack(
        [np.einsum("...tavw,t->...vw", sv.mueller(sv.stack(lay, kx, bk)[0]), fC.w) / len(az) for bk in (False, True)],
        -3,
    )[0]
    W_rot = np.diag([1.0, -1.0, -1.0, 1.0])
    unpaired_cd = sv.mdeg(
        (M_faces[..., 0, 3] * np.cos(ep) + M_faces[..., 0, 1] * np.sin(ep)) / M_faces[..., 0, 0] / np.cos(ep)
    ).mean(-1)
    ideal_cd = sv.mdeg(M_faces[..., 0, 3] / M_faces[..., 0, 0]).mean(-1)
    unpaired_racemate = float(unpaired_cd[0] - ideal_cd[0])
    pair_det = {}
    for a_det in (0.0, 0.01, 0.05):
        D_v = np.array([1.0, a_det, 0.0, 0.0])
        I_v = np.array([0.0, np.sin(ep), 0.0, np.cos(ep)])
        sig = lambda M: np.einsum("v,...vw,w->...", D_v, M, I_v) / np.einsum("v,...vw,w->...", D_v, M, np.array([1.0, 0.0, 0.0, 0.0]))
        cd_p = sv.mdeg((sig(M_faces) + sig(W_rot @ M_faces @ W_rot)) / 2.0 / np.cos(ep)).mean(-1)
        pair_det[str(a_det)] = dict(
            racemate=float(cd_p[0] - ideal_cd[0]),
            hand_difference=float(((cd_p - ideal_cd)[2] - (cd_p - ideal_cd)[1]) / 2.0),
        )
    clean = pair_det.pop("0.0")
    assert abs(unpaired_racemate) > 50.0 and max(map(abs, clean.values())) < 1e-9 and abs(pair_det["0.01"]["racemate"]) > 1.0
    pair_det["0.0"] = dict(errors_below=1e-9)
    out["pem_strain_pairing"] = dict(unpaired_racemate_mdeg=unpaired_racemate, paired_by_detector_pol=pair_det)

    # 5. Stacks of Table S4. The two solvers are compared at every nanometre from 450 to 700 nm,
    # and the reflection term is averaged over wavelengths 5 nm apart.
    W = json.loads((HERE / "witnesses.json").read_text())
    wit = {}
    for name, w in W.items():
        x = np.array([w["x"]])
        judged = S.judge(x, w["film"], w["model"], w["N"])
        q = {k: float(v[0]) for k, v in judged.items()}
        na, nb, step, d = S.indices(x, w["film"], w["model"])
        q["k_min"] = float(min(na.imag.min(), nb.imag.min()))
        q["N"] = w["N"]
        u = x[0, 3]
        kk_res = float(max(abs(fl.KK @ n[0].imag - (n[0].real - n[0].real[380]) + (abs(u) + s_ * u) / 2 * S.UV).max() for n, s_ in ((na, 1), (nb, -1))))
        i = np.arange(150, 401)
        A, B = na[0, i], nb[0, i]
        cd = dR = T = 0
        tail = (i >= 300) & (i % 5 == 0)
        for back in (False, True):
            lay_w = []
            for j in range(w["N"]):
                c, s = np.cos(np.radians(step[0, 0] * j)), np.sin(np.radians(step[0, 0] * j))
                e = np.zeros((len(i), 3, 3), complex)
                e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], e[:, 0, 1] = A * A * c * c + B * B * s * s, A * A * s * s + B * B * c * c, A * B, (A * A - B * B) * c * s
                e[:, 1, 0] = e[:, 0, 1]
                lay_w.append((e, I, Z, 2 * np.pi * d[0, 0] / fl.NM[i] / w["N"]))
            t_w, r_w = sv.stack(lay_w, 0.0, back)
            (T0, v_w), (_, u_w) = sv.helicity(t_w), sv.helicity(r_w)
            cd = cd + sv.mdeg(v_w / T0) / 2
            T = T + T0 / sv.outer(0.0)[0] ** 2
            dR = dR + u_w
        err_stack = float(abs(cd - fl.stack_cd(na, nb, fl.NM, w["N"], step, d)[0][0, i]).max())
        if w["tail"]:
            q["tail_reflection_part_mdeg"] = float((2 * 32980 / np.log(10) * dR / T)[tail].mean())
        assert S.admissible(judged, w["film"], w["tail"]).all() and q["k_min"] >= 0 and err_stack < 1e-6 and kk_res < 1e-9, name
        wit[name] = q
    out["flat_twist_witnesses"] = wit

    # 6. Ranges of the sampled stacks, recomputed from every sample, with a mirror-hand check of the 60 degree calculation
    Y = dict(np.load(HERE / "survivors.npz"))
    x6 = np.array([W["H_tail_six"]["x"]])
    (p_pos, _), (p_neg, _) = V.oblique(x6, "H", "six", 5, 200), V.oblique(x6, "H", "six", 5, 200, sign=-1)
    assert float(abs(p_pos + p_neg).max()) < 1e-8
    stored = json.loads((HERE / "survivor_ranges.json").read_text())
    assert Y.keys() == stored.keys() and len(Y) == 15 and sum(map(len, Y.values())) == 828
    live_ranges = {}
    for n, v in Y.items():
        film, model, count, band = n.split("_")
        live_ranges[n] = V.ranges(v, film, model, int(count), int(band == "tail"))
    wrong = differences(live_ranges, {n: v["ranges"] for n, v in stored.items()})
    assert not wrong, wrong[:5]
    hull = lambda film, key: [min(v[key][0] for n, v in live_ranges.items() if n[0] == film), max(v[key][1] for n, v in live_ranges.items() if n[0] == film)]
    out["flat_twist_60_ranges"] = {f_: {w: hull(f_, "poly60_" + w) for w in ("500", "516")} for f_ in "CMH"}

    thinned = lambda key, j: rg([v[key][j] for n, v in live_ranges.items() if n[0] == "H"])
    fg = {
        f"{th}nm": dict(constant_twist=thinned("G10_25_50_75_twist", j), constant_pitch=thinned("G10_25_50_75_pitch", j))
        for j, th in enumerate((10, 25, 50))
    }
    gi = {}
    for kind in ("tensor", "grains"):
        vals = []
        for tex in (0, 8, 23):
            H_f = tl.Film("H", kind, tex, 500.0)
            (kB,), Kb, _ = tl.calibrate([H_f], 200, True)
            C_f = tl.Film("C", kind, tex, 500.0)
            (_, kA), Ka, _ = tl.calibrate([C_f, H_f], 200)
            for th in (10.0, 25.0, 50.0):
                h = tl.Film("H", kind, tex, 500.0, d=th)
                vals.append([[1e3 * h.cd(kq, *Kq) / 32980 / h.od(kq, *Kq).mean(1)] for kq, Kq in ((kA, Ka), (kB, Kb))])
        vals = np.array(vals).reshape(3, 3, 2, -1)
        gi[kind] = {f"{int(t)}nm": dict(A=rg(vals[:, j, 0]), B=rg(vals[:, j, 1])) for j, t in enumerate((10.0, 25.0, 50.0))}
    out["thin_film_G"] = dict(flat_twist=fg, intrinsic=gi)

    # 7. Handed 600-700 nm tail & duplicate control R replicate check in deposited Zenodo tables
    h_tail = tl.REP["H"][300:]
    c_rep = tl.REP["C"]
    assert np.array_equal(c_rep[:, 0], c_rep[:, 1])
    out["H_tail_600_700"] = dict(
        S_columns=h_tail[:, 3:].mean(0).tolist(),
        R_columns=(-h_tail[:, :3].mean(0)).tolist(),
        racemic=tl.RAC["H"][300:].mean(0).tolist(),
        handed_mean=float(h_tail.mean()),
        ratio_600_to_700=float(tl.CD["H"][300] / tl.CD["H"][400]),
    )
    out["control_replicates"] = dict(
        identical_R_columns=True,
        distinct_traces=5,
        distinct_500=[float(c_rep[200, 1:].mean()), float(c_rep[200, 1:].std(ddof=1))],
        distinct_516=[float(c_rep[216, 1:].mean()), float(c_rep[216, 1:].std(ddof=1))],
    )
    return out
