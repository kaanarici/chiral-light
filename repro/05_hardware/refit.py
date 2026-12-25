"""Refit the published-tensor sweep and controls using the local S20 extraction."""

from concurrent.futures import ProcessPoolExecutor

import fits
import numpy as np
import stokes as c
import tensor as b
from data import A, W, s20
from optics import bilayer_row
from scipy.optimize import least_squares


def gap_angle(gap, angle):
    E = b.evec(b.y)
    weight = np.sqrt(np.nanmean(b.h) ** 2 / 2 + 0.01**2)

    def contrast(z):
        m = bilayer_row(W[:, None], 90 - A[None] - z[14:26][None], 70 * z[0], 230 * z[1], gap=z[2:14][None])
        return m[..., 3] / m[..., 0]

    lo = np.r_[0.9, 0.9, np.zeros(12), -angle * np.ones(12)]
    hi = np.r_[1.1, 1.1, gap * np.ones(12), angle * np.ones(12)]

    def solve(seed):
        x = lo + (hi - lo) * np.random.default_rng(seed).uniform(0.2, 0.8, 26)
        return least_squares(
            lambda z: ((b.evec(contrast(z)) - E) / weight)[np.isfinite(E)],
            x,
            bounds=(lo, hi),
            x_scale=hi - lo,
            max_nfev=30,
        )

    return fits.score(contrast(min(map(solve, range(2)), key=lambda s: s.cost).x), b.y)


def metrics(o):
    return [o["even_removed"], o["even_rms"]]


def table(level):
    for lv in (level,):
        for effect in ("gain", "origin", "plate", "plate_az", "zero", "plate+origin", "plate+gain"):
            k = b.add(*effect.split("+"))
            layouts = (
                [(0, "plate")]
                if effect in ("gain", "origin")
                else [(r, t) for r in (0, 1) for t in ("plate", "pol")]
            )
            for r, t in layouts:
                o, _ = b.run(k[0], k[lv], "90-", r, t, starts=3)
                yield f"{effect} {lv} {r} {t}", metrics(o)
        for e, bounds in b.PER.items():
            o, _ = b.run([], [], per=e, perb=bounds[lv - 1], starts=2)
            yield f"{e} {lv}", metrics(o)
        yield f"gap_angle {lv}", metrics(gap_angle(*[(10, 1), (30, 3)][lv - 1]))


def plate(e, a, mode="plate", starts=3, **kw):
    return b.run(["p", "e0", "e1", "ea", "eb"], [90, e, e, a, a], "90-", 0, mode, starts=starts, **kw)


def controls_fit(part):
    if part == 0:
        yield from plate_controls()
    elif part == 1:
        yield from free_controls()
    elif part == 2:
        yield from linear_controls()
    else:
        yield from rotating_controls()


def plate_controls():
    for mode in ("plate", "pol"):
        for e, a in [(3.6, 1), (7.5, 2), (10, 2), (12.5, 2), (15, 1), (15, 3), (20, 1), (20, 3)]:
            yield f"{mode} {e} {a}", metrics(plate(e, a, mode)[0])
    for e, a in ((7.5, 2), (10, 3)):
        yield (
            f"holdout {e}",
            [plate(e, a, starts=4, wl=sl)[0]["holdout_removed"] for sl in (slice(0, 18), slice(18, 36))],
        )


def free_controls():
    for e, a in ((5, 1), (7.5, 2), (10, 3)):
        fits.EFF["plate_azimuth"] = (fits.EFF["plate_azimuth"][0], [90, e, e, a, a], [90, e, e, a, a])
        o, _, _ = fits.run(b.y, b.h, ["plate_azimuth"], starts=5)
        yield f"free {e}", metrics(o)


def linear_controls():
    for M in (0.18, 0.2, 0.22, 0.24, 0.26, 0.28, 0.3):
        tensor, _ = c.tensor_(M, 0, 3)
        free, _ = c.fitA_(M, 0, 4)
        yield f"linear {M}", metrics(tensor) + metrics(free)


def rotating_controls():
    yield "panels only", metrics(c.tensor_(0.4, 0, 4, cols=[5, 6])[0])
    for mode, effect in [("pol", "polariser_turned"), ("plate", "plate_turned")]:
        o, _, _ = fits.run(b.y, b.h, [effect, "origin"], 1, 1, mode, starts=4)
        yield f"rotating {mode}", metrics(o)


def predictions():
    for seed in (0, 1):
        for M in (0.22, 0.3):
            o, C = c.tensor_(M, 0, 2, seed=seed)
            yield f"generic {M} {seed}", o, C
        for e, a in ((7.5, 2), (10, 3)):
            o, C = plate(e, a, starts=2, seed=seed)
            yield f"plate {e} {seed}", o, C


def scatter():
    y, h = s20()
    C0 = b.predict(dict(d1=70.0, d2=230.0), "90-", 0, "plate")
    try:
        for k in range(60):
            rng = np.random.default_rng(100 + k)
            slope = np.linspace(-1, 1, 36)[:, None]
            c.y = b.y = np.where(
                np.isfinite(y),
                C0
                + rng.normal(0, 1, y.shape) * h / 2
                + rng.normal(0, 0.11, (1, 12))
                + rng.normal(0, 0.05, (1, 12)) * slope,
                np.nan,
            )
            yield round(c.tensor_(0.3, 0, 2)[0]["even_removed"], 3)
    finally:
        c.y = b.y = y


def check_data():
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "05_restack"))
    from moo_data import LOCAL, local_inputs, source

    if not local_inputs():
        raise ValueError("Run the restack extraction first")
    source(LOCAL.parent / "moo_si.pdf", "si")


def table_part(level):
    return dict(table(level))


def controls_part(part):
    return dict(controls_fit(part))


def predictions_part():
    inputs, panels = {}, {}
    for n, o, C in predictions():
        if o["even_removed"] <= 0.8 or o["even_rms"] > 0.03:
            raise ValueError(n)
        inputs[n] = {k: o[k] for k in ("d", "par", "q_u") if k in o}
        if n.endswith(" 0"):
            E = b.evec(b.y)
            panels[n] = [o["res0_90"][0], 1 - np.nansum((b.evec(C) - E) ** 2) / np.nansum(E**2)]
    return inputs, panels


def rotating():
    return metrics(c.tensor_(0.4, 1, 3)[0])


def other():
    import controls

    return controls.other_stacks(c.tensor_(0.3, 0, 3)[0])


def scatter_part():
    return list(scatter())


def rebuild():
    """Independent parts run in separate processes. Each keeps its own seeds and order."""
    import controls
    import twist

    check_data()
    with ProcessPoolExecutor(6) as pool:
        run = pool.submit
        parts = dict(measured=run(controls.measurements), markers=run(twist.markers), planted=run(controls.planted),
                     rotating_linear=run(rotating), other_stacks=run(other), scatter=run(scatter_part))
        fitted = run(predictions_part)
        sweep = [run(table_part, level) for level in (1, 2)]
        control = [run(controls_part, part) for part in range(4)]
        out = {k: v.result() for k, v in parts.items()}
        out["inputs"], out["panels"] = fitted.result()
        out["sweep"] = {k: v for f in sweep for k, v in f.result().items()}
        out["controls"] = {k: v for f in control for k, v in f.result().items()}
    return out
