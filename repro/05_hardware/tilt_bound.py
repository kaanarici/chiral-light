"""Sampled maxima for single rays and a tilted cone using the published tensor."""

import numpy as np
from optics import D2R, bilayer_row

cd = lambda m: m[..., 3] / m[..., 0]
Th = np.array([15, 30, 45, 60, 75.0])
az = np.arange(0, 360, 10.0)


def envelope(t, ez, w, d):
    xi = np.sin(t * D2R)
    a, b = cd(bilayer_row(w, np.stack([Th, -Th])[:, :, None], *d, xi=xi, azi=az, ez=ez))
    same = abs(a + b).max() / 2
    free = max(abs(a.max(1) + b.max(1)).max(), abs(a.min(1) + b.min(1)).max()) / 2
    return same, free


# full NA 0.85 cone, uniform in sin(angle) space, sample tilted: directions relative to the sample normal
r = np.sqrt((np.arange(14) + 0.5) / 14) * 0.85
ph = np.arange(0, 360, 15.0) * D2R
X, Y = (r[:, None] * np.cos(ph)).ravel(), (r[:, None] * np.sin(ph)).ravel()
Z = np.sqrt(1 - X**2 - Y**2)


def cone(w, th, tilt, taz, d):
    t, a = tilt * D2R, taz * D2R
    ax = np.array([-np.sin(a), np.cos(a), 0])
    k = np.stack([X, Y, Z], -1)
    R = (
        k * np.cos(t)
        - np.cross(np.broadcast_to(ax, k.shape), k) * np.sin(t)
        + ax * (k @ ax)[:, None] * (1 - np.cos(t))
    )
    xi = np.minimum(np.hypot(R[:, 0], R[:, 1]), 0.99)
    azi = np.rad2deg(np.arctan2(R[:, 1], R[:, 0]))
    m = bilayer_row(w, th, *d, xi=xi, azi=azi)
    return cd(m.mean(axis=-2))


def sample(rays, cones, tilts, cone_tilts):
    result = {}
    for t in tilts:
        values = [
            envelope(t, ez, w, d) for ez in (2.5, 4.41, 6.0) for w in rays for d in ((70, 230), (230, 70))
        ]
        result[f"{t} deg"] = dict(
            same_azimuth=max(a for a, b in values), free_azimuth=max(b for a, b in values)
        )
    for tilt in cone_tilts:
        v = single = 0.0
        for w in cones:
            for taz in range(0, 180, 30):
                a, b = cone(w, np.stack([Th, -Th])[:, :, None], tilt, taz, (70, 230))
                v = max(v, abs(a + b).max() / 2)
                single = max(single, abs(cone(w, 0.0, tilt, taz, (45, 0.0))))
        result[f"full cone, tilt {tilt}"] = dict(even=v, single_layer_cd=single)
    return result


band = np.arange(500.0, 676.0, 5.0)
out = sample(band, band, (3, 10, 30), (3, 10))
