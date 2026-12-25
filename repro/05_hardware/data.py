import csv
from pathlib import Path

import numpy as np

LOCAL = Path(__file__).resolve().parents[2] / "external/zhang"
A = np.arange(-90, 90, 15.0)
W = np.arange(500, 676, 5.0)
PAIRS = [(6 + k, 6 - k) for k in range(1, 6)]


def s20(kind="experiment", rad=2):
    z = np.full((36, 12, 3), np.nan)
    for r in csv.DictReader(open(LOCAL / "mo_s20_spectra.csv")):
        if r["kind"] == kind and int(r["radius"]) == rad and 500 <= int(r["nm"]) <= 675 and r["cd"]:
            z[(int(r["nm"]) - 500) // 5, (int(r["angle"]) + 90) // 15] = [
                float(r[k]) for k in ("lo", "cd", "hi")
            ]
    return z[..., 1], (z[..., 2] - z[..., 0]) / 2


def even(C):
    """even part on the five +- pairs, shape (...,5) for 15..75 deg"""
    return np.stack([(C[..., i] + C[..., j]) / 2 for i, j in PAIRS], -1)


def odd(C):
    return np.stack([(C[..., i] - C[..., j]) / 2 for i, j in PAIRS], -1)
