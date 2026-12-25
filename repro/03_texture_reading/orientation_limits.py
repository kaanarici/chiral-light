"""Largest and lowest dissymmetry of the calculated crystal over every direction of light and every mixture of directions.
Light whose squared direction cosines on the crystal axes are w sees the signal w.R(E) and the absorption w.S(E), so a mixture
of grains is again a point w >= 0. Scaled to an absorption peak of 1, these points fill a polytope and the extreme of w.R(E)
lies at one of its corners. The corners therefore give the extremes exactly, on the 1 meV energy grid of ../06_direction."""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import HalfspaceIntersection
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"06_direction"))
import verify as crystal
GRID = crystal.E

def corners(version, width):
    D = crystal.axes_spectra(version, width); R, S = (np.stack([D[c][i] for c in "xyz"], 1) for i in (0, 1)); R, S = R/S.max(), S/S.max()
    walls = np.r_[np.c_[S, -np.ones(len(S))], np.c_[-np.eye(3), np.zeros(3)]]      # absorption at most 1, no negative weight
    w = HalfspaceIntersection(walls, np.full(3, .05)).intersections; absorption = w@S.T
    keep = absorption.max(1) > 1-1e-9; return w[keep]@R.T, absorption[keep] > 1-1e-9   # signal at each corner, energies where it peaks

def limits(width):
    """largest magnitude at any energy, and lowest value 63 meV below the absorption peak"""
    top, red = 0., np.inf
    for v in crystal.VERSIONS:
        signal, peak = corners(v, width); top = max(top, abs(signal).max()); i, p = np.nonzero(peak); p, i = p[p >= 63], i[p >= 63]; red = min(red, signal[i, p-63].min())
    return dict(largest=float(top), lowest_63_below=float(red))

def narrow(width):
    """largest magnitude for a narrow line, on a 0.25 meV grid"""
    keep = crystal.E; crystal.E = np.arange(-12*width, 60+4*width, .25)
    try: return max(float(abs(corners(v, width)[0]).max()) for v in crystal.VERSIONS)
    finally: crystal.E = keep

def envelope(width, offsets):
    """lowest and highest value over the six versions at each energy (meV) from the absorption peak"""
    low, high = np.full(len(offsets), np.inf), np.full(len(offsets), -np.inf)
    for v in crystal.VERSIONS:
        signal, peak = corners(v, width); i, p = np.nonzero(peak)
        for k, d in enumerate(offsets):
            ok = (p+d >= 0) & (p+d < len(GRID)); y = signal[i[ok], p[ok]+d]
            if len(y): low[k], high[k] = min(low[k], y.min()), max(high[k], y.max())
    return low, high
