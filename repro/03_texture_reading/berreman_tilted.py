"""Mechanisms A and B: tilted uniaxial crystals, calibrated to each film's own normal-incidence R and S data."""
import itertools as it
from pathlib import Path
import numpy as np
import berreman_solver as sv
HERE = Path(__file__).resolve().parent
with np.load(HERE/'deposited_tables.npz') as z:
    NM = z['nm'].astype(float)
    OD = {k: z['A_'+k].astype(float) for k in 'CMH'}                        # racemic, R, S
    REP = {k: np.c_[-z['rep_'+k][:, 4:7], z['rep_'+k][:, 7:10]].astype(float) for k in 'CMH'}
    RAC = {k: z['rep_'+k][:, 1:4].astype(float) for k in 'CMH'}
    FLIP = {k: z['flip_'+k].astype(float) for k in 'CMH'}
CD = {k: v.mean(1) for k, v in REP.items()}
SD = {k: v.std(1, ddof=1) for k, v in REP.items()}
with np.load(HERE/'textures.npz') as z:
    TEX, TILT = z['weights'].astype(float), z['tilt_deg'].astype(float)
C2 = np.cos(np.radians(TILT))**2
D = dict(C=276.87, M=239.39, H=250.)
GRID = np.array(list(it.product([2., 2.3, 2.6], [.18, .30], [.15, .60], [0., .013, .02])))
HAND = np.array([-1., 1.])                                                  # R, S


class Film:
    def __init__(s, name, kind, tex, wl, g=GRID, d=None, gap=None, width=5, naz=6):
        s.name, s.kind, s.g = name, kind, g
        s.gap = (g[:, 3] if name == 'C' else np.zeros(len(g))) if gap is None else np.full(len(g), gap)
        s.q = 2*np.pi*(D[name] if d is None else d)/wl*np.ones(len(g))
        w = TEX[tex, 'CMH'.index(name)].reshape(-1, width)
        c = C2.reshape(-1, width)
        t = w.sum(1)
        s.w, s.c2 = t[t > 0], ((w*c).sum(1)[t > 0]/t[t > 0])
        s.u, s.naz = float(s.w@s.c2), naz

    def solve(s, k, kp, ka, theta=0., faces=(False, True), full=False):
        """Mean power and helicity contrast, axes (face, setting, hand). kp, ka are Im K of the S hand."""
        kx = np.sin(np.radians(theta))
        n, dn, rho = (s.g[:, i, None] for i in range(3))
        eo, ee = (n+1j*k)**2, (n-dn+1j*rho*k)**2
        P, A = kp[:, None]*HAND, ka[:, None]*HAND
        mo, me = 1+1j*P**2/eo.imag, 1+1j*A**2/ee.imag                       # least magnetic loss that keeps the crystal passive
        P, A = 1j*P, 1j*A
        if s.kind == 'tensor':
            mix = lambda a, b: (a+(1-s.u)/2*(b-a), a+s.u*(b-a))
            ax, ten, q = np.array([0., 0., 1.]), [mix(a, b) for a, b in ((eo, ee), (mo, me), (P, A))], s.q[:, None]
        else:
            az = 2*np.pi*(np.arange(s.naz)+.5)/s.naz if theta else np.zeros(1)
            st, ct = np.sqrt(1-s.c2)[:, None], np.sqrt(s.c2)[:, None]
            ax = np.stack(np.broadcast_arrays(st*np.cos(az), st*np.sin(az), ct), -1)
            ten = [tuple(a[..., None, None] for a in p) for p in ((eo, ee), (mo, me), (P, A))]
            q = s.q[:, None, None, None]
        lay = [tuple(sv.uniaxial(a, b, ax) for a, b in ten)+(q,)]
        T, V = [], []
        for f in faces:
            t = sv.stack(lay, kx, f)[0]
            a, b = sv.helicity(t)
            if s.kind == 'grains':
                a, b = (np.einsum('...ta,t->...', x, s.w)/len(az) for x in (a, b))
            T.append(a); V.append(b)
        T, V = np.array(T), np.array(V)
        g = s.gap[:, None]
        return (1-g)*T+g*sv.blank(kx), (1-g)*V

    def od(s, k, kp, ka):
        return -np.log10(s.solve(k, kp, ka, faces=(False,))[0][0]/sv.blank(0.))   # M00 is face independent by reciprocity

    def fit_k(s, kp, ka, i, tol=1e-8):
        goal = OD[s.name][i, 1:]
        lo, hi = np.full((len(s.g), 2), 1e-4), np.full((len(s.g), 2), 4.)
        x = np.clip(goal*np.log(10)/(2*s.q[:, None]), .01, 3)
        h = 1e-4
        for _ in range(40):
            y = s.od(x, kp, ka)-goal
            if abs(y).max() < tol:
                return x
            lo, hi = np.where(y < 0, x, lo), np.where(y < 0, hi, x)
            nx = x-y*h/(s.od(x+h, kp, ka)-goal-y)
            x = np.where((nx > lo) & (nx < hi), nx, np.sqrt(lo*hi))
        raise RuntimeError('absorption fit did not converge')

    def cd(s, k, kp, ka, theta=0.):
        T, V = s.solve(k, kp, ka, theta)
        c = sv.mdeg(V/T).mean(0)
        return (c[:, 1]-c[:, 0])/2


def calibrate(films, i, iso=False, target=None):
    """Alternate absorption and Newton CD fits. iso: one film, Kperp=Kpar. Otherwise the two films share (Kperp,Kpar)."""
    n = len(films[0].g)
    goal = np.array([CD[f.name][i] for f in films]) if target is None else np.asarray(target, float)
    x = np.zeros((n, 1 if iso else 2))
    full = lambda x: (x[:, 0], x[:, -1])
    for turn in range(6):
        ks = [f.fit_k(*full(x), i) for f in films]
        y = np.stack([f.cd(k, *full(x)) for f, k in zip(films, ks)], -1)
        if abs(y-goal).max() < 1e-6:
            break
        for _ in range(2):
            y = np.stack([f.cd(k, *full(x)) for f, k in zip(films, ks)], -1)
            J = np.stack([(np.stack([f.cd(k, *full(x+1e-4*e)) for f, k in zip(films, ks)], -1)-y)/1e-4 for e in np.eye(x.shape[1])], -1)
            x = x+np.linalg.solve(J, (goal-y)[..., None])[..., 0]
    return ks, full(x), abs(y-goal).max()


def predict(kind, tex, i, g=GRID, dH=250., theta=60., gapM=0., target=None, **a):
    wl = NM[i]
    F = {k: Film(k, kind, tex, wl, g, dH if k == 'H' else None, gapM if k == 'M' else None, **a) for k in 'CMH'}
    (kC, kH), K, res = calibrate([F['C'], F['H']], i, target=target)
    kM = F['M'].fit_k(*K, i)
    out = dict(A_C=F['C'].cd(kC, *K, theta), A_M=F['M'].cd(kM, *K, theta), A_H=F['H'].cd(kH, *K, theta), A_M0=F['M'].cd(kM, *K), residual=res)
    for j, k in enumerate('CMH'):
        (kk,), Ki, r = calibrate([F[k]], i, True)
        out['B_'+k] = F[k].cd(kk, *Ki, theta)
        out['residual'] = max(out['residual'], r)
    return out
