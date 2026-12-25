"""Sample the admissible region of each flat-twist case (search, then a random walk whose every step meets every limit),
then predict 60 degree CD, thin-film dissymmetry and loss of circular polarisation (1-M33/M00) for every sample.
python flat_survivors.py TAG [CASES] searches again and writes surv_TAG.npz and surv_TAG.json. The archived samples are in
survivors.npz, and verify.py recomputes their ranges."""
import json, sys
import numpy as np
import flat_twist as fl, flat_search as S, berreman_solver as sv
GRID = {0: np.r_[150:261:3, 260, 300:401:10], 1: np.r_[150:261:3, 260:300:8, 300:401:10]}      # search wavelengths without and with the tail


def walk(x, film, model, N, tail, steps, rng, n=48):
    lo, hi = S.setup(film, model)
    x = x[rng.integers(0, len(x), n)].copy()
    size = np.full(n, 3e-3)
    for _ in range(steps):
        i, k = rng.integers(0, n, (2, n))
        y = x+(hi-lo)*size[:, None]*rng.normal(size=x.shape)*(rng.uniform(size=x.shape) < .4)+rng.uniform(0, 1, (n, 1))*(x[i]-x[k])*(rng.uniform(size=(n, 1)) < .5)
        ok = ((y >= lo) & (y <= hi)).all(1)
        ok &= S.admissible(S.judge(np.clip(y, lo, hi), film, model, N), film, tail)
        x[ok] = y[ok]; size = np.clip(np.where(ok, size*1.5, size*.8), 1e-6, .2)
    return x


def oblique(x, film, model, N, wl_i, theta=60., naz=16, sign=1):
    """(sample, nz setting) face-mean CD of an azimuthal powder of domains, and single-domain values (.., azimuth)."""
    a, b, step, d = S.indices(x, film, model)
    a, b = a[:, wl_i], b[:, wl_i]
    m = (a+b)/2
    nz = np.stack([m.real-dn+1j*rho*m.imag for dn in (.18, .30) for rho in (.15, .60)], 1)[..., None]
    az = 2*np.pi*np.arange(naz)/naz
    lay = []
    for j in range(N):
        p = sign*(az+j*np.radians(step))[:, None, :]
        c, s = np.cos(p), np.sin(p)
        e = np.zeros((len(x), 4, naz, 3, 3), complex)
        ea, eb = a[:, None, None]**2, b[:, None, None]**2
        e[..., 0, 0], e[..., 1, 1], e[..., 2, 2] = ea*c*c+eb*s*s, ea*s*s+eb*c*c, nz**2
        e[..., 0, 1] = e[..., 1, 0] = (ea-eb)*c*s
        lay.append((e, np.eye(3), np.zeros((3, 3)), (2*np.pi*d/fl.NM[wl_i]/N)[:, None]))
    P, S1 = [], []
    for f in (False, True):
        T, V = sv.helicity(sv.stack(lay, np.sin(np.radians(theta)), f)[0])
        P.append(sv.mdeg(V.mean(-1)/T.mean(-1))); S1.append(sv.mdeg(V/T))
    return np.mean(P, 0), np.mean(S1, 0)


def thin(x, film, model, N, thick, pitch):
    """G = 1000 CD/(32980 OD) at 500 nm for the same crystal at other thicknesses. pitch: constant pitch, else constant total twist."""
    a, b, step, d = S.indices(x, film, model)
    out = []
    for t in thick:
        c, _, o, _ = fl.stack_cd(a[:, 200:201], b[:, 200:201], fl.NM[200:201], N, step*(t/d if pitch else 1), t)
        out.append(1e3*c[:, 0]/32980/o[:, 0])
    return np.array(out)                                                     # (thickness, sample)


def depol(x, film, model, N, i):
    a, b, step, d = S.indices(x, film, model)
    M = sv.mueller(fl.stack_cd(a[:, i:i+1], b[:, i:i+1], fl.NM[i:i+1], N, step, d)[3])[:, 0]
    M = M/M[:, :1, :1]
    return 1-M[:, 3, 3], np.stack([abs(M[:, 0, 1]), abs(M[:, 0, 2]), abs(M[:, 1, 3]), abs(M[:, 2, 3])]).max(0)


rngf = lambda v: [float(np.min(v)), float(np.max(v))]


def ranges(y, film, model, N, tail):
    """Smallest and largest value of every prediction over the samples y, all of which must meet the limits."""
    lo, hi = S.setup(film, model); q = S.judge(y, film, model, N)
    if not (S.admissible(q, film, tail).all() and ((y >= lo) & (y <= hi)).all()): raise ValueError(f'{film} {model} {N}: a sample breaks a limit')
    r = {k: rngf(q[k]) for k in ('tail', 'cd500', 'cd516', 'z450', 'z600')}
    for i, w in ((200, '500'), (216, '516')):
        p, one = oblique(y, film, model, N, i)
        r['poly60_'+w], r['single60_'+w] = rngf(p), rngf(one)
        r['depol_'+w], r['linear_'+w] = map(rngf, depol(y, film, model, N, i))
    if film == 'H':
        for pitch in (0, 1):
            r['G10_25_50_75_'+('pitch' if pitch else 'twist')] = [rngf(v) for v in thin(y, film, model, N, (10., 25., 50., 75.), pitch)]
    return r


SEED = {('H', 'six', 5): np.array([[-64.54566742920542, -7.026823021814255, -0.048912048980995, -0.20325175755036426, 282.90044732692326, 0.1827681492886935, 0.004666809960406781, 0.21720981085390553, 0.14043421229817615, 0.10492667343086795, 0.4578317903382612]])}   # refined separately from an earlier search
CASES = [('H', 'two', n, 0) for n in (2, 3, 4, 5, 6, 8)]+[('H', 'six', 5, 1), ('H', 'flex', 5, 1)]+[('M', 'two', n, 0) for n in (4, 10)]+[('C', m, n, 0) for m, n in (('one', 2), ('one', 4), ('two', 2), ('two', 4), ('two', 8))]
if __name__ == '__main__':
    rng = np.random.default_rng(20261223)
    todo = [CASES[i] for i in map(int, sys.argv[2].split(','))] if len(sys.argv) > 2 else CASES
    keep, rep = {}, {}
    for film, model, N, tail in todo:
        S.FAST = GRID[tail]
        x, j, s = S.search(film, model, N, tail, 350, 40, seed=1, islands=5, x0=SEED.get((film, model, N)))
        name = f'{film}_{model}_{N}_{"tail" if tail else "band"}'
        ok = S.admissible(j, film, tail)
        r = rep[name] = dict(best={k: float(v[0]) for k, v in j.items()}, score=float(s[0]), passes=bool(ok.any()), x=x[0].tolist())
        if ok.any():
            y = walk(x[ok], film, model, N, tail, 250, rng)
            y = np.concatenate([y, x[ok][:8]]); keep[name] = y
            r['ranges'] = ranges(y, film, model, N, tail)
        print(name, r['score'], json.dumps(r.get('ranges')), flush=True)
    tag = sys.argv[1]
    np.savez_compressed(f'surv_{tag}.npz', **keep); json.dump(rep, open(f'surv_{tag}.json', 'w'), indent=1)
