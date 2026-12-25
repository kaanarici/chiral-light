"""Search for K=0 twisted stacks: batched differential evolution, then multi-start Levenberg-Marquardt.
The evolution minimises the largest deviation on a sparse wavelength grid plus 0.15 times the RMS deviation plus penalties
for broken limits. The refinement minimises a weighted sum of squares on the same grid. The candidates are then ranked on
every wavelength by the largest deviation plus penalties (score). Penalties only guide the search. A stack counts as a fit
only if admissible() finds each limit met on its own.
The split moves the whole absorption curve of each axis. Absorption is non-negative and the index follows from it
by a Kramers-Kronig transform over 300-700 nm; the mean in-plane absorption comes from the measured OD. Models:
 one   step, split, constant birefringence, one dichroism value
 two   exciton and higher-energy continuum with separate dichroism (smooth crossover at 2.68 eV, 0.05 eV wide),
       constant + dispersive UV birefringence, free thickness
 three as two, plus separate dichroism below 2.18 eV
 six   dichroism eta(E) piecewise linear through 6 energies
 flex  dichroism eta(E) free at 12 energies in [-1,1], otherwise as two
python flat_search.py FILM MODEL TAIL(0/1) N[,N..] [generations] [LM iterations]"""
import json, sys
import numpy as np
import flat_twist as fl
KNOT = np.array([1.77, 1.95, 2.1, 2.22, 2.32, 2.4, 2.46, 2.52, 2.62, 2.85, 3.3, 4.14])
UV = fl.EV**2/(5.0**2-fl.EV**2); UV = UV-UV[380]                            # dispersive part of a 5 eV pole, transparent here
SUB = 1/(1+np.exp((fl.EV-2.18)/.05))                                       # sub-gap weight
CONT = 1/(1+np.exp(-(fl.EV-2.68)/.05))                                      # weight of the continuum above the exciton
KNOT6 = np.array([1.77, 2.2, 2.4, 2.52, 2.75, 3.5])
_h, _h6 = (np.array([[max(0., 1-abs(np.interp(e, K, np.arange(float(len(K))))-j)) for j in range(len(K))] for e in fl.EV]) for K in (KNOT, KNOT6))


def setup(film, model):
    d = fl.D[film]
    lo, hi = [-90, -60, -.4], [90, 60, .4]                                  # step, split meV, bg
    if model != 'one':
        lo += [-.4, 150 if film == 'H' else .9*d]; hi += [.4, 500 if film == 'H' else 1.1*d]
    m = dict(one=1, two=2, three=3, six=6, flex=12)[model]
    b = .5 if model == 'one' else 1.
    return np.array(lo+[-b]*m, float), np.array(hi+[b]*m, float)


def indices(x, film, model, n0=2.15):
    x = np.atleast_2d(x)
    step, split, bg = x[:, 0:1], x[:, 1:2], x[:, 2:3]
    d0 = fl.D[film]
    if model == 'one':
        uv, d, eta = 0*bg, np.full_like(bg, d0), x[:, 3:4]*np.ones(401)
    else:
        uv, d = x[:, 3:4], x[:, 4:5]
        eta = x[:, 5:6]*(1-CONT)+x[:, 6:7]*CONT if model in ('two', 'three') else x[:, 5:]@(_h6 if model == 'six' else _h).T
        if model == 'three':
            eta = eta*(1-SUB)+x[:, 7:8]*SUB
    k = BASE[film]*d0/d
    out = []
    for s in (1, -1):
        e = fl.EV-s*split/2000
        ks = np.maximum(np.stack([np.interp(e[i], fl.EV[::-1], k[i, ::-1]) for i in range(len(x))])*(1+s*eta), 0)
        out.append(n0+s*bg/2+(abs(uv)+s*uv)/2*UV+ks@fl.KK.T+1j*ks)             # each axis keeps a non-negative UV pole
    return out[0], out[1], step, d


BASE = {f: fl.template(fl.ODC[f], fl.D[f]) for f in 'CMH'}
FAST = np.r_[150:261:3, 260, 300:401:10]
TAIL_FLIP = 1.58                                                            # mdeg, 600-700 nm; the measured 1.0 M maximum is 1.5802


def spectra(x, film, model, N, idx=slice(None)):
    a, b, step, d = indices(x, film, model)
    return fl.stack_cd(a[:, idx], b[:, idx], fl.NM[idx], N, step, d)


def residual(x, film, model, N, tail, knee):
    c, h, o, _ = spectra(x, film, model, N, FAST)
    w = fl.NM[FAST]
    z = (c-fl.CD[film][FAST])/fl.SD[film][FAST]
    use = np.where(w < 599, 1., 1. if tail else 0.)
    fcap = np.where((w >= 480) & (w <= 530), fl.CEIL[film], np.where(w > 599, TAIL_FLIP if tail else 1e9, 1e9))
    r = [use*z*.3, 3*use*np.sign(z)*np.maximum(abs(z)-knee, 0), 20*np.maximum(abs(h)/fcap-.98, 0),
         20*use*np.maximum(abs(o-fl.ODC[film][FAST])/.10-.97, 0)]
    return np.concatenate(r, -1)


def judge(x, film, model, N):
    a, b, step, d = indices(x, film, model)
    c, h, o, _ = fl.stack_cd(a, b, fl.NM, N, step, d)
    z = abs(c-fl.CD[film])/fl.SD[film]
    e = abs(o-fl.ODC[film])
    return dict(z450=z[:, fl.B1].max(1), z600=z[:, fl.B3].max(1), zall=z[:, 150:].max(1), flip=abs(h[:, fl.B2]).max(1), flip600=abs(h[:, fl.B3]).max(1),
                od450=e[:, fl.B1].max(1), od700=e[:, 150:].max(1), tail=c[:, fl.B3].mean(1), cd500=c[:, 200], cd516=c[:, 216])


def admissible(j, film, tail):
    """Every limit on its own: 2 SD, 0.10 in absorbance and the measured front-back half-differences.
    With tail the first two hold from 450 to 700 nm, otherwise to 560 nm."""
    ok = (j['zall' if tail else 'z450'] <= 2) & (j['flip'] <= fl.CEIL[film]) & (j['od700' if tail else 'od450'] <= .10)
    return ok & (j['flip600'] <= TAIL_FLIP) if tail else ok


def score(j, film, tail):
    """Ranking of candidates. Penalties are added here, so a low score alone does not show that the limits hold."""
    v = np.maximum(j['flip']/fl.CEIL[film]-1, 0)+np.maximum(j['od700' if tail else 'od450']/.10-1, 0)
    s = j['z450']
    if tail:
        v = v+np.maximum(j['flip600']/TAIL_FLIP-1, 0); s = np.maximum(s, j['zall'])
    return s+100*v


def evolve(film, model, N, tail, rng, islands, pop, gens, x0=None):
    """Batched differential evolution on the sparse grid FAST: largest deviation + 0.15 RMS + penalties, independent islands."""
    lo, hi = setup(film, model); n = len(lo)
    def cost(x):
        c, h, o, _ = spectra(x, film, model, N, FAST)
        w = fl.NM[FAST]; z = abs(c-fl.CD[film][FAST])/fl.SD[film][FAST]
        b, t, m = w < 599, w > 599, (w >= 480) & (w <= 530)
        v = np.maximum(abs(h[:, m]).max(1)/fl.CEIL[film]-1, 0)+np.maximum(abs(o-fl.ODC[film][FAST])[:, b | t if tail else b].max(1)/.10-1, 0)
        s = z[:, b].max(1)
        if tail:
            v += np.maximum(abs(h[:, t]).max(1)/TAIL_FLIP-1, 0); s = np.maximum(s, z[:, t].max(1))
        return s+.15*np.sqrt((z[:, b | t if tail else b]**2).mean(1))+20*v
    x = lo+(hi-lo)*rng.uniform(size=(islands, pop, n))
    if x0 is not None: x[0, :len(x0)] = x0
    f = cost(x.reshape(-1, n)).reshape(islands, pop)
    I = np.arange(islands)[:, None]
    for g in range(gens):
        r = rng.integers(0, pop, (4, islands, pop)); best = f.argmin(1)[:, None]*np.ones(pop, int)
        F = rng.uniform(.35, .95, (islands, pop, 1)); up = rng.uniform(size=(islands, pop, 1)) < .35
        base = np.where(up, x+F*(x[I, best]-x), x[I, r[0]])
        y = base+F*(x[I, r[1]]-x[I, r[2]])
        cr = rng.uniform(size=y.shape) < rng.choice([.5, .9, 1.], (islands, pop, 1))
        y = np.where(cr, y, x)
        y = np.where((y < lo) | (y > hi), np.clip(x+(np.clip(y, lo, hi)-x)*rng.uniform(size=y.shape), lo, hi), y)
        fy = cost(y.reshape(-1, n)).reshape(islands, pop)
        ok = fy < f
        x[ok], f[ok] = y[ok], fy[ok]
    o = np.argsort(f, 1)[:, :max(4, pop//8)]
    return x[I, o].reshape(-1, n)


def search(film, model, N, tail, gens=300, iters=30, seed=0, x0=None, islands=4, pop=48):
    rng = np.random.default_rng([seed, N, ord(film), tail])
    lo, hi = setup(film, model)
    span = hi-lo
    x = evolve(film, model, N, tail, rng, islands, pop, gens, x0)
    first = x.copy()
    lam = np.full(len(x), 1e-2)
    n = len(lo); eps = 1e-5
    for it in range(iters):
        knee = 1.5 if it < iters*.6 else 1.0
        r = residual(x, film, model, N, tail, knee); f = (r**2).sum(1)
        sg = np.where(x+eps*span > hi, -1., 1.)
        X = (x[:, None]+eps*span*sg[:, None]*np.eye(n)).reshape(-1, n)
        J = ((residual(X, film, model, N, tail, knee).reshape(len(x), n, -1)-r[:, None])/(eps*sg)[..., None])
        A = J@np.swapaxes(J, 1, 2); g = (J@r[..., None])
        for _ in range(3):
            M = A+lam[:, None, None]*(np.eye(n)*np.einsum('...ii->...i', A)[:, None]+1e-4*np.eye(n))
            y = np.clip(x-span*np.linalg.solve(M, g)[..., 0], lo, hi)
            fy = (residual(y, film, model, N, tail, knee)**2).sum(1)
            ok = fy < f
            x = np.where(ok[:, None], y, x); f = np.where(ok, fy, f)
            lam = np.clip(np.where(ok, lam/4, lam*6), 1e-9, 1e6)
            if ok.all(): break
    x = np.concatenate([x, first]+([x0] if x0 is not None else []))
    j = judge(x, film, model, N)
    s = score(j, film, tail); o = np.argsort(s)
    return x[o], {k: v[o] for k, v in j.items()}, s[o]


if __name__ == '__main__':
    film, model, tail = sys.argv[1], sys.argv[2], int(sys.argv[3])
    a = [int(v) for v in sys.argv[5:]] or [300, 30]
    res = {}
    for N in map(int, sys.argv[4].split(',')):
        x, j, s = search(film, model, N, tail, *a)
        ok = admissible(j, film, tail)
        res[N] = dict(x=x[0].tolist(), score=float(s[0]), passing=int(ok.sum()), survivors=x[ok].tolist(), **{k: float(v[0]) for k, v in j.items()})
        r = res[N]
        print(film, model, 'tail' if tail else 'band', N, 'score %.2f z450 %.2f z600 %.2f flip %.1f/%.1f f600 %.2f od %.3f tail %.1f pass %d'%(
            r['score'], r['z450'], r['z600'], r['flip'], fl.CEIL[film], r['flip600'], r['od700'], r['tail'], r['passing']), np.round(x[0], 3).tolist(), flush=True)
    json.dump(res, open(f'fit_{film}_{model}_{tail}_{sys.argv[4].replace(",","-")}.json', 'w'))
