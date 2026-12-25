"""Are the deposited diffraction pictures proportional to counts, and what does the 0.3 M bound become if they are not?
C = control, M = 0.3 M, H = 1.0 M. A shared display curve V = a*log(1+n/c)**gamma is fitted to the authors' azimuthal
curve (Fig. 3g), then inverted. n is the net ring signal in units of the background."""
from tables import *
from scipy.optimize import least_squares, linprog
im = T['panels'].astype(float)
g = T['fig3g']
yy, xx = np.indices((512, 512))
RAD = np.hypot(xx-256.5, yy-502.5)
CHI = np.degrees(np.arctan2(xx-256.5, 502.5-yy))
TH = np.arange(.5, 90)
U = np.cos(np.radians(TH))**2
S = np.sin(np.radians(TH))
T3 = np.arange(7.5, 86, 2.)
WINDOWS = ((27., 31.), (26.75, 31.75), (28., 30.5))

def ring_ratios():
    z = (abs(CHI) > 6.5) & (abs(CHI) < 80)
    band = ((RAD > 21) & (RAD < 25)) | ((RAD > 34.5) & (RAD < 38))
    v = [p[z & (RAD > 27) & (RAD < 31) & (p > 4)].mean()-p[z & band & (p > 4)].mean() for p in im]
    return v[0]/v[1], v[1]/v[2]

def floor(p, y=(.43, 3.29, 10.70)):
    """Smallest 0.3 M value for one response f(tilt) >= 0 shared by the three films that reproduces C and H."""
    r = linprog(p[1], A_eq=p[[0, 2]], b_eq=[y[0], y[2]], method='highs')
    assert r.status == 0
    return r.fun

def picture(side, window=WINDOWS[0]):
    out = np.full((3, len(T3)), np.nan)
    bk = out.copy()
    for i, t in enumerate(T3):
        z = abs(side*CHI-t) <= 1
        for k in range(3):
            r = im[k][z & (RAD > window[0]) & (RAD < window[1])]
            b = np.r_[im[k][z & (RAD > 21) & (RAD < 25)], im[k][z & (RAD > 34.5) & (RAD < 38)]]
            if len(r) > 2 and (r < 5).mean() < .05 and (b < 5).mean() < .3:
                out[k, i], bk[k, i] = r.mean(), b[b > 4].mean()
    return np.maximum(out-bk, 0)

def brightness(side):
    """Mean pixel on the ring and beside it, no subtraction, zeros and mask excluded."""
    out = np.full((2, 3, len(T3)), np.nan)
    band = ((RAD > 21) & (RAD < 25)) | ((RAD > 34.5) & (RAD < 38))
    for i, t in enumerate(T3):
        z = abs(side*CHI-t) <= 1
        for k in range(3):
            for m, region in enumerate(((RAD > 27) & (RAD < 31), band)):
                v = im[k][z & region]
                if len(v) > 2 and (v < 5).mean() < .3:
                    out[m, k, i] = v[v > 4].mean()
    return out

def control_fall():
    """How far the control ring drops from 7.5 to 19.5 degrees: authors' curve against picture, both detector sides."""
    i, j = (int(np.flatnonzero(T3 == t)[0]) for t in (7.5, 19.5))
    return [dict(side=s, curve=curve(s)[0, i]/curve(s)[0, j], picture=brightness(s)[0, 0, i]/brightness(s)[0, 0, j]) for s in (1, -1)]

def curve(side):
    c, hi = g[:, 0], 53 if side > 0 else 55
    return np.array([[g[(side*c >= t-1) & (side*c < t+1), k+1].mean() if 7 < t < hi-1 else np.nan
                      for t in T3] for k in range(3)])

def invert(V, a, c, gamma):
    with np.errstate(over='ignore'):      # trial steps of the fit may overflow
        return c*np.expm1((np.maximum(V, 0)/a)**(1/gamma))

def fit(V, G, power=True):
    ok = np.isfinite(V) & np.isfinite(G)
    def res(p):
        a, c = np.exp(p[:2])
        s = np.exp(p[3:6])[:, None]
        n = invert(np.minimum(V, 1e3), a, c, np.exp(p[2]) if power else 1.)
        return (np.log(1+n)-np.log(np.maximum(G/s, .3)))[ok]
    best = min((least_squares(res, q+list(np.log([.0051, .03, .07])), loss='soft_l1', f_scale=.2)
                for q in ([4., -1., 0.], [4.5, 0., .3], [3.5, -2., -.3])), key=lambda r: r.cost)
    p = best.x
    return np.exp(p[0]), np.exp(p[1]), np.exp(p[2]) if power else 1., float(np.sqrt(np.mean(res(p)**2)))

def weights(V, par, wedge='flat'):
    out = []
    for v in invert(V, *par[:3]):
        ok = np.isfinite(v)
        z = np.interp(TH, T3[ok], v[ok])
        z[:6] = z[7] if wedge == 'flat' else 0
        out.append(z*S)
    out = np.array(out)
    return out/out.sum(1, keepdims=True)

def readings():
    rows = []
    for window in WINDOWS:
        for side in (1, -1):
            V, G = picture(side, window), curve(side)
            for power in (True, False):
                par = fit(V, G, power)
                for wedge in ('flat', 'zero'):
                    P = weights(V, par, wedge)
                    u = P@U
                    rows.append(dict(window=list(window), side=side, curve='power' if power else 'log', wedge=wedge,
                                     floor=floor(P), position=(u[0]-u[1])/(u[0]-u[2]), cos2=u.tolist(), misfit=par[3]))
    return rows

def shape(amp, width, base):
    return np.array([a*np.exp(-T3**2/2/w**2)+b for a, w, b in zip(amp, width, base)])

def planted():
    """Known textures, compressed with a known curve and 6% noise. Returns true, linearized and picture-as-counts floors."""
    def unit(v):
        q = np.array([np.interp(TH, T3, x) for x in v])*S
        return q/q.sum(1, keepdims=True)
    cases = ((6, dict(true_2_0=((200, 40, 8), (8, 10, 14), (0, .12, .45)),
                      true_2_5=((200, 40, 8), (8, 24, 30), (0, .30, .42)))),
             (7, dict(true_9_2=((200, 12, 10), (8, 20, 22), (0, .8, .8)),
                      true_6_6=((200, 14, 10), (8, 18, 24), (0, .7, .9)))))
    out = {}
    for seed, group in cases:
        rng = np.random.default_rng(seed)
        for name, spec in group.items():
            n = shape(*spec)
            lin, pic = [], []
            for _ in range(6):
                V = np.minimum(90*np.log1p(n/.4)**.6*(1+.06*rng.normal(size=n.shape)), 255)
                G = np.array([.005, .035, .08])[:, None]*(1+n)*(1+.06*rng.normal(size=n.shape))
                G[:, T3 > 52] = np.nan
                lin.append(floor(weights(V, fit(V, G))))
                pic.append(floor(unit(V)))
            out[name] = dict(truth=floor(unit(n)), linearized=lin, picture_as_counts=pic)
    return out

def solver_check():
    """The 4x4 solver of ../03_texture_bound, calibrated to C and H on each texture, then asked for M."""
    import importlib.util
    bound = HERE.parent/'03_texture_bound'
    spec = importlib.util.spec_from_file_location('optics', bound/'optics.py')
    op = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(op)
    def go(P, rho, dn, ko):
        n, ne = 2.3+1j*ko, 2.3-dn+1j*rho*ko
        f = lambda x: op.simulate(P, 1, 250., n, ne, 1j*x[0], 1j*x[1])
        r = least_squares(lambda x: f(x)['g'][[0, 2]]-[.43, 10.70], [-.001, .012], x_scale=[1e-3, 1e-2])
        assert abs(r.fun).max() < 1e-8
        return f(r.x)
    with np.load(bound/'distributions.npz') as z:
        out = dict(picture_as_counts=float(go(z['flat_0_0_0'], .85, .35, .5989849296344939)['g'][1]), linearized=[])
    for side, power in ((1, True), (1, False), (-1, True)):
        V = picture(side)
        P = weights(V, fit(V, curve(side), power))
        for rho, dn, ko in ((.85, .35, .6), (.15, .3, .75)):
            o = go(P, rho, dn, ko)
            od = o['OD']
            t, clear = 10**-A['C'][I500], 10**-(od[0]*A['M'][I500]/od[1])
            out['linearized'].append(dict(side=side, curve='power' if power else 'log', rho=rho, G_M=float(o['g'][1]),
                                          gap_in_C_percent=float(100*(t-clear)/(1-clear))))
    return out
