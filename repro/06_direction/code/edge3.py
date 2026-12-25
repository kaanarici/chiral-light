"""Edge-on CD, full basis, first order in q. One full diagonalisation per k gives all three light directions.
States at k+-q/2: exact mixing inside a window of near-gap states, first-order mixing with every state outside it. Terms even in q cancel between +q and -q.
The k points follow the symmetry stored with the structure (in_plane_mesh in cd.py).
python edge3.py TAG [axes=xyz] [nk=64] [kzs=[0.25]] [model=main] [vol=..] [out=e3_NK]"""
import json, os, sys, time
os.environ.pop("CD_GPU", None)
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from cd import Model, HA, BOHR, POOL, threadpool_limits, in_plane_mesh
from record import run_inputs
from scipy.linalg import eigh
from scipy.special import ndtr
E3 = np.eye(3)
def hv(R, k):
    x = (k-R.dom[0])/R.dom[1]; H = R.H0+R._poly(x); i = np.diag_indices(len(H)); v = []
    for a in range(3): H += k[a]*R.P[a]
    H[i] += k@k/2
    for a in range(3):
        m = R.P[a].copy(); m[i] += k[a]; e = R.pw.copy(); f = e[:, a].astype(float); e[:, a] = np.maximum(e[:, a]-1, 0); c = f*np.prod(x**e, 1)/R.dom[1][a]
        for j in np.where(c != 0)[0]: m += c[j]*R.C[j]
        v.append(m)
    return H, v
def pairs(R, k, axes, q, nv, nc, buf=20):
    """for each axis the same list as edge.pair: [(dE, -2 Im M1* M2, strength) at +q, then at -q]"""
    n = R.nocc; H, v = hv(R, k); e, U = eigh(H, overwrite_a=True, check_finite=False, driver="evd"); lo, hi = max(n-nv-buf, 0), min(n+nc+buf, len(e)); w = slice(lo, hi); Uw = U[:, w]; ew = e[w]; rem = np.r_[0:lo, hi:len(e)]
    V = [U.conj().T@(m@Uw) for m in v]; S = [Uw.conj().T@(s@Uw) for s in (R.sx, R.sy, R.sz)]; Vw = [m[w] for m in V]; Vr = [m[rem] for m in V]; out = {}
    vi, ci = slice(n-lo-nv, n-lo), slice(n-lo, n-lo+nc)
    for b in axes:
        X = Vr[b]/(ew[None]-e[rem][:, None]); st = {}
        for s in (1, -1): st[s] = np.linalg.eigh(np.diag(ew)+s*q/2*Vw[b])
        res = []; a12 = ((b+1) % 3, (b+2) % 3)
        for s in (1, -1):
            (ef, cf), (ei, c0) = st[s], st[-s]; M = []
            for a in a12:
                ax = np.cross(E3[b], E3[a]); A = Vw[a]+s*q/2*(X.conj().T@Vr[a]-Vr[a].conj().T@X)+.5j*s*q*sum(ax[j]*S[j] for j in range(3) if ax[j]); M.append(cf[:, ci].conj().T@A@c0[:, vi])
            res.append((ef[ci][:, None]-ei[vi][None], -2*(M[0].conj()*M[1]).imag, .5*(abs(M[0])**2+abs(M[1])**2)))
        out[b] = res
    return out
def run(R, axes, nk, kzs, kmax, sym, q=1e-3, nv=32, nc=20, sigma=.04, vol=None):
    vol = vol or R.vol*BOHR**3; *ax, w = in_plane_mesh(R.cell, nk, kmax, sym); w = w/nk**2/len(kzs); g0 = R.bands(np.zeros(3), R.nocc-1, R.nocc+1); Eg = g0[1]-g0[0]
    ks = [np.array([x, y, kz*2*np.pi/R.cell[2, 2]]) for kz in kzs for x in ax[0] for y in ax[1]]; E = np.arange(-.3, .6001, .004); c1, c2 = HA**2*BOHR**3*w/vol, HA**2*BOHR**2*w/vol
    def one(k):
        o = {}
        for b, two in pairs(R, k, axes, q, nv, nc).items():
            t = np.zeros(4); r2 = np.zeros((2, len(E)))
            for s, (de, r, a) in zip((1, -1), two):
                d = (de-Eg).ravel()*HA; m = d < 1.1; d, r, a = d[m], s*r.ravel()[m]/2/q*c1, a.ravel()[m]/2*c2
                for i, hi in enumerate((.3, .5)): z = ndtr((hi-d)/sigma)-ndtr((-.55-d)/sigma); t[i] += r@z; t[2+i] += a@z
                g = np.exp(-.5*((E[:, None]-d)/sigma)**2)/np.sqrt(2*np.pi)/sigma; r2 += np.stack([g@r, g@a])
            o[b] = (t, r2)
        return o
    with threadpool_limits(1): res = list(POOL.map(one, ks))
    out = {}; hc = 1973.269804; m = E <= .3
    for b in axes:
        t = sum(x[b][0] for x in res); R_, S_ = sum(x[b][1] for x in res); gv = (E+Eg*HA)/hc*R_/np.maximum(S_, 1e-30); ok = m & (S_ > .05*S_[m].max()); p = abs(gv*ok).argmax()
        out["xyz"[b]] = dict(I=t[0]*1e6, I50=t[1]*1e6, S=t[2], g_peak=float(gv[p]), g_peak_at=float(E[p]), g_mean=float((R_[m]*(E[m]+Eg*HA)).sum()/hc/S_[m].sum()), Eg=Eg*HA, k=len(ks), R=R_.tolist(), S_E=S_.tolist(), E0=-.3, dE=.004)
    return out
if __name__ == "__main__":
    t0 = time.time(); W = Path(os.environ.get("W", str(Path.cwd()))); tag = sys.argv[1]; o = dict(a.split("=", 1) for a in sys.argv[2:]); nk = int(o.get("nk", 64)); d = W/"runs"/tag; mod = d/f"model_{o.get('model', 'main')}.npz"; made = json.loads(mod.with_suffix(".json").read_text())
    if made["inputs"] != run_inputs(W, d, json.loads((d/"job.json").read_text())): sys.exit(f"Model {mod.name} belongs to another ground state")
    R = Model.load(mod)
    out = run(R, ["xyz".index(c) for c in o.get("axes", "xyz")], nk, json.loads(o.get("kzs", "[0.25]")), float(o.get("kmax", .21))*BOHR, made["sym"], q=float(o.get("q", 1e-3)), vol=float(o.get("vol", 0)) or None)
    for b in out: s = out[b]; print("E3", tag, b, o, "I %.3f  I50 %.3f  S %.6f  g_peak %.3e at %.2f  g_mean %.3e  k %d  %.0fs" % (s["I"], s["I50"], s["S"], s["g_peak"], s["g_peak_at"], s["g_mean"], s["k"], time.time()-t0), flush=True)
    json.dump(dict(opts=o, **out), open(d/f"edge_{o.get('out', 'e3_%d' % nk)}.json", "w"))
