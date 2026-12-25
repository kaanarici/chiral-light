"""Exciton CD of a layered crystal for light along x, y, z.  python bse.py TAG [nk=20] [nv=4] [nc=4] [eps=4.5,...] [lam=1.25] [axes=xyz] [q=5e-3] [deg=4] [ecx=4] [photon=2.45] [vol=..] [out=..]
photon (eV) only sets the prefactor of the summary value G printed here and stored as G_line. verify.py applies its own photon
energy for each compound.
Builds a full-zone band model from the saved potential (kept in runs/TAG/bse_model.npz and bse_Q.npy), then solves H = dE + K_exchange - W at +-q."""
import json, os, sys, time
os.environ["CD_GPU"] = "1"
from pathlib import Path
import numpy as np, cupy as cp
import cupyx.scipy.fft as xfft
sys.path.insert(0, str(Path(__file__).parent))
from cd import Ham, Model, read_qe, HA, BOHR, POOL, threadpool_limits
from record import run_inputs, saved, write
from scipy.linalg import eigh
W = Path(os.environ.get("W", str(Path.cwd()))); tag = sys.argv[1]; o = dict(a.split("=", 1) for a in sys.argv[2:]); run = W/"runs"/tag; T0 = time.time(); E3 = np.eye(3)
log = lambda *a: print("[%7.1f]" % (time.time()-T0), *a, flush=True)
j = json.load(open(run/"job.json")); d = json.load(open(W/f"structs/{j['name']}.json")); nocc = j["nocc"]
nk, NV, NC, q, lam = int(o.get("nk", 20)), int(o.get("nv", 4)), int(o.get("nc", 4)), float(o.get("q", 5e-3)), float(o.get("lam", 1.25))*BOHR; epss = [float(x) for x in o.get("eps", "4.5").split(",")]; axes = ["xyz".index(c) for c in o.get("axes", "xyz")]
cell, r = read_qe(run/"scf.save"); k0, m0, u0, e0 = r[0]; B = 2*np.pi*np.linalg.inv(cell).T; hb = np.diag(B)[:2]/2; bz = B[2, 2]; H = Ham(d, run/"vtot.dat", str(W/j["opts"].get("pp", "pp")), cell, j["ecut"]); vol = float(o["vol"])/BOHR**3 if "vol" in o else H.vol
# ---- full-zone model; the basis is kept because pair densities need it
mf, qf = run/"bse_model.npz", run/"bse_Q.npy"; rec = run/"bse_model.json"; deg = int(o.get("deg", 4)); made = dict(inputs=run_inputs(W, run, j), deg=deg, nv=12, nc=8, tol=3e-3)
if saved([mf, qf], rec, made, "The full-zone model"): R = Model.load(mf); Q = cp.asarray(np.load(qf)); log("model loaded, basis", R.nb)
else:
    f = [-.75, -.25, .25, .75]; xy = [(0., 0.)]+[(a, b) for a in f for b in f]; nodes = [np.array([a*hb[0], b*hb[1], (.25+s)*bz]) for a, b in xy for s in (-.15, .15)]
    R = Model(H, H.embed(m0, u0), nocc, nodes, nv=12, nc=8, tol=3e-3); Q = R.Q.astype(cp.complex64); np.save(qf, cp.asnumpy(Q)); log("fitting the nonlocal part")
    R.fit((np.array([0, 0, .25*bz]), np.array([1.03*hb[0], 1.03*hb[1], .2*bz])), deg=deg); R.save(mf); write(rec, made); log("model built, basis", R.nb, "nonlocal fit error meV", R.vnl_err*1e3)
cp.get_default_memory_pool().free_all_blocks()
u = (np.arange(nk)+.5)/nk*2-1; K = np.array([[a*hb[0], b*hb[1], .25*bz] for a in u for b in u]); Nk = len(K); lo, n_w = nocc-NV-16, NV+NC+32
# ---- states at k and their first-order change along each axis
gC, gP, gS = cp.asarray(R.C), [cp.asarray(x) for x in R.P], [cp.asarray(x) for x in (R.sx, R.sy, R.sz)]; gH0 = cp.asarray(R.H0); eye = cp.arange(R.nb)
def hv_gpu(k):
    x = (k-R.dom[0])/R.dom[1]; mix = lambda c: cp.tensordot(cp.asarray(c, cp.complex128), gC, 1); H_ = gH0+mix(np.prod(x**R.pw, 1)); v = []
    for a in range(3): H_ += k[a]*gP[a]
    H_[eye, eye] += k@k/2
    for a in range(3): e = R.pw.copy(); f = e[:, a].astype(float); e[:, a] = np.maximum(e[:, a]-1, 0); m = gP[a]+mix(f*np.prod(x**e, 1)/R.dom[1][a]); m[eye, eye] += k[a]; v.append(m)
    return H_, v
def point(k):
    Hk, v = hv_gpu(k); ge, U = cp.linalg.eigh(Hk); e = cp.asnumpy(ge); w = slice(lo, lo+n_w); Uw, ew = U[:, w], e[w]; rem = np.r_[0:lo, lo+n_w:len(e)]; Vf = [cp.asnumpy(U.conj().T@(m@Uw)) for m in v]; S = [cp.asnumpy(Uw.conj().T@(s@Uw)) for s in gS]; Ur = U[:, cp.asarray(rem)]; Uwn = cp.asnumpy(Uw); out = {}
    vi, ci = slice(16, 16+NV), slice(16+NV, 16+NV+NC)
    for b in axes:
        X = Vf[b][rem]/(ew[None]-e[rem][:, None]); Y = cp.asnumpy(Ur@cp.asarray(X)); st = {}
        for s in (1, -1): es, c = np.linalg.eigh(np.diag(ew)+s*q/2*Vf[b][w]); st[s] = es, c, (Uwn+s*q/2*Y)@c
        for s in (1, -1):
            (ef, cf, uf), (ei, c0, ui) = st[s], st[-s]; M = []
            for a in ((b+1) % 3, (b+2) % 3):
                ax = np.cross(E3[b], E3[a]); A = Vf[a][w]+s*q/2*(X.conj().T@Vf[a][rem]-Vf[a][rem].conj().T@X)+.5j*s*q*sum(ax[l]*S[l] for l in range(3) if ax[l]); M.append(cf[:, ci].conj().T@A@c0[:, vi])
            out[b, s] = ef[ci], ei[vi], uf[:, ci], ui[:, vi], np.array(M)
    return out
pts = [point(k) for k in K]; del gC, gP, gS, gH0; cp.get_default_memory_pool().free_all_blocks()
eg = R.bands(np.array([0, 0, .25*bz]), nocc-1, nocc+1); Eg = eg[1]-eg[0]; log("states at", Nk, "k points; gap %.4f eV" % (Eg*HA))
# ---- screened interaction on the k mesh, averaged over the mesh cell and over kz (flat bands along z)
gz, wz = np.polynomial.legendre.leggauss(12); gz, wz = gz*bz/2, wz/2
def Wq(P, Gz, eps, fine=False):
    m = 24 if fine else 4; s = ((np.arange(m)+.5)/m-.5)*2/nk; dx, dy = np.meshgrid(s*hb[0], s*hb[1], indexing="ij"); p2 = (P[..., 0, None]+dx.ravel())**2+(P[..., 1, None]+dy.ravel())**2; out = 0
    for z, w in zip(gz, wz): t = p2+(Gz+z)**2; out = out+w*(4*np.pi/t*(1-(1-1/eps)*np.exp(-t/(4*lam**2)))).mean(-1)
    return out
def head(eps):
    """mean of 4 pi/(eps(p) p^2) over the central k cell and one period along z"""
    a, b, h = hb[0]/nk, hb[1]/nk, bz/2; xt, wt = np.polynomial.legendre.leggauss(80); tot = 0
    for t0, t1 in ((0, np.arctan2(b, a)), (np.arctan2(b, a), np.pi/2)):
        th = (xt+1)/2*(t1-t0)+t0; rm = np.minimum(a/np.maximum(np.cos(th), 1e-12), b/np.maximum(np.sin(th), 1e-12)); p = (xt[None]+1)/2*rm[:, None]; tot += ((np.arctan(h/p)/h)*wt*rm[:, None]/2).sum(1)@wt*(t1-t0)/2
    sing = 4*np.pi/eps*tot/(a*b); s = xt; X, Y, Z = np.meshgrid(s*a, s*b, s*h, indexing="ij"); t = X**2+Y**2+Z**2; ww = np.einsum("i,j,k->ijk", wt, wt, wt)/8
    return sing+(4*np.pi*(1-1/eps)*-np.expm1(-t/(4*lam**2))/t*ww).sum()
Gs = [(a, b, c) for a in range(-2, 3) for b in range(-2, 3) for c in range(-9, 10) if np.linalg.norm(np.array([a, b, c])@B) < 1.6*BOHR]
key = lambda m: (m[:, 0]+500)*1000000+(m[:, 1]+500)*1000+m[:, 2]+500; mk = key(H.mill); order = np.argsort(mk); ng = H.ng
def EG(G):
    t = key(H.mill+np.array(G)); p = np.minimum(np.searchsorted(mk[order], t), ng-1); hit = mk[order][p] == t; a = cp.asarray(order[p[hit]]); b = cp.asarray(np.where(hit)[0]); return Q[a].conj().T@Q[b]+Q[a+ng].conj().T@Q[b+ng]
half = [G for G in Gs if G > (0, 0, 0) or G == (0, 0, 0)]; EGs = {G: cp.asnumpy(EG(G)) for G in half}; log(len(Gs), "G vectors in the direct term;", "norm check %.1e" % abs(EGs[0, 0, 0]-np.eye(R.nb)).max())
sets = [(b, s) for b in axes for s in (1, -1)]; nr = H.V.shape; D = Nk*NC*NV; idx = np.where(((H.G**2).sum(1)/2 <= float(o.get("ecx", 4.))) & ((H.G**2).sum(1) > 1e-9))[0]; 
gidx = H.idx[idx]; res = {}; dP = K[:, None, :2]-K[None, :, :2]
def exchange(Uc, Uv, b, s):
    """bare electron-hole exchange at momentum G+q, G=0 left out"""
    vG = 4*np.pi/((H.G[idx]+s*q*E3[b])**2).sum(1)
    A = np.empty((D, len(idx)), np.complex64); gi, xi = cp.asarray(H.idx), cp.asarray(gidx)
    def real(U): c = Q@cp.asarray(U, cp.complex64); f = cp.zeros((2, U.shape[1], H.V.size), cp.complex64); f[0][:, gi] = c[:ng].T; f[1][:, gi] = c[ng:].T; return xfft.ifftn(f.reshape(2, -1, *nr), axes=(2, 3, 4), overwrite_x=True)*H.V.size
    for k in range(Nk):
        c, v = real(Uc[k]), real(Uv[k]); p = (c[:, :, None].conj()*v[:, None]).sum(0).reshape(NC*NV, *nr); A[k*NC*NV:(k+1)*NC*NV] = cp.asnumpy(xfft.ifftn(p, axes=(1, 2, 3), overwrite_x=True).reshape(NC*NV, -1)[:, xi])
    a = cp.asarray(A*np.sqrt(vG/H.vol/Nk).astype(np.float32)); return cp.asnumpy(a@a.conj().T)
def direct(Uc, Uv, Wm):
    """sum over G of W(k-k'+G) <ck|e|c'k'> <vk|e|v'k'>*, one matrix per dielectric constant"""
    uc = cp.asarray(np.concatenate(list(Uc), 1), cp.complex64); uv = cp.asarray(np.concatenate(list(Uv), 1), cp.complex64); out = [cp.zeros((Nk, NC, NV, Nk, NC, NV), cp.complex64) for _ in epss]
    for G in Gs:
        E = cp.asarray(EGs[G]) if G in EGs else cp.asarray(EGs[tuple(-x for x in G)]).conj().T; Ac = (uc.conj().T@(E@uc)).reshape(Nk, NC, Nk, NC); Av = (uv.conj().T@(E@uv)).reshape(Nk, NV, Nk, NV).conj()
        for i in range(len(epss)):
            w = cp.asarray(Wm[i][G], cp.float32); t = w[:, None, :, None]*Ac
            for v in range(NV):
                for v2 in range(NV): out[i][:, :, v, :, :, v2] += t*Av[:, v, :, v2][:, None, :, None]
    return [x.reshape(D, D) for x in out]
Wm = []
for eps in epss:
    m = {}
    for G in Gs:
        g = np.array(G)@B; w = Wq(dP+g[:2], g[2], eps); 
        if abs(g[2]) < 1e-9 or G[:2] == (0, 0):
            z = np.where((abs(dP+g[:2])).sum(-1) < 1e-9); 
            if len(z[0]): w[z] = head(eps) if abs(g[2]) < 1e-9 else Wq(np.zeros((1, 2)), g[2], eps, True)[0]
        m[G] = w/H.vol/Nk
    Wm.append(m)
log("screened interaction ready; pair basis", D)
eV = np.arange(-.6, .4001, .002)
def spectra(Es, r, S, sg): x = (eV[:, None]-(Es-Eg)*HA)/sg; g = np.exp(-.5*x**2)/np.sqrt(2*np.pi)/sg; return g@r, g@S
acc = {}
for b, s in sets:
    Uc = [p[b, s][2] for p in pts]; Uv = [p[b, s][3] for p in pts]; dE = np.array([(p[b, s][0][:, None]-p[b, s][1][None]).ravel() for p in pts]).ravel(); M = np.array([p[b, s][4].reshape(2, -1) for p in pts]).transpose(1, 0, 2).reshape(2, -1)
    c1, c2 = HA**2*BOHR**3/Nk/vol/BOHR**3, HA**2*BOHR**2/Nk/vol/BOHR**3
    def put(name, E, T): r = -2*(T[0].conj()*T[1]).imag; S = .5*(abs(T)**2).sum(0); acc.setdefault((name, b), {})[s] = (E, r*s/2/q*c1, S/2*c2)
    put("ip", dE, M); Kx = exchange(Uc, Uv, b, s); Kd = direct(Uc, Uv, Wm); log("kernels", "xyz"[b], s, "exchange hermitian %.0e" % abs(Kx-Kx.conj().T).max())
    for i, eps in enumerate(epss):
        A = cp.asarray(Kx, cp.complex128)-Kd[i].astype(cp.complex128); Kd[i] = None; A = (A+A.conj().T)/2; A[cp.arange(D), cp.arange(D)] += cp.asarray(dE); w, X = cp.linalg.eigh(A); T = cp.asnumpy(cp.asarray(M)@X.conj()); put(eps, cp.asnumpy(w), T); del A, X, w; cp.get_default_memory_pool().free_all_blocks()
    log("solved", "xyz"[b], s)
out = dict(opts=o, nk=nk, nv=NV, nc=NC, Eg=Eg*HA, eV=eV.tolist(), res={})
for (name, b), a in acc.items():
    E = np.r_[a[1][0], a[-1][0]]; r = np.r_[a[1][1], a[-1][1]]; S = np.r_[a[1][2], a[-1][2]]; e = {}
    for sg in (.01, .04): Rr, Ss = spectra(E, r, S, sg); e[str(sg)] = dict(R=Rr.tolist(), S=Ss.tolist())
    lv = np.sort(a[1][0])[:8]; E1 = lv[0]; near = {str(s): [np.round(x[(a[s][0]-E1)*HA < .16], 12).tolist() for x in (( a[s][0]-E1)*HA*1e3, a[s][1]*1e6, a[s][2])] for s in (1, -1)}; w = np.array([(E-E1)*HA < x for x in (.06, .1)]); photon = float(o.get("photon", 2.45)); gfac = photon/1973.269804*2.2*1e3
    e.update(lines=near, binding=float((Eg-E1)*HA), levels=((lv-E1)*HA*1e3).round(2).tolist(), R_line=[float(r[x].sum()*1e6) for x in w], S_line=[float(S[x].sum()) for x in w], G_line=[float(gfac*r[x].sum()/S[x].sum()) for x in w], G_photon_eV=photon); out["res"][f"{name}_{'xyz'[b]}"] = e
    lim = (E-Eg)*HA < .3; print("BSE", tag, name, "xyz"[b], "nk", nk, "nv", NV, "| binding %.3f eV levels %s | line R %.2f S %.5f G %.3f | (+0.1) R %.2f G %.3f | to gap+0.3 R %.2f S %.5f" % (e["binding"], e["levels"][:6], e["R_line"][0], e["S_line"][0], e["G_line"][0], e["R_line"][1], e["G_line"][1], r[lim].sum()*1e6, S[lim].sum()), flush=True)
json.dump(out, open(run/f"bse_{o.get('out', f'n{nk}v{NV}')}.json", "w")); log("done")
