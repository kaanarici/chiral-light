"""Normal-incidence circular dichroism from a converged Quantum ESPRESSO potential, finite q, no sum over states.

  M_a(k,q) = <u_c(k+q/2)| [v_a(k+q/2)+v_a(k-q/2)]/2 + i q s_a |u_v(k-q/2)>,   q || z
  v = dH/dk (kinetic + nonlocal, spin-orbit included),  s = (sigma_y, -sigma_x)/2
  R(E) = d/dq sum_cv,k -2 Im(M_x* M_y) delta(E - E_cv) / volume

QE supplies the self-consistent local potential and one set of spinors. This file rebuilds the full
plane-wave Hamiltonian H(k) = |k+G|^2/2 + V_loc + V_NL(k), adds numerical near-gap eigenstates at a few nodes
(block Davidson), and interpolates H(k) in that basis. QE eigenvalues at other k points provide a check on the interpolation.
Atomic units inside (Ha, bohr).
"""
import json, os, re, sys, time
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np, h5py
from scipy.interpolate import CubicSpline
from scipy import fft as sfft
from scipy.linalg import eigh, get_blas_funcs
from scipy.special import spherical_jn, sph_harm_y, ndtr

if os.environ.get("CD_GPU") == "1":
    import cupy as xp
    import cupyx.scipy.fft as xfft
    CT, FT, FKW = xp.complex64, xp.float32, {}
    cpu = xp.asnumpy
else:
    xp, xfft, FKW = np, sfft, dict(workers=-1)
    CT, FT = (np.complex64, np.float32) if os.environ.get("CD_SP") == "1" else (np.complex128, np.float64)
    cpu = np.asarray
from threadpoolctl import threadpool_limits
from concurrent.futures import ThreadPoolExecutor
POOL = ThreadPoolExecutor(int(os.environ.get("CD_THREADS", 8)))
HA, BOHR = 27.211386245988, 0.529177210903
T0 = time.time()
log = lambda *a: print(f"[{time.time()-T0:7.1f}]", *a, flush=True)


class UPF:
    def __init__(self, path):
        t = Path(path).read_text()
        arr = lambda tag: np.array(re.search(rf"<{tag}\b[^>]*>(.*?)</{tag}>", t, re.S).group(1).split(), float)
        r, rab = arr("PP_R"), arr("PP_RAB")
        n = int(re.search(r'number_of_proj="\s*(\d+)', t).group(1))
        self.l = []; self.j = []; self.f = []
        q = np.arange(0, 14, 0.02)
        for i in range(1, n + 1):
            m = re.search(rf"<PP_BETA\.{i}\b([^>]*)>(.*?)</PP_BETA\.{i}>", t, re.S)
            l = int(re.search(r'angular_momentum="\s*(\d+)', m.group(1)).group(1))
            b = np.array(m.group(2).split(), float); k = len(b)
            jm = re.search(rf"<PP_RELBETA\.{i}\b([^>]*)/?>", t).group(1)
            w = rab[:k].copy(); w[1:-1:2] *= 4; w[2:-1:2] *= 2; w /= 3     # Simpson
            g = np.array([np.sum(w * b * r[:k] * spherical_jn(l, x * r[:k])) for x in q])
            self.l.append(l); self.j.append(float(re.search(r'jjj="\s*([\d.Ee+-]+)', jm).group(1))); self.f.append(CubicSpline(q, g))
        self.D = arr("PP_DIJ").reshape(n, n) / 2          # Ry -> Ha

    def projectors(self, K, vol):
        """spin-angle projectors beta(K) [nfun, 2, nG] and the D matrix in the same order"""
        q = np.linalg.norm(K, axis=1); th = np.arccos(np.clip(K[:, 2] / np.maximum(q, 1e-12), -1, 1)); ph = np.arctan2(K[:, 1], K[:, 0])
        Y = {(l, m): sph_harm_y(l, m, th, ph) for l in set(self.l) for m in range(-l, l + 1)}
        out, tag = [], []
        for i, (l, j, f) in enumerate(zip(self.l, self.j, self.f)):
            rad = 4 * np.pi / np.sqrt(vol) * (-1j) ** l * f(q)
            for mj in np.arange(-j, j + 1):
                a, b = np.sqrt((l + mj + .5) / (2 * l + 1)), np.sqrt(max(l - mj + .5, 0) / (2 * l + 1))
                cu, cd = (a, b) if j > l else (-b, a)
                mu, md = round(mj - .5), round(mj + .5)
                out.append([rad * cu * Y[l, mu] if abs(mu) <= l else 0 * rad, rad * cd * Y[l, md] if abs(md) <= l else 0 * rad])
                tag.append((i, l, j, mj))
        D = np.array([[self.D[a[0], b[0]] if a[1:] == b[1:] else 0. for b in tag] for a in tag])
        return np.array(out), D


def read_qe(save, bands=None):
    """list of (k [bohr^-1], miller, u [2, nG, nband], eps [Ha]) for each k of a QE bands run"""
    root = ET.parse(save / "data-file-schema.xml").getroot().find("output")
    cell = np.array([root.find(f"atomic_structure/cell/a{i}").text.split() for i in (1, 2, 3)], float)
    alat = float(root.find("atomic_structure").get("alat"))
    res = []
    for ik, ks in enumerate(root.findall("band_structure/ks_energies"), 1):
        k = np.array(ks.find("k_point").text.split(), float) * 2 * np.pi / alat
        e = np.array(ks.find("eigenvalues").text.split(), float)
        with h5py.File(save / f"wfc{ik}.hdf5") as h:
            m = h["MillerIndices"][:]; b = range(*(bands or (0, len(e))))
            c = h["evc"][b.start:b.stop].astype(float).view(complex)
        c = c.reshape(len(b), -1, len(m)).transpose(1, 2, 0); e = e[b.start:b.stop]
        if c.shape[0] == 1:                          # scalar-relativistic run: every orbital with spin up and spin down
            z = np.zeros_like(c[0]); c = np.stack([np.hstack([c[0], z]), np.hstack([z, c[0]])]); e = np.tile(e, 2)
        res.append((k, m, c, e))
    return cell, res


def read_vloc(path):
    """total local potential written by pp.x plot_num=1 (Ry) -> Ha on the dense grid"""
    t = open(path).read().split("\n"); h = t[1].split(); nr = [int(x) for x in h[:3]]; nat, ntyp = int(h[6]), int(h[7])
    i = 2; ibrav = int(t[i].split()[0]); i += 1 + (3 if ibrav == 0 else 0) + 1 + ntyp + nat
    v = np.array(" ".join(t[i:]).split(), float); assert v.size == np.prod(nr), (v.size, nr)
    return v.reshape(nr, order="F") / 2


class Ham:
    def __init__(self, d, vfile, pp, cell, ecut, shift=None, nonlocal_v=True):
        self.el, self.tau = d["el"], np.array(d["xyz"]) / BOHR
        self.cell, self.vol = cell, abs(np.linalg.det(cell)); self.B0 = 2 * np.pi * np.linalg.inv(cell).T
        self.V = read_vloc(vfile); nr = self.V.shape
        m = [np.fft.fftfreq(n, 1 / n).round().astype(int) for n in nr]
        M = np.stack(np.meshgrid(*m, indexing="ij"), -1).reshape(-1, 3); G = M @ self.B0
        ok = (G ** 2).sum(1) / 2 <= ecut
        self.mill, self.G = M[ok], G[ok]; self.idx = np.where(ok)[0]; self.ng = len(self.idx)
        self.pp = {s: UPF(f"{pp}/{s}.upf") for s in dict.fromkeys(self.el)}
        self.kin = xp.asarray(np.tile((self.G ** 2).sum(1) / 2, 2), FT); self.xV = xp.asarray(self.V, FT); self.xidx = xp.asarray(self.idx); self.xG = xp.asarray(self.G)
        log(f"{len(self.el)} atoms, {self.ng} plane waves, grid {nr}")

    def embed(self, mill, u):
        key = lambda m: (m[:, 0] + 500) * 1000000 + (m[:, 1] + 500) * 1000 + m[:, 2] + 500
        mine = key(self.mill); o = np.argsort(mine); p = np.searchsorted(mine[o], key(mill)); p = np.minimum(p, len(o) - 1); hit = mine[o][p] == key(mill)
        out = np.zeros((2, self.ng, u.shape[2]), complex); out[:, o[p[hit]]] = u[:, hit]
        return xp.asarray(out.reshape(2 * self.ng, -1), CT)

    def vloc(self, C, nb=8):
        out = xp.empty(C.shape, C.dtype, order="F"); nr = self.V.shape; N = C.shape[1]; part = (slice(0, self.ng), slice(self.ng, None))
        if xp is not np:
            V = xp.asarray(self.V, C.real.dtype)
            for s in range(2):
                for j in range(0, N, nb):
                    w = C[part[s], j:j + nb]; f = xp.zeros((w.shape[1], self.V.size), C.dtype); f[:, self.xidx] = w.T; f = f.reshape(-1, *nr)
                    f = xfft.ifftn(f, axes=(1, 2, 3), overwrite_x=True); f *= V
                    f = xfft.fftn(f, axes=(1, 2, 3), overwrite_x=True).reshape(len(f), -1)
                    out[part[s], j:j + nb] = f[:, self.xidx].T
            return out
        # one orbital per thread; the wavefunction sphere fills half the box in each direction, so pad axis by axis
        h = [int(abs(self.mill[:, a]).max()) for a in range(3)]; sx, sy = 2 * h[0] + 1, 2 * h[1] + 1
        ix, iy = self.mill[:, 0] % sx, self.mill[:, 1] % sy; loc = (ix * sy + iy) * nr[2] + self.mill[:, 2] % nr[2]
        px, py = np.r_[0:h[0] + 1, nr[0] - h[0]:nr[0]], np.r_[0:h[1] + 1, nr[1] - h[1]:nr[1]]

        V = self.V.astype(C.real.dtype)

        def one(t):
            s, j = t; f = np.zeros(sx * sy * nr[2], C.dtype); f[loc] = C[part[s], j]
            f = sfft.ifft(f.reshape(sx, sy, nr[2]), axis=2, overwrite_x=True); g = np.zeros((sx, nr[1], nr[2]), C.dtype); g[:, py] = f
            g = sfft.ifft(g, axis=1, overwrite_x=True); f = np.zeros(nr, C.dtype); f[px] = g
            f = sfft.ifft(f, axis=0, overwrite_x=True); f *= V; f = sfft.fft(f, axis=0, overwrite_x=True)[px]
            f = sfft.fft(f, axis=1, overwrite_x=True)[:, py]; f = sfft.fft(f, axis=2, overwrite_x=True).ravel()
            out[part[s], j] = f[loc]
        list(POOL.map(one, [(s, j) for s in range(2) for j in range(N)]))
        return out

    def _species(self, k, ct):
        key = (*np.round(k, 12), str(ct)); ft = xp.zeros(0, ct).real.dtype
        if getattr(self, "_key", None) != key:
            def make(s):
                f, D = self.pp[s].projectors(self.G + k, self.vol); return s, (f.reshape(len(f), -1), D)
            self._f = {s: (xp.asarray(f, ct), xp.asarray(D, ft)) for s, (f, D) in POOL.map(make, dict.fromkeys(self.el))}; self._key = key
        return self._f

    def _atoms(self, k, ct, nat=8):
        """blocks of projectors <k+G|beta> as columns; e^{-ik.tau} is dropped, it cancels in V_NL"""
        for s in dict.fromkeys(self.el):
            f, D = self._species(k, ct)[s]; at = [i for i, e in enumerate(self.el) if e == s]; nf = len(D)
            for j in range(0, len(at), nat):
                A = xp.empty((len(at[j:j + nat]) * nf, 2 * self.ng), ct)
                def make(i):                         # no BLAS here: pool threads would each wake a BLAS team
                    G, tau = self.xG, xp.asarray(self.tau[at[j + i]]); A[i * nf:(i + 1) * nf] = f * xp.tile(xp.exp(-1j * (G * tau).sum(1)), 2).astype(ct)
                list((POOL.map if xp is np else map)(make, range(len(at[j:j + nat]))))
                yield A.T, D, len(at[j:j + nat])

    def proj(self, k, C):
        b, D = [], []
        for A, d, n in self._atoms(k, C.dtype):
            b.append(cdot(A, C)); D += [d] * n
        return xp.concatenate(b), D

    def vnl(self, k, Db):
        """V_NL C from D-weighted projections"""
        out = 0; c = 0
        for A, d, n in self._atoms(k, Db.dtype):
            out = out + mul(A, Db[c:c + n * len(d)]); c += n * len(d)
        return out


def cdot(A, B):
    """A^H B; on the CPU a direct BLAS call on column-ordered arrays, without conjugated copies"""
    if xp is not np: return A.conj().T @ B
    return get_blas_funcs("gemm", (A, B))(1, np.asfortranarray(A), np.asfortranarray(B), trans_a=2)


def mul(A, B):
    if xp is not np: return A @ B
    return get_blas_funcs("gemm", (A, B))(1, np.asfortranarray(A), np.asfortranarray(B))


def dmul(D, b):
    out = xp.empty_like(b); c = 0
    for x in D:
        out[c:c + len(x)] = x @ b[c:c + len(x)]; c += len(x)
    return out


def scale(t, C, add=None):
    """t[:, None] * C (+ add), one thread per block of columns"""
    if xp is not np: return t[:, None] * C + (0 if add is None else add)
    out = np.empty(C.shape, C.dtype, order="F")
    def one(j):
        np.multiply(t, C[:, j], out=out[:, j])
        if add is not None: out[:, j] += add[:, j]
    list(POOL.map(one, range(C.shape[1]))); return out


class Model:
    """reduced basis Q with computed near-gap states at the nodes, then H(k) as a polynomial in k"""
    def __init__(self, H, Q0, nocc, nodes, nv=48, nc=32, tol=2e-4, maxit=8):
        self.H, self.nocc = H, nocc; n0 = Q0.shape[1]; cap = n0 + (nv + nc) * (len(nodes) + maxit)
        L = np.linalg.cholesky(cpu(cdot(Q0, Q0)).astype(complex))
        self.Qb = xp.empty((2 * H.ng, cap), CT, order="F"); self.Vb = xp.empty((2 * H.ng, cap), CT, order="F"); self.nb = 0
        self.g = [xp.asarray(np.tile(H.G[:, a], 2), FT) for a in range(3)]; self.H0 = np.zeros((0, 0), complex); self.P = [np.zeros((0, 0), complex)] * 3
        Q0 = mul(Q0, xp.asarray(np.linalg.inv(L).conj().T, CT)); self._add(Q0, H.vloc(Q0)); log(f"start space {self.nb}")
        self.node_info = []
        for k in nodes:
            k = np.asarray(k, float); n0 = self.nb; b, D = H.proj(k, self.Qb[:, :n0]); t = H.kin + xp.asarray(np.tile(H.G @ k + k @ k / 2, 2), FT); hist = []
            h = self.H0 + sum(k[a] * self.P[a] for a in range(3)) + cpu(cdot(b, dmul(D, b))); h[np.diag_indices(n0)] += k @ k / 2
            m = n0                                    # columns n0:m are this node's trial directions
            for it in range(maxit):
                h = (h + h.conj().T) / 2; e, y = eigh(h, subset_by_index=(nocc - nv, min(nocc + nc, m) - 1), check_finite=False)
                yx = xp.asarray(y, CT, order="F"); u = mul(self.Qb[:, :m], yx); r = scale(t, u, mul(self.Vb[:, :m], yx)); r += H.vnl(k, dmul(D, mul(b, yx))); r -= u * xp.asarray(e, FT)
                res = cpu(xp.linalg.norm(r, axis=0)); hist.append(float(res.max())); core = res[nv // 4: nv + nc // 2].max()
                if core < tol or it == maxit - 1: break
                x = t[:, None] / xp.asarray(cpu((abs(u) ** 2 * t[:, None]).sum(0)), FT); pre = 27 + x * (18 + x * (12 + 8 * x)); r *= pre / (pre + 16 * x ** 4)      # Teter-Payne-Allan
                Q = self.Qb[:, :m]
                for _ in range(2):
                    r = xp.asfortranarray(r); r -= mul(Q, cdot(Q, r)); s, z = eigh(cpu(cdot(r, r)).astype(complex)); keep = s > s.max() * (1e-12 if CT is np.complex128 else 1e-6)
                    r = mul(r, xp.asarray(z[:, keep] / np.sqrt(s[keep]), CT, order="F"))
                Vr = H.vloc(r); br, _ = H.proj(k, r); Dbr = dmul(D, br); x = scale(t, r, Vr)
                c = cpu(cdot(Q, x) + cdot(b, Dbr)); dd = cpu(cdot(r, x) + cdot(br, Dbr)); h = np.block([[h, c], [c.conj().T, dd]])
                w = r.shape[1]; self.Qb[:, m:m + w] = r; self.Vb[:, m:m + w] = Vr; m += w; b = xp.asfortranarray(xp.hstack([b, br]))
            if m > n0:                                # keep only the window states' new directions
                s, z = eigh(y[n0:] @ y[n0:].conj().T); z = xp.asarray(z[:, s > 1e-9], CT, order="F"); q, v = mul(self.Qb[:, n0:m], z), mul(self.Vb[:, n0:m], z); self._add(q, v)
            self.node_info.append(dict(k=k.tolist(), it=it, residual=hist, core_residual=float(core), added=self.nb - n0, gap=float((e[nv] - e[nv - 1]) * HA)))
            log("node", (k / BOHR).round(4), "it", it, "res %.1e -> %.1e" % (hist[0], core), "basis", self.nb, "gap %.4f eV" % self.node_info[-1]["gap"])
        # the search above may run in single precision; the basis and every operator used for CD are rebuilt in double
        Q = xp.asfortranarray(self.Qb[:, :self.nb].astype(xp.complex128)); del self.Vb, self.Qb
        if xp is not np: xp.get_default_memory_pool().free_all_blocks()
        Li = xp.asarray(np.linalg.inv(np.linalg.cholesky(cpu(cdot(Q, Q)))).conj().T, order="F"); n = self.nb
        for i in range(0, Q.shape[0], 40000): Q[i:i + 40000] = Q[i:i + 40000] @ Li            # by rows, in place
        kin = xp.asarray(np.tile((H.G ** 2).sum(1) / 2, 2)); g = [xp.asarray(np.tile(H.G[:, a], 2)) for a in range(3)]; herm = lambda A: (A + A.conj().T) / 2
        H0, P = np.zeros((n, n), complex), [np.zeros((n, n), complex) for _ in range(3)]
        for j in range(0, n, 128):                                                             # by columns: one block of V Q at a time
            q = Q[:, j:j + 128]; H0[:, j:j + 128] = cpu(cdot(Q, scale(kin, q, H.vloc(q))))
            for a in range(3): P[a][:, j:j + 128] = cpu(cdot(Q, scale(g[a], q)))
        self.H0, self.P = herm(H0), [herm(p) for p in P]
        self.Q = Q; log(f"operators rebuilt in double precision, basis {self.nb}")

    def _add(self, q, v):
        """append orthonormal columns and extend Q^H (T+V) Q and Q^H G Q"""
        n, w = self.nb, q.shape[1]; self.Qb[:, n:n + w] = q; self.Vb[:, n:n + w] = v; Q = self.Qb[:, :n + w]
        def ext(M, x):
            c = cpu(cdot(Q, x)).astype(complex); out = np.zeros((n + w, n + w), complex); out[:n, :n] = M; out[:, n:] = c; out[n:, :n] = c[:n].conj().T; out[n:, n:] = (c[n:] + c[n:].conj().T) / 2; return out
        self.H0 = ext(self.H0, scale(self.H.kin, self.Qb[:, n:n + w], self.Vb[:, n:n + w])); self.P = [ext(self.P[a], scale(self.g[a], self.Qb[:, n:n + w])) for a in range(3)]; self.nb = n + w

    def fit(self, dom, deg=2):
        H, Q = self.H, self.Q; self.dom = np.array(dom)
        self.pw = np.array([(a, b, c) for a in range(deg + 1) for b in range(deg + 1) for c in range(deg + 1) if a + b + c <= deg])
        cheb = np.cos(np.pi * (np.arange(deg + 1) + .5) / (deg + 1)); pts = cheb[self.pw]
        A = np.array([[np.prod(p ** e) for e in self.pw] for p in pts])
        W = []; Qp = Q.astype(np.complex64) if os.environ.get('CD_FIT_SP') == '1' else Q
        for p in list(pts) + [np.array([.37, .61, -.45])]:
            b, D = H.proj(self.dom[0] + p * self.dom[1], Qp); w = cpu(cdot(b, dmul(D, b))).astype(complex); W.append((w + w.conj().T) / 2)
        test = W.pop(); self.C = np.tensordot(np.linalg.inv(A), np.array(W), 1)
        self.vnl_err = float(abs(self._poly(np.array([.37, .61, -.45])) - test).max() * HA); log(f"V_NL fit: {len(pts)} points, error at an unused k {self.vnl_err*1e3:.4f} meV")
        up, dn = Q[:H.ng], Q[H.ng:]; s = cpu(cdot(up, dn)).astype(complex)
        self.sx = s + s.conj().T; self.sy = -1j * s + (-1j * s).conj().T; self.sz = cpu(cdot(up, up) - cdot(dn, dn)).astype(complex)
        self.cell = H.cell; self.vol = H.vol; self.nonlocal_v = True
        self.inorg = self._weights()
        del self.Q, self.H
        return self

    KEYS = ("H0", "P", "C", "sx", "sy", "sz", "cell", "dom", "pw")

    def save(self, path):
        np.savez(path, meta=json.dumps(dict(nocc=self.nocc, vol=self.vol, vnl_err=self.vnl_err, inorg=self.inorg, node_info=self.node_info)), **{k: np.asarray(getattr(self, k)) for k in self.KEYS})

    @classmethod
    def load(cls, path):
        z = np.load(path); m = cls.__new__(cls)
        for k in cls.KEYS: setattr(m, k, z[k])
        m.__dict__.update(json.loads(str(z["meta"]))); m.nb = len(m.H0); m.nonlocal_v = True
        return m

    def _weights(self):
        """share of the Gamma band edges inside spheres nearest to Pb/I, by real-space nearest-atom partition"""
        H = self.H; k = np.zeros(3); e, y = eigh(self.h(k), subset_by_index=(self.nocc - 4, self.nocc + 3), check_finite=False)
        nr = H.V.shape; g = np.stack(np.meshgrid(*[np.arange(n) / n for n in nr], indexing="ij"), -1).reshape(-1, 3)
        rad = dict(Pb=1.46, Sn=1.39, Br=1.20, Cl=1.02, I=1.39, Cs=2.44, C=.76, N=.71, H=.31); fr = H.tau @ np.linalg.inv(H.cell); best = np.full(len(g), 1e9); own = np.zeros(len(g), int)
        for a, f in enumerate(fr):
            q = g - f; q -= np.rint(q); r = np.linalg.norm(q @ H.cell, axis=1) - rad[H.el[a]] / BOHR; m = r < best; best[m] = r[m]; own[m] = a
        u = cpu(mul(self.Q, xp.asarray(y, order="F"))).reshape(2, H.ng, -1); out = []
        for j in range(8):
            rho = 0
            for s in range(2):
                f = np.zeros(H.V.size, complex); f[H.idx] = u[s, :, j]; rho = rho + abs(sfft.ifftn(f.reshape(nr), workers=-1).ravel()) ** 2
            rho /= rho.sum(); w = np.bincount(own, rho, len(fr)); out.append({s: float(sum(x for x, z in zip(w, H.el) if z == s)) for s in dict.fromkeys(H.el)})
        return dict(e_eV=((e - e[3]) * HA).tolist(), weights=out)

    def _poly(self, x):
        return np.tensordot(np.prod(x ** self.pw, 1), self.C, 1)

    def h(self, k, vel=False):
        x = (k - self.dom[0]) / self.dom[1]; H = self.H0 + sum(k[a] * self.P[a] for a in range(3)) + self._poly(x); i = np.diag_indices(len(H)); H[i] += k @ k / 2
        if not vel: return H
        v = []
        for a in range(2):
            m = self.P[a].copy(); m[i] += k[a]
            if self.nonlocal_v:
                e = self.pw.copy(); f = e[:, a].astype(float); e[:, a] = np.maximum(e[:, a] - 1, 0); m = m + np.tensordot(f * np.prod(x ** e, 1) / self.dom[1][a], self.C, 1)
            v.append(m)
        return H, v

    def bands(self, k, lo, hi):
        return eigh(self.h(np.asarray(k, float)), subset_by_index=(lo, hi - 1), eigvals_only=True, check_finite=False)

    def pair(self, k, q, nv, nc, spin="yx"):
        """[(energies, -2 Im(Mx* My), strength) for light wavevector +q z and -q z]; arrays are [conduction, valence]"""
        n, out, st = self.nocc, [], []
        for sg in (1, -1):
            H, v = self.h(k + np.array([0, 0, sg * q / 2]), vel=True)
            e, u = eigh(H, subset_by_index=(n - nv, n + nc - 1), check_finite=False); st.append((e, u, v))
        vm = [(st[0][2][a] + st[1][2][a]) / 2 for a in range(2)]
        s = {"yx": (self.sy, -self.sx), "yz": (self.sy, -self.sz), "0": (0 * self.sx, 0 * self.sx)}[spin]
        for (ef, uf, _), (ei, ui, _), qq in ((st[0], st[1], q), (st[1], st[0], -q)):
            M = [uf[:, nv:].conj().T @ ((vm[a] + .5j * qq * s[a]) @ ui[:, :nv]) for a in range(2)]
            out.append((ef[nv:, None] - ei[None, :nv], -2 * (M[0].conj() * M[1]).imag, .5 * (abs(M[0]) ** 2 + abs(M[1]) ** 2)))
        return out


def in_plane_mesh(cell, nk, kmax, sym):
    """Points with |kx|, |ky| < kmax (a rectangle) on an nk x nk zone mesh that the crystal's symmetry leaves distinct, and their weight.
    d2:   three two-fold screw axes with time reversal, one quadrant.
    mono: one two-fold screw axis along y with time reversal, (kx,ky,kz) ~ (kx,-ky,kz). Both signs of kx are needed, half the plane.
    full: every point."""
    hb = np.pi / np.diag(cell)[:2]; u = (np.arange(nk) + .5) / nk * 2 - 1
    both, half = [h * u[abs(h * u) < kmax] for h in hb], [h * u[(u > 0) & (h * u < kmax)] for h in hb]
    return {"d2": (half[0], half[1], 4), "mono": (both[0], half[1], 2), "full": (both[0], both[1], 1)}[sym]


def spectrum(R, d, kmax, nk, kzs, sym, q=1e-3, nv=40, nc=40, vol=None, sigma=.04, Eg=None, spin="yx", lines_to=None):
    """integrate over the rectangle |kx|, |ky| < kmax, sampled as the symmetry sym of the crystal requires"""
    *ax, w = in_plane_mesh(R.cell, nk, kmax, sym); w = w / nk ** 2 / len(kzs)
    nv, nc = min(nv, R.nocc), min(nc, R.nb - R.nocc)
    if Eg is None:
        e = R.bands(np.zeros(3), R.nocc - 1, R.nocc + 1); Eg = e[1] - e[0]
    E = np.arange(-.55, .6001, .002); lines = []; top = np.inf
    ks = [np.array([x, y, kz * 2 * np.pi / R.cell[2, 2]]) for kz in kzs for x in ax[0] for y in ax[1]]
    with threadpool_limits(1):                      # one k-point per thread
        res = list(POOL.map(lambda k: R.pair(k, q, nv, nc, spin), ks))
    for two in res:
        for s, (de, r, a) in zip((1, -1), two):
            top = min(top, de[-1, -1], de[0, 0])
            lines.append(np.stack([(de - Eg).ravel() * HA, s * r.ravel() / 2 / q, a.ravel() / 2], 1))
    L = np.concatenate(lines); L = L[L[:, 0] < .9]
    if lines_to is not None:                        # detuning (eV), rotatory line (eV^2), absorption line (eV^2/Angstrom): already weighted
        np.savez_compressed(lines_to, L=np.c_[L[:, 0], L[:, 1] * HA ** 2 * BOHR ** 3 * w / (vol or R.vol * BOHR ** 3), L[:, 2] * HA ** 2 * BOHR ** 2 * w / (vol or R.vol * BOHR ** 3)], Eg=Eg * HA)
    c = HA ** 2 * BOHR ** 3 * w / ((vol or R.vol * BOHR ** 3))
    g = np.exp(-.5 * ((E[:, None] - L[:, 0]) / sigma) ** 2) / np.sqrt(2 * np.pi) / sigma
    cum = lambda hi: float((L[:, 1] * (ndtr((hi - L[:, 0]) / sigma) - ndtr((-.55 - L[:, 0]) / sigma))).sum() * c * 1e6)
    assert nk % 2 == 0
    return dict(I=cum(.30), windows={str(h): cum(h) for h in (.15, .2, .25, .3, .4, .5)}, Eg_eV=Eg * HA, E=E.tolist(),
                R=(g @ L[:, 1] * c).tolist(), S=(g @ L[:, 2] * HA ** 2 * BOHR ** 2 * w / (vol or R.vol * BOHR ** 3)).tolist(),
                complete_to_eV=float((top - Eg) * HA), nkpts=len(ax[0]) * len(ax[1]) * len(kzs))
