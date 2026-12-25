"""Mechanism C: N twisted biaxial plates, no intrinsic chirality. Indices from non-negative absorption between 300 and
700 nm through a Kramers-Kronig transform over that window, plus transparent-window (UV, Sellmeier) poles.
The film sits on glass, or on an indium tin oxide (ITO) layer on glass when COAT is set. Batched over parameter sets."""
import numpy as np
import berreman_solver as sv
from berreman_tilted import NM, OD, CD, SD, FLIP, D
EV = 1239.841984/NM
ODC = {k: v[:, 1:].mean(1) for k, v in OD.items()}
B1, B2, B3 = slice(150, 261), slice(180, 231), slice(300, 401)
CEIL = {k: abs(v[B2, 4:]).max() for k, v in FLIP.items()}


def kk_matrix(E):
    """Hat-function Hilbert transform: n-1 = (2/pi) P int x k(x)/(x^2-E^2) dx for k piecewise linear in energy.
    Closed form through F(u)= u ln|u| antiderivatives."""
    o = np.argsort(E); x = E[o]; m = len(x)
    ul = lambda u: np.where(u == 0, 0., u*np.log(np.where(u == 0, 1., abs(u))))
    h = np.diff(x)
    H = np.zeros((m, m))
    for y in (x, -x):                                                       # 2x/(x^2-E^2) = 1/(x-E)+1/(x+E)
        U = ul(x[:, None]-y[None])                                          # (node, energy)
        s = np.diff(U, axis=0)/h[:, None]                                   # int over a cell of ln|x-y| dx /h, plus 1
        # P int hat_j/(x-y) = -int hat_j' ln|x-y| (hat_j' = +-1/h); at the two end nodes the coincident boundary logarithm is set to zero
        L = s-1
        H[:, 1:] -= L.T
        H[:, :-1] += L.T
        ln = lambda j: np.log(np.where(x[j] == y, 1., abs(x[j]-y)))
        H[:, -1] += ln(-1); H[:, 0] -= ln(0)
    out = np.empty((m, m)); out[np.ix_(o, o)] = H/np.pi
    return out-out[380]                                                      # anchored at 680 nm, constant goes into n0


KK = kk_matrix(EV)


COAT = None                                                                 # or (complex index of the layer on the NM grid, thickness in nm)


def coating(wl):
    """Transfer matrix of the ITO layer and transmission of the film-free support, both for the wavelengths wl."""
    if COAT is None: return np.eye(4), sv.blank(0.)
    n = COAT[0][np.searchsorted(NM, wl)]; q = 2*np.pi*COAT[1]/np.asarray(wl)
    P = np.zeros(n.shape+(4, 4), complex); c, s = np.cos(q*n), 1j*np.sin(q*n)
    for i in range(4): P[..., i, i] = c
    P[..., 0, 3], P[..., 3, 0], P[..., 1, 2], P[..., 2, 1] = s/n, s*n, -s/n, -s*n
    return P, sv.helicity(sv.match(P, 0., False)[0])[0]


def slab_od(n, d):
    if COAT is not None: return stack_cd(n, n, NM, 1, np.zeros(1), np.full(1, d))[2]
    q = 2*np.pi*d/NM
    u = np.exp(1j*q*n)
    t = 4*n*u/((1+n)*(sv.NS+n)-(n-1)*(n-sv.NS)*u*u)
    return -np.log10(abs(t)**2*sv.NS*sv.outer(0.)[0]**2/sv.blank(0.))


def template(od, d, n0=2.15):
    """Starting extinction for the sheets: 60 damped steps towards the measured absorbance, with extinction kept positive.
    An approximate starting curve. Where the film is nearly transparent the steps do not converge (see template_error).
    The limits on a fitted stack apply to its own absorbance, never to this curve."""
    k = od*np.log(10)*NM/(4*np.pi*d)
    for _ in range(60):
        n = n0+KK@k+1j*k
        e = slab_od(n, d)-od
        k = np.maximum(k-.8*e*np.log(10)*NM/(4*np.pi*d), 1e-6)
        if abs(e).max() < 1e-7:
            break
    return k


def template_error(od, d, n0=2.15):
    """Largest absorbance error of the starting curve, and its wavelength."""
    k = template(od, d, n0); e = abs(slab_od(n0+KK@k+1j*k, d)-od)
    return dict(largest=float(e.max()), at_nm=float(NM[e.argmax()]))


def stack_cd(na, nb, wl, N, step, d):
    """Normal incidence. na, nb: (..., wl); step (deg), d: (...,1). Returns face-mean CD, half flip, OD, and front Jones matrix.
    The twisted product is R^N (R^-1 M)^N, and the back face follows from reciprocity (checked against explicit turning)."""
    na, nb = np.broadcast_arrays(na, nb)
    q = 2*np.pi*d/wl/N
    P = np.zeros(na.shape+(4, 4), complex)
    ca, sa, cb, sb = np.cos(q*na), 1j*np.sin(q*na), np.cos(q*nb), 1j*np.sin(q*nb)
    P[..., 0, 0] = P[..., 3, 3] = ca; P[..., 1, 1] = P[..., 2, 2] = cb      # (Ex,Ey,Hx,Hy)
    P[..., 0, 3], P[..., 3, 0], P[..., 1, 2], P[..., 2, 1] = sa/na, sa*na, -sb/nb, -sb*nb
    def rot(a):
        a = np.broadcast_to(np.radians(a), na.shape)
        R = np.zeros(na.shape+(4, 4)); c, s = np.cos(a), np.sin(a)
        for i in (0, 2):
            R[..., i, i] = R[..., i+1, i+1] = c; R[..., i, i+1] = -s; R[..., i+1, i] = s
        return R
    A, W, n = rot(-np.asarray(step, float))@P, None, N
    while n:
        if n & 1: W = A if W is None else A@W
        A = A@A; n >>= 1
    support, clear = coating(wl)
    t = sv.match(support@rot(N*np.asarray(step, float))@W, 0., False)[0]
    tb = np.swapaxes(t, -1, -2)*np.array([[1, -1], [-1, 1]])
    (T, V), (Tb, Vb) = sv.helicity(t), sv.helicity(tb)
    f, b = sv.mdeg(V/T), sv.mdeg(Vb/Tb)
    return (f+b)/2, (b-f)/2, -np.log10((T+Tb)/2/clear), t
