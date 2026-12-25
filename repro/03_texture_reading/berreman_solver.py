"""Planar Maxwell solver for tilted crystals.

exp(-i w t); z in 1/k0; incidence plane x-z. D = eps E + i K H, B = mu H - i K E, full 3x3 tensors.
Route A (bulk): impedance-scaled tangential system from the 3x3 blocks, scaled Taylor propagator, field matching.
Route B (check): 3x3 wave operator [(kx + iK) mu^-1 (kx + iK) + eps] E = 0, quartic in kz, null vectors, mode matching.
Back incidence is a physically turned sample (half turn about y) lit through the glass."""
import numpy as np
NS = 1.52
HALF_TURN = np.array([-1., 1., -1.])


def turn(T):
    return T*HALF_TURN[:, None]*HALF_TURN


def tangential(eps, mu, K, kx):
    """d/dz (Ex,Ey,Hx,Hy) = i G (Ex,Ey,Hx,Hy). Normal fields removed with explicit 2x2 inverse."""
    e, m, g = (np.asarray(a, complex) for a in (eps, mu, K))
    e, m, g = np.broadcast_arrays(e, m, g)
    n = e.shape[:-2]
    # unknown (Ez,Hz):  eps_zz Ez + iK_zz Hz = -(eps_zt Et + iK_zt Ht) - kx Hy ;  -iK_zz Ez + mu_zz Hz = iK_zt Et - mu_zt Ht + kx Ey
    a = np.concatenate([-e[..., 2, :2], -1j*g[..., 2, :2]], -1)
    b = np.concatenate([1j*g[..., 2, :2], -m[..., 2, :2]], -1)
    a[..., 3] -= kx
    b[..., 1] += kx
    ezz, mzz, kzz = (x[..., 2, 2][..., None] for x in (e, m, g))
    D = ezz*mzz-kzz**2
    Ez, Hz = (mzz*a-1j*kzz*b)/D, (1j*kzz*a+ezz*b)/D
    Dt = np.concatenate([e[..., :2, :2], 1j*g[..., :2, :2]], -1)+e[..., :2, 2, None]*Ez[..., None, :]+1j*g[..., :2, 2, None]*Hz[..., None, :]
    Bt = np.concatenate([-1j*g[..., :2, :2], m[..., :2, :2]], -1)-1j*g[..., :2, 2, None]*Ez[..., None, :]+m[..., :2, 2, None]*Hz[..., None, :]
    G = np.empty(n+(4, 4), complex)
    G[..., 0, :] = Bt[..., 1, :]+kx*Ez          # dEx/dz = i(By + kx Ez)
    G[..., 1, :] = -Bt[..., 0, :]               # dEy/dz = -i Bx
    G[..., 2, :] = -Dt[..., 1, :]+kx*Hz         # dHx/dz = i(-Dy + kx Hz)
    G[..., 3, :] = Dt[..., 0, :]
    return G


def propagate(G, q):
    A = 1j*G*np.asarray(q)[..., None, None]
    s = max(0, int(np.ceil(np.log2(max(np.abs(A).sum(-1).max(), 1e-9)/.5))))
    A = A/2.**s
    A2 = A@A
    I = np.eye(4)
    # Paterson-Stockmeyer Taylor, order 13
    f = np.cumprod(np.r_[1., np.arange(1, 14)])
    P = (I/f[12]+A/f[13])
    for j in (10, 8, 6, 4, 2, 0):
        P = (I/f[j]+A/f[j+1])+A2@P
    for _ in range(s):
        P = P@P
    return P


def plane(n, kx, s):
    """p,s waves of unit flux in an isotropic medium, travelling towards s*z."""
    c = np.sqrt(1-(kx/n)**2)
    w = np.zeros((4, 2))
    w[0, 0], w[3, 0], w[1, 1], w[2, 1] = c, s*n, 1, -s*n*c
    return w/np.sqrt(n*c)


def outer(kx):
    """One pass through the outer air-glass surface, power-normalised p and s."""
    a, g = np.sqrt(1-kx*kx), np.sqrt(1-(kx/NS)**2)
    r = 2*np.sqrt(NS*a*g)
    return np.array([r/(NS*a+g), r/(a+NS*g)])


def blank(kx):
    return (outer(kx)**4).mean()


def match(P, kx, back):
    a, b = (NS, 1.) if back else (1., NS)
    Q = np.concatenate([-(P@plane(a, kx, -1)), np.broadcast_to(plane(b, kx, 1), P.shape[:-2]+(4, 2))], -1)
    x = np.linalg.solve(Q, P@plane(a, kx, 1))
    o = outer(kx)
    return (x[..., 2:, :]*o if back else x[..., 2:, :]*o[:, None]), x[..., :2, :]


def stack(layers, kx, back=False, turned=True):
    """layers front to back: (eps, mu, K, q). turned=False is the planted unflipped-back fault."""
    P = np.eye(4)
    for e, m, g, q in (layers[::-1] if back and turned else layers):
        if back and turned:
            e, m, g = turn(e), turn(m), turn(g)
        P = propagate(tangential(e, m, g, kx), q)@P
    return match(P, kx, back)


def helicity(t):
    """(T0, contrast): mean power and (T+ - T-)/2 for inputs p +- i s."""
    p, s = t[..., 0], t[..., 1]
    return ((abs(p)**2).sum(-1)+(abs(s)**2).sum(-1))/2, -(p.conj()*s).sum(-1).imag


def mdeg(m):
    return 32980*np.log10((1-m)/(1+m))


PAULI = np.array([[[1, 0], [0, 1]], [[1, 0], [0, -1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]]])


def mueller(t):
    """M_ab = Tr(s_a t s_b t^dagger)/2."""
    st = PAULI[:, None]@(t[..., None, None, :, :]@PAULI)                    # (...,a,b,2,2) = s_a t s_b
    return .5*np.einsum('...abij,...ij->...ab', st, t.conj()).real


def modes3(eps, mu, K, kx, q, back=False):
    """Route B, one homogeneous slab, unbatched. Uses only the 3x3 wave operator."""
    if back:
        eps, mu, K = turn(eps), turn(mu), turn(K)
    im = np.linalg.inv(mu)
    def X(kz):
        return np.array([[0, -kz, 0], [kz, 0, -kx], [0, kx, 0]], complex)+1j*K
    def W(kz):
        return X(kz)@im@X(kz)+eps
    r = 3.*np.exp(2j*np.pi*np.arange(5)/5)
    c = np.linalg.solve(np.vander(r, 5), [np.linalg.det(W(z)) for z in r])
    kz = np.roots(c)
    F = []
    for z in kz:
        for _ in range(3):                      # Newton polish of the quartic root
            h = 1e-5
            z = z-np.linalg.det(W(z))/((np.linalg.det(W(z+h))-np.linalg.det(W(z-h)))/(2*h))
        E = np.linalg.svd(W(z))[2][-1].conj()
        H = im@X(z)@E
        F.append((z, np.r_[E[:2], H[:2]]))
    V = np.array([f[1] for f in F]).T
    P = V@np.diag(np.exp(1j*q*np.array([f[0] for f in F])))@np.linalg.inv(V)
    return match(P, kx, back)


def uniaxial(perp, par, axis):
    perp, par = np.asarray(perp)[..., None, None], np.asarray(par)[..., None, None]
    return perp*np.eye(3)+(par-perp)*axis[..., :, None]*axis[..., None, :]
