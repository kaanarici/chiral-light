"""4x4 plane-wave solver for stacks of flat biaxial layers (z principal), for normal or oblique incidence
with propagating, non-grazing waves outside the stack.
Tangential fields F=(Ex,Ey,Hx,Hy), plane of incidence x-z, kx = xi*k0, time factor exp(-iwt).
E' = i k0 A H,  H' = i k0 B E  ->  layer matrix from two 2x2 matrix functions of M=AB and N=BA."""

from pathlib import Path

import numpy as np

D2R = np.pi / 180

SRC = np.load(Path(__file__).resolve().parents[1] / "05_restack/inputs/mo_source.npz", allow_pickle=False)
_T = SRC["fig1B"]


def eps_xy(w):
    w = np.asarray(w, float)
    return tuple(
        np.interp(w, _T[:, 0], _T[:, k]) + 1j * np.interp(w, _T[:, 0], _T[:, k + 1]) for k in (1, 3)
    )


def mat(a, b, c, d):
    a, b, c, d = np.broadcast_arrays(a, b, c, d)
    return np.stack([np.stack([a, b], -1), np.stack([c, d], -1)], -2).astype(complex)


def fun2(M, f):
    t = (M[..., 0, 0] + M[..., 1, 1]) / 2
    s = np.sqrt(((M[..., 0, 0] - M[..., 1, 1]) / 2) ** 2 + M[..., 0, 1] * M[..., 1, 0] + 0j)
    a, b = f(t + s), f(t - s)
    same = abs(s) < 1e-9 * (1 + abs(t))
    r = np.where(same, 0, (a - b) / np.where(same, 1, 2 * s))
    I = np.eye(2)
    return ((a + b) / 2)[..., None, None] * I + r[..., None, None] * (M - t[..., None, None] * I)


def layer(ex, ey, ez, phi, d, k0, xi):
    """principal axis x at azimuth phi (rad) from the plane of incidence; returns blocks propagating by d."""
    c, s = np.cos(phi), np.sin(phi)
    exx = ex * c * c + ey * s * s
    eyy = ex * s * s + ey * c * c
    exy = (ex - ey) * c * s
    A = mat(0, 1 - xi**2 / ez, -1, 0)
    B = mat(-exy, -(eyy - xi**2), exx, exy)
    kd = np.asarray(k0 * d)
    C = lambda q: np.cos(kd * np.sqrt(q + 0j))

    def S(q):
        r = np.sqrt(q + 0j)
        return np.where(abs(r) < 1e-12, kd, np.sin(kd * r) / np.where(abs(r) < 1e-12, 1, r))

    M, N = A @ B, B @ A
    return fun2(M, C), 1j * fun2(M, S) @ A, 1j * B @ fun2(M, S), fun2(N, C)


def adm(n, xi):
    q = np.sqrt(n * n - xi**2 + 0j)
    return mat(0, -q, n * n / q, 0), q


def stack(layers, w, xi=0.0, ni=1.0, no=1.45, refl=False):
    """layers: list of (ex,ey,ez,phi,d) in the order the light meets them.
    Returns Jones matrix (rows p,s ; cols p,s), power-normalised; with refl also r."""
    k0 = 2 * np.pi / np.asarray(w, float)
    xi = np.asarray(xi, float)
    Y0, q0 = adm(ni, xi)
    Ys, qs = adm(no, xi)
    shp = (
        np.broadcast_shapes(
            k0.shape, xi.shape, *[np.broadcast_shapes(*[np.shape(v) for v in l]) for l in layers]
        )
        if layers
        else np.broadcast_shapes(k0.shape, xi.shape)
    )
    a = np.broadcast_to(np.eye(2) + 0j, shp + (2, 2))
    b = np.broadcast_to(Ys, shp + (2, 2))
    for ex, ey, ez, phi, d in layers[::-1]:
        P, Q, Rr, Ss = layer(ex, ey, ez, phi, -np.asarray(d, float), k0, xi)
        a, b = P @ a + Q @ b, Rr @ a + Ss @ b
    iY = np.linalg.inv(np.broadcast_to(Y0, shp + (2, 2)))
    T = 2 * np.linalg.inv(a + iY @ b)
    # amplitude scaling: p Ex=cos*amp, s Ey=amp ; power p: (n^2/q)|Ex|^2, s: q|Ey|^2
    si = np.stack(np.broadcast_arrays(np.sqrt(q0) / ni, 1 / np.sqrt(q0)), -1)
    so = np.stack(np.broadcast_arrays(no / np.sqrt(qs), np.sqrt(qs)), -1)
    J = so[..., :, None] * T * si[..., None, :]
    if not refl:
        return J
    Er = (a - iY @ b) / 2 @ T
    so0 = np.stack(np.broadcast_arrays(ni / np.sqrt(q0), np.sqrt(q0)), -1)
    return J, so0[..., :, None] * Er * si[..., None, :]


SG = np.array([[[1, 0], [0, 1]], [[1, 0], [0, -1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]]])


def mueller(J):
    """M_ij = 1/2 tr(s_i J s_j J^+). Stokes: I, Q(x-y), U, V=+1 for (1,i)/sqrt2."""
    return 0.5 * np.einsum("iab,...bc,jcd,...ad->...ij", SG, J, SG, J.conj()).real


def rotS(phi):
    c, s = np.cos(2 * phi), np.sin(2 * phi)
    o = np.ones_like(c)
    z = 0 * c
    return np.stack(
        [
            np.stack([o, z, z, z], -1),
            np.stack([z, c, s, z], -1),
            np.stack([z, -s, c, z], -1),
            np.stack([z, z, z, o], -1),
        ],
        -2,
    )


def bilayer_row(
    w,
    theta,
    d1=70.0,
    d2=230.0,
    gap=0.0,
    az1=0.0,
    xi=0.0,
    azi=0.0,
    ez=4.41,
    no=1.45,
    ngap=1.0,
    scale=(1, 1),
    full=False,
    eps=None,
):
    """Lab-frame Mueller matrix (or first row). First-lit film d1 with metallic axis at lab azimuth az1 (deg);
    second film at az1+theta. Light arrives along azimuth azi (deg) with sin(angle)=xi."""
    ex, ey = eps_xy(w) if eps is None else eps
    p1 = (np.asarray(az1) - azi) * D2R
    p2 = p1 + np.asarray(theta) * D2R
    L = [(ex * scale[0], ey * scale[0], ez, p1, d1)]
    if gap is not None and np.any(np.asarray(gap) != 0):
        L.append((ngap**2 + 0j, ngap**2 + 0j, ngap**2 + 0j, 0.0, gap))
    L.append((ex * scale[1], ey * scale[1], ez, p2, d2))
    M = mueller(stack(L, w, xi, 1.0, no))
    R = rotS(np.asarray(azi, float) * D2R)
    M = np.swapaxes(R, -1, -2) @ M @ R
    return M if full else M[..., 0, :]
