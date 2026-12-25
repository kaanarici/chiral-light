"""Reciprocal local 6x6 -> oblique 4x4 Maxwell propagator and flux scattering.
Last axes are matrices. q = tangential wavevector / vacuum wavenumber.
S ports are fixed transverse axes (not travelling right-handed on return).
"""
import numpy as np
from scipy.linalg import expm

J = np.array([[0., -1.], [1., 0.]])
I = np.eye(2)
O = np.zeros((2, 2))
W = np.block([[O, -J], [J, O]])
R = np.diag([1., 1., -1., -1.])
Z = np.diag([1., -1.])
T = [0, 1, 3, 4]
L = [2, 5]


def tr(x):
    return np.swapaxes(x, -1, -2)


def blocks(a, b, c, d):
    a,b,c,d = np.broadcast_arrays(a,b,c,d)
    return np.concatenate((np.concatenate((a,b),-1), np.concatenate((c,d),-1)), -2)


def diagonal(x,y,z):
    return np.stack(np.broadcast_arrays(x,y,z), -1)[...,None]*np.eye(3)


def rotation(phi):
    c, s = np.cos(phi), np.sin(phi)
    o = np.zeros_like(c)
    return np.stack([c,-s,o,s,c,o,o,o,o+1],-1).reshape(c.shape+(3,3))


def rotated(a, phi):
    u = rotation(phi)
    return u @ a @ tr(u)


def material(eps, K=None, mu=np.eye(3)):
    if K is None:
        K = np.zeros((3,3))
    return blocks(eps, 1j*K, -1j*tr(K), mu)


def lift(q):
    j = (np.asarray(q) @ J.T)[...,None]
    zero = j*0
    return np.concatenate([np.concatenate([zero,-j],-1),
                           np.concatenate([j,zero],-1)],-2)


def generator(c, q):
    """dF/dz = i k0 generator F, F = (Ex,Ey,Hx,Hy)."""
    l = lift(q)
    tz = c[...,T,:][...,L]
    zz = c[...,L,:][...,L]
    zt = c[...,L,:][...,T]
    tt = c[...,T,:][...,T]
    return W @ (tt - (tz+l) @ np.linalg.solve(zz,zt+tr(l)))


def slab(c, q, phase):
    return expm(1j*np.asarray(phase)[...,None,None]*generator(c,q))


def port(q, n=1.):
    """Lossless half space, unit power per channel, p,s transported to x,y."""
    q = np.asarray(q)[...,None]
    n = np.asarray(n)[...,None,None]
    g = np.sqrt(n*n-tr(q)@q)
    # Y = g I + q q^T/g, E = Y^(-1/2), H = +/- J Y^(1/2)
    e = (I - q @ tr(q)/(n*(n+g)))/np.sqrt(g)
    h = J @ ((I + q @ tr(q)/(g*(n+g)))*np.sqrt(g))
    return blocks(e,e,h,-h)


def split(s):
    return s[...,:2,:2],s[...,:2,2:],s[...,2:,:2],s[...,2:,2:]


def scatter(p, q, left=1., right=1.):
    """P transfers left fields to right. S rows [out L, out R]."""
    a,b,c,d = split(np.linalg.solve(port(q,right), p @ port(q,left)))
    u = np.linalg.inv(d)
    return blocks(-u@c,u,a-b@u@c,b@u)


def transfer(s, q, left=1., right=1.):
    r,tb,tf,rb = split(s)
    u = np.linalg.inv(tb)
    return port(q,right) @ blocks(tf-rb@u@r,rb@u,-u@r,u) @ np.linalg.inv(port(q,left))


def star(first, second):
    a,b,c,d = split(first)
    e,f,g,h = split(second)
    u = np.linalg.inv(I-d@e)
    return blocks(a+b@e@u@c, b@(I+e@u@d)@f, g@u@c, h+g@u@d@f)


def layer_s(c, q, phase):
    """Short transfers, then Redheffer doubling with internal air bases."""
    m = 1j*np.asarray(phase)[...,None,None]*generator(c,q)
    power = max(0, int(np.ceil(np.log2(max(1.,np.max(np.linalg.norm(m,axis=(-2,-1)))/2)))))
    s = scatter(expm(m/(2**power)), q)
    for _ in range(power):
        s = star(s,s)
    return s


