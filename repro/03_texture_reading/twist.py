"""Coherent twist between stacked tilted grains: random ensembles of Jones stacks without interfaces, averaged over front and back.
In-plane LD comes from the 1.0 M absorbance and LB from its Kramers-Kronig transform (300-700 nm only).
rho = out-of-plane to in-plane absorption. dn = off-resonant birefringence, 0.18 to 0.30 in (PEA)2PbI4."""
from tables import *

def index(k):
    E = 1239.84/nm
    e = np.linspace(E.min(), E.max(), 1601)
    k = np.interp(e, E[::-1], k[::-1])
    n = np.zeros_like(e)
    for i in range(len(e)):
        j = np.arange((i+1) % 2, len(e), 2)
        n[i] = 4/np.pi*(e[1]-e[0])*np.sum(e[j]*k[j]/(e[j]**2-e[i]**2))
    return np.interp(E, e, n)

def plates(rho, dn, d=250.):
    a = A['H']-A['H'][350:].mean()
    k = np.log(10)*a*nm/(4*np.pi*d)
    n = index(k)
    return (1-rho)*2*np.pi*d*k/nm, 2*np.pi*d*(dn+(1-rho)*(n-n[380]))/nm

def stack(rng, ld, lb, N, twist, u=.497, films=1500):
    s2 = 1-np.clip(rng.beta(2, 2*(1-u)/u, (films, N)), 0, 1)
    ph = np.radians(twist)*np.arange(N)[None]+rng.normal(0, np.radians(10), (films, N))
    R, L = np.array([1, -1j])/2**.5, np.array([1, 1j])/2**.5
    out = []
    for i in (I500, I516):
        P = []
        for back in (0, 1):
            J = np.broadcast_to(np.eye(2, dtype=complex), (films, 2, 2)).copy()
            for j in range(N):
                m = N-1-j if back else j
                p = -ph[:, m] if back else ph[:, m]
                q = (1j*lb[i]-ld[i])*s2[:, m]/N/2
                c, s = np.cos(2*p), np.sin(2*p)
                M = np.stack([np.stack([c, s], -1), np.stack([s, -c], -1)], -2)
                J = (np.cosh(q)[:, None, None]*np.eye(2)+np.sinh(q)[:, None, None]*M)@J
            P.append([(abs(J@v)**2).sum(-1).mean() for v in (R, L)])
        P = np.array(P)
        out.append(32980*np.log10(P[:, 0]/P[:, 1]).mean())
    return out

def scan(dns, seed=3, films=1500):
    rng = np.random.default_rng(seed)
    r = []
    for rho in (.1, .3, .6):
        for dn in dns:
            ld, lb = plates(rho, dn)
            for N in (2, 4, 8):
                for twist in (5, 15, 30, 45, 60, 75):
                    r.append((rho, dn, N, twist, *stack(rng, ld, lb, N, twist, films=films)))
    r = np.array(r)
    r[r[:, 4] < 0, 4:] *= -1            # either twist hand is allowed: signs refer to the hand that is positive at 500 nm
    return r

def summary():
    r = scan((.18, .3, .6))
    big = r[:, 4] > 100
    ratio = r[big, 5]/r[big, 4]
    out = dict(stacks=len(r), reach_573=int((r[:, 4] >= 573).sum()), negative_516=int((r[:, 5] < 0).sum()),
               largest=r[:, 4].max(), ratio_min=ratio.min(), ratio_median=float(np.median(ratio)), reversed={})
    for dn in (-.05, -.1, -.15, -.2, -.25, -.3, -.35, -.4, -.6):
        r = scan((dn,))
        out['reversed'][f'{dn:.2f}'] = dict(
            stacks=len(r), both_lobes=int(((r[:, 4] >= 573) & (r[:, 5] < 0)).sum()),
            within_2sd=int(((abs(r[:, 4]-573) <= 120) & (abs(r[:, 5]+254) <= 86)).sum()))
    return out
