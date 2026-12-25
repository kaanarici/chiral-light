"""Structures for this study, in the crystal frame (layers normal to z, proper rotations only). Each keeps three two-fold screw
axes to 0.002 angstrom, checked before saving, so its stored symmetry is d2."""
import json, sys, itertools, numpy as np, gemmi
from pathlib import Path
from scipy.optimize import linear_sum_assignment
H = Path(__file__).resolve().parent.parent; R = H/"inputs"; ORDER = ["Pb", "I", "Cs", "C", "N", "H"]
def frame(L, F):                      # longest axis to z by a cyclic (proper) permutation, shorter in-plane axis to x by a rotation about z
    n = int(np.argmax(L)); o = [(n+1) % 3, (n+2) % 3, n]; L, F = L[o], F[:, o]
    if L[0] > L[1]: L, F = L[[1, 0, 2]], np.stack([F[:, 1], -F[:, 0], F[:, 2]], 1)
    return L, F % 1 * L
def cif(p):
    s = gemmi.make_small_structure_from_block(gemmi.cif.read_file(str(p))[0]); t = s.get_all_unit_cell_sites(); assert all(a.occ == 1 for a in t)
    c = s.cell; assert max(abs(c.alpha-90), abs(c.beta-90), abs(c.gamma-90)) < 1e-6
    return np.array([c.a, c.b, c.c]), [a.element.name for a in t], np.array([[a.fract.x, a.fract.y, a.fract.z] for a in t])
def aims(p):
    A, X, el = [], [], []
    for l in open(p):
        q = l.split()
        if q and q[0] == "lattice_vector": A.append([float(v) for v in q[1:4]])
        if q and q[0] in ("atom", "atom_frac"): X.append([float(v) for v in q[1:4]]); el.append(q[4]); fr = q[0] == "atom_frac"
    A, X = np.array(A), np.array(X); return ortho(A, X if fr else X@np.linalg.inv(A), el)
def vasp(p):
    l = open(p).read().split("\n"); A = np.array([x.split()[:3] for x in l[2:5]], float)*float(l[1]); el = [e for e, n in zip(l[5].split(), l[6].split()) for _ in range(int(n))]; assert l[7].strip()[0] in "cC"
    X = np.array([v.split()[:3] for v in l[8:8+len(el)]], float); return ortho(A, X@np.linalg.inv(A), el)
def ortho(A, F, el):
    G = A@A.T; n = np.sqrt(np.diag(G)); c = abs(G/np.outer(n, n)-np.eye(3)).max(); assert c < 1e-3 and np.linalg.det(A) > 0, G; print('   largest cell-angle error %.4f deg, set to 90' % np.degrees(c))
    return np.sqrt(np.diag(G)), el, F
def hands(L, el, x):                  # sign of the stereocentre: C bonded to N, a methyl C, a ring C and one H
    el = np.array(el); w = lambda v: v-L*np.rint(v/L); out = []
    for i in np.where(el == "N")[0]:
        c = [j for j in np.where(el == "C")[0] if np.linalg.norm(w(x[j]-x[i])) < 1.65]; assert len(c) == 1; c = c[0]
        nb = [j for j in np.where(el == "C")[0] if j != c and np.linalg.norm(w(x[j]-x[c])) < 1.65]; assert len(nb) == 2
        nc = lambda j: sum(np.linalg.norm(w(x[k]-x[j])) < 1.65 for k in np.where(el == "C")[0])-1
        ring, me = sorted(nb, key=nc, reverse=True); assert nc(ring) == 3 and nc(me) == 1
        a, b, d = (w(x[j]-x[c]) for j in (i, ring, me)); out.append(int(np.sign(np.dot(a, np.cross(b, d)))))
    return out
def d2(L, el, x):                     # residual of the three screw axes about the best origin; the k-quadrant shortcut needs them
    el = np.array(el); w = lambda v: v-L*np.rint(v/L); pb = x[el == "Pb"]; res = []
    for r in ((-1, -1, 1), (1, -1, -1), (-1, 1, -1)):
        best = 9
        for t in (pb[None]-pb[:, None]*np.array(r)).reshape(-1, 3):
            y = x*r+t; e = max(np.linalg.norm(w(y[el == s][:, None]-x[el == s][None]), axis=2).min(1).max() for s in set(el)); best = min(best, e)
        res.append(best)
    return res
def symmetrise(L, el, x):             # average over the three screw axes, for a published structure that keeps them only to about 0.01 A
    el = np.array(el); w = lambda v: v-L*np.rint(v/L); pb = x[el == "Pb"]; acc = x.copy()
    for r in ((-1, -1, 1), (1, -1, -1), (-1, 1, -1)):
        best = (9, None)
        for t in (pb[None]-pb[:, None]*np.array(r)).reshape(-1, 3):
            y = x*r+t; d = np.linalg.norm(w(x[:, None]-y[None]), axis=2); d[el[:, None] != el[None]] = 99; j = d.argmin(1); e = d.min(1).max()
            if e < best[0] and len(set(j)) == len(x): best = (e, w(y[j]-x))
        assert best[0] < .02; acc += best[1]/4
    return acc
def neutron(L, el, x):
    x = x.copy(); el = np.array(el); hv = np.where(np.isin(el, ["C", "N"]))[0]; old = []
    for i in np.where(el == "H")[0]:
        v = x[i]-x[hv]; v -= L*np.rint(v/L); r = np.linalg.norm(v, axis=1); j = r.argmin(); assert r[j] < 1.15 and np.sort(r)[1] > 1.5; old.append(r[j]); x[i] = x[hv[j]]+v[j]*((1.09 if el[hv[j]] == "C" else 1.03)/r[j])
    return x, min(old), max(old)
def save(name, L, el, x):
    assert max(d2(L, el, x)) < 2e-3, d2(L, el, x); i = sorted(range(len(el)), key=lambda j: ORDER.index(el[j])); json.dump(dict(name=name, sym="d2", cell=np.diag(L).tolist(), el=[el[j] for j in i], xyz=np.asarray(x)[i].tolist()), open(H/f"structs/{name}.json", "w"))
    q = np.linalg.norm((v := x[:, None]-x[None])-L*np.rint(v/L), axis=2)+9*np.eye(len(x)); print(f"{name:10s} {len(el)} atoms cell {L.round(4)} volume {L.prod():.1f} hands {set(hands(L, el, x))} screw residuals {np.round(d2(L, el, x), 4)} min distance {q.min():.3f}")
if __name__ == "__main__":
    D = R; X = {"t298": cif(R/"1585.cif"), "t200": cif(D/"1586/files/S-MBA2PbI4_200K.cif"), "t100": cif(D/"1587/files/S-MBA2PbI4_100K.cif"), "jana": aims(D/"1635/files/geometry.in"), "scan": vasp(R/"S-MBA2PbI4_SCAN.vasp")}
    for k, (L, el, F) in X.items():
        L, x = frame(L, F)
        if k == 'jana':
            for _ in range(6): x0, x = x, symmetrise(L, el, x)
            print('   symmetrised, last change %.1e A' % abs(x-x0).max())
        save(k, L, el, x)
        if k in ("t200", "t100"): y, a, b = neutron(L, el, x); print("   hydrogen bonds were %.3f to %.3f" % (a, b)); save(k+"_hn", L, el, y)
