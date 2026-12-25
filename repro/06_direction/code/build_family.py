"""Structures of the other chiral layered halides, from the CIF files named in ../SOURCES.md placed under inputs/. Layers normal to z, proper rotations only."""
import json, numpy as np, gemmi
from pathlib import Path
H = Path.cwd(); R = H/"inputs"; N3 = R
ORDER = ["Pb", "Sn", "I", "Br", "Cl", "C", "N", "H"]; METAL = ("Pb", "Sn")
def read(p, block=None):
    doc = gemmi.cif.read_file(str(p)); b = doc[block] if block else doc[0]; s = gemmi.make_small_structure_from_block(b); t = s.get_all_unit_cell_sites(); assert all(a.occ == 1 for a in t)
    O = np.array(s.cell.orth.mat.tolist()); return O.T, [a.element.name for a in t], np.array([[a.fract.x, a.fract.y, a.fract.z] for a in t]), s.spacegroup.hm     # rows of O.T are a, b, c
def orient(A, F, stack, b=None):
    """rotate so the two in-plane axes span xy. Orthorhombic: shorter in-plane axis on x. Monoclinic: unique axis b on y. Handedness of the frame is asserted."""
    P = [i for i in range(3) if i != stack]
    if b is None: u, v = sorted(P, key=lambda i: np.linalg.norm(A[i]))
    else: v = b; u = [i for i in P if i != b][0]
    C = np.array([A[u], A[v], A[stack]]); G = np.array([F[:, u], F[:, v], F[:, stack]]).T
    if np.linalg.det(C) < 0: C[0] *= -1; G[:, 0] *= -1                     # same lattice, right-handed cell
    ex = C[0]/np.linalg.norm(C[0]); ez = np.cross(C[0], C[1]); ez /= np.linalg.norm(ez); T = np.array([ex, np.cross(ez, ex), ez]); assert np.linalg.det(T) > .999999
    C = C@T.T; C[abs(C) < 1e-9] = 0; assert abs(C[0, 1])+abs(C[0, 2])+abs(C[1, 0])+abs(C[1, 2]) < 1e-6 and C[2, 2] > 0 and abs(C[2, 1]) < 1e-6
    return C, G % 1
def dist(A, f, g):
    v = f[:, None]-g[None]; return np.linalg.norm((v-np.rint(v))@A, axis=2)
def hands(A, el, F):
    """+1 = S, -1 = R: N, larger carbon branch, methyl, seen with the hydrogen behind"""
    el = np.array(el); d = dist(A, F, F); c = np.where(el == "C")[0]; out = []; w = lambda i, j: (lambda v: (v-np.rint(v))@A)(F[i]-F[j]); nc = lambda j: sum(1 for k in c if k != j and d[j, k] < 1.65)
    for i in np.where(el == "N")[0]:
        for j in c:
            if d[i, j] > 1.65: continue
            nb = [k for k in c if k != j and d[j, k] < 1.65]; h = [k for k in np.where(el == "H")[0] if d[j, k] < 1.2]
            if len(nb) != 2 or len(h) != 1: continue                       # aryl nitrogen, not the stereocentre
            big, me = sorted(nb, key=nc, reverse=True); assert nc(me) == 1 and nc(big) >= 2; out.append(int(np.sign(np.dot(w(i, j), np.cross(w(big, j), w(me, j))))))
    return out
def screw(A, el, F, axes):
    """largest distance between the crystal turned by its two-fold screw axes and itself, best origin"""
    el = np.array(el); m = np.isin(el, METAL); res = []
    for r in axes:
        r = np.array(r); best = 9
        for t in (F[m][None]-(F[m]*r)[:, None]).reshape(-1, 3):
            d = dist(A, F*r+t, F); d[el[:, None] != el[None]] = 99; best = min(best, d.min(1).max())
        res.append(best)
    return res
def neutron(A, el, F):
    X = F@A; el = np.array(el); hv = np.where(np.isin(el, ["C", "N"]))[0]; old = []
    for i in np.where(el == "H")[0]:
        v = F[i]-F[hv]; v = (v-np.rint(v))@A; r = np.linalg.norm(v, axis=1); j = r.argmin(); assert r[j] < 1.15 and np.sort(r)[1] > 1.5; old.append(r[j]); X[i] += v[j]*((1.09 if el[hv[j]] == "C" else 1.03)/r[j]-1)
    return X@np.linalg.inv(A), min(old), max(old)
D2 = [(-1, -1, 1), (1, -1, -1), (-1, 1, -1)]
def save(name, A, el, F, sym, note=""):
    i = sorted(range(len(el)), key=lambda j: ORDER.index(el[j])); X = F@A; d = dist(A, F, F)+9*np.eye(len(el)); res = screw(A, el, F, D2 if sym == "d2" else D2[2:]); assert max(res) < 2e-3, res
    m = np.isin(el, METAL); z = np.sort(F[m, 2]*A[2, 2]); json.dump(dict(name=name, sym=sym, cell=A.tolist(), el=[el[j] for j in i], xyz=X[i].tolist()), open(H/f"structs/{name}.json", "w"))
    print(f"{name:11s} {len(el)} atoms {sym:4s} cell {np.round(A[0,0],4)} {np.round(A[1,1],4)} stack {np.round(A[2],4)} volume {np.linalg.det(A):.1f} hands {hands(A, el, F)} screw {np.round(res, 5)} min distance {d.min():.3f} metal heights {z.round(2)} {note}")
CR = dict(clbr=(R/"1879.cif", None, 2, None), dai=(R/"1883.cif", None, 2, None), mha=(R/"1880.cif", None, 2, None), snr=(R/"23899972.cif", None, 1, None), nea=(R/"1583.cif", None, 2, 1), br3=(N3/"S_3BrMBA2PbI4.cif", "liush4_2_0m", 2, 1))
if __name__ == "__main__":
    (H/"structs").mkdir(exist_ok=True)
    for k, (p, blk, st, b) in CR.items():
        A, el, F, sg = read(p, blk); C, G = orient(A, F, st, b); sym = "d2" if b is None else "mono"; save(k, C, el, G, sym, sg)
        y, lo, hi = neutron(C, el, G); save(k+"_hn", C, el, y, sym, "H bonds were %.3f to %.3f" % (lo, hi))   # hydrogens at neutron bond lengths
