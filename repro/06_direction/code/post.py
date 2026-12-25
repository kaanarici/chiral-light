"""CD of a finished job.  python post.py TAG [k=v ...]
The k points, the nodes and the fit range follow the symmetry stored with the structure (d2 or mono). Monoclinic crystals need
the fourth-order fit of the nonlocal potential, which is their default: with the third order a mirror-image crystal was off by 1.4%."""
import json, os, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from cd import Ham, Model, spectrum, read_qe, log, BOHR, HA
from record import run_inputs, saved, write
W = Path(os.environ.get("W", str(Path.cwd()))); run = W / "runs" / sys.argv[1]; j = json.load(open(run / "job.json"))
o = {**j["opts"], **dict(a.split("=", 1) for a in sys.argv[2:])}
d = json.load(open(W / f"structs/{j['name']}.json")); sym = d["sym"]; mono = sym == "mono"; n = j["nocc"]; lab = o.get("label", "main")
cell, r = read_qe(run / "scf.save"); k0, m0, u0, e0 = r[int(o.get("first", 0))]
if "shift" in o: sys.exit("origin shift is a separate structure")
kmax = float(o.get("kmax", .21)) * BOHR; kz = 2 * np.pi * np.linalg.inv(cell).T[2, 2]; NV, NC = int(o.get("nv", 32)), int(o.get("nc", 20)); mod = run / f"model_{o.get('model', 'main')}.npz"
kz0, dk = json.loads(o.get("kzs", "[0.25]")), float(o.get("dkz", .15)); deg = int(o.get("deg", 4 if mono else 3)); tol, maxit = float(o.get("tol", 3e-3)), int(o.get("maxit", 8))
xy = json.loads(o.get("nodes", "[[0,0],[1,0],[-1,0],[0,1],[1,1],[-1,1],[0.5,0.5],[-0.5,0.5]]" if mono else "[[0,0],[1,0],[0,1],[1,1],[0.5,0.5]]"))
made = dict(inputs=run_inputs(W, run, j), first=int(o.get("first", 0)), kmax=kmax, nodes=xy, kzs=kz0, dkz=dk, nv=NV, nc=NC, tol=tol, maxit=maxit, deg=deg, sym=sym)
if saved([mod], mod.with_suffix(".json"), made, f"Model {mod.name}"):
    R = Model.load(mod)
else:
    H = Ham(d, run / "vtot.dat", str(W / o.get("pp", "pp")), cell, j["ecut"])
    # CD is a q_z derivative of the states, so every in-plane node comes as a pair either side of the evaluation plane
    nodes = [np.array([a * kmax, b * kmax, (c + s) * kz]) for a, b in xy for c in kz0 for s in ((-dk, dk) if dk else (0,))]
    R = Model(H, H.embed(m0, u0), n, nodes, nv=NV, nc=NC, tol=tol, maxit=maxit)
    R.fit(([0 if mono else kmax / 2, kmax / 2, kz / 4], [kmax * 1.1 if mono else kmax / 2 * 1.1, kmax / 2 * 1.1, kz / 4 * 1.1]), deg=deg); R.save(mod); write(mod.with_suffix(".json"), made)
log("Gamma edges", [round(x, 3) for x in R.inorg["e_eV"]]); log("VBM", R.inorg["weights"][3], "CBM", R.inorg["weights"][4])
chk = {}      # QE solves at k-points that never entered the basis
for k, _, _, e in (read_qe(run / "out/x.save")[1] if "test" in o else []):
    if (abs(k[:2]) < 1.02 * kmax).all():
        b = R.bands(k, n - 20, min(n + 16, len(e))); ref = e[n - 20:min(n + 16, len(e))]; near = (ref > e[n - 1] - .6 / HA) & (ref < e[n] + .6 / HA)
        chk[str((k / BOHR).round(4).tolist())] = float(abs(b - ref)[near].max() * HA * 1e3)
log("max |band - QE| within 0.6 eV of the edges, meV:", chk)
vol = float(o.get("vol", 0)) or None
out = dict(job=j, opts=o, basis=int(R.nb), nodes=R.node_info, vnl_fit_err_eV=R.vnl_err, band_err_meV=chk, edges=R.inorg)
runs = [("I", {})] if o.get("brief") else [("I", {}), ("wrong_spin", dict(spin="yz")), ("no_spin", dict(spin="0")), ("no_nonlocal", {}), ("q_half", dict(q=5e-4)), ("coarse", dict(nk=24))]
for lb, kw in runs:
    R.nonlocal_v = lb != "no_nonlocal"
    s = spectrum(R, d, kmax, **{**dict(nk=int(o.get("nk", 32)), kzs=kz0, sym=sym, q=1e-3, vol=vol, nv=NV, nc=NC, lines_to=run / f"lines_{lab}.npz" if lb == "I" else None), **kw}); out[lb] = s
    log(lab, lb, "I = %.3f" % s["I"], {k: round(v, 2) for k, v in s["windows"].items()}, "Eg %.4f" % s["Eg_eV"], "complete to %.2f" % s["complete_to_eV"], s["nkpts"], "k")
json.dump(out, open(run / f"cd_{lab}.json", "w"))
