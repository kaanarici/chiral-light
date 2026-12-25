"""How much circular dichroism does a stack of twisted sheets give when the sheets carry the anisotropy calculated for the crystal?
python3 -B repro/03_texture_reading/calculated_sheets.py [--write]

The sheets are a model. Their absorption starts from a template inverted from the measured absorbance at each trial thickness. The two in-plane axes differ by the exciton splitting
and strength ratio calculated for six versions of the crystal (../06_direction) and by one static index difference, from the
dielectric tensor of the 298 K crystal in calculated_sheets.json. The splitting shifts the whole absorption curve. The sheets have
no handedness of their own. Archived stacks fitted to the gel films are evaluated too, on bare glass and on indium tin oxide (ITO)."""
import csv, json, sys
if not __debug__: sys.exit('Assertions required')
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; sys.path[:0] = [str(H), str(H.parent)]
import berreman_solver as sv, flat_search as fs, flat_twist as fl, orientation_limits
from printed.stored import differences, rounded, sizes
F = H/"calculated_sheets.json"; S = json.loads(F.read_text()); A = json.loads((H.parent/"06_direction/results.json").read_text())["in_plane"]; Z = np.load(H.parent/"06_direction/lines.npz")
MEASURED, RELAXED = ("t298", "t200", "t200_hn", "t100"), ("jana", "scan"); at = lambda nm: int(np.argmin(abs(fl.NM-nm))); STATIC = float(-np.diff(np.sqrt(S["dielectric_tensor"][:2]))[0])   # index along a minus index along b
SHEETS, DEPTHS = (2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 60), dict(M=(215., 239.39, 263.), H=(150., 200., 250., 350., 500.))
BARE = {k: v.copy() for k, v in fs.BASE.items()}
def ito(table):
    r = np.array([[float(x[k]) for k in ("wavelength_um", "n", "k")] for x in csv.DictReader((H/"ito_constants.csv").open()) if x["table"] == table])
    return np.interp(fl.NM/1e3, r[:, 0], r[:, 1])+1j*np.interp(fl.NM/1e3, r[:, 0], r[:, 2])
def support(index=None, thickness=0.):
    """put the films on an ITO layer, or back on bare glass, and re-derive their absorption from the measured absorbance"""
    if index is None: fl.COAT = None; fs.BASE.update(BARE)
    else: fl.COAT = (index, thickness); fs.BASE.update({k: fl.template(fl.ODC[k], fl.D[k]) for k in "MH"})
def sheet(t): v = A[t+"|fix20|6"]; return v["split"], STATIC, (v["ratio"]-1)/(v["ratio"]+1)   # the exciton polarised along a is the higher and the stronger one in all six versions
def scan(film, depth, versions, sheets, steps):
    """largest |CD| at 500 nm for each version, as (value, sheets, step)"""
    i, keep = np.array([at(500)]), (fl.D[film], fs.BASE[film]); fl.D[film] = depth; fs.BASE[film] = fl.template(fl.ODC[film], depth); out = {}
    for t in versions:
        a, b, e = sheet(t)
        for N in sheets: s = steps(N); v = abs(fs.spectra(np.array([[p, a, b, e] for p in s]), film, "one", N, i)[0][:, 0]); j = v.argmax(); out[t] = max(out.get(t, (0.,)), (float(v[j]), N, float(s[j])))
    fl.D[film], fs.BASE[film] = keep; return out
def largest():
    """largest |CD| at 500 nm (mdeg) over steps of 2 degrees, 2 to 60 sheets and the listed film thicknesses"""
    out = {}
    for film in "MH":
        for d in DEPTHS[film]:
            for t, v in scan(film, d, MEASURED+RELAXED, SHEETS, lambda N: np.arange(-90, 91, 2.)).items(): out[film+" "+t] = max(out.get(film+" "+t, 0.), v[0])
    return out
def finer():
    """298 K crystal, which gives the most of the four measured structures: up to 512 sheets, finer steps, and 1.0 M films up to 1 micrometre"""
    steps = lambda N: np.unique(np.r_[np.arange(-90, 90.1, .5), np.arange(-400, 401, 2)/N]); more = SHEETS+(120, 240, 512)
    return {f"{film} {d:g} nm": scan(film, d, ("t298",), more, steps)["t298"][0] for film, ds in (("M", DEPTHS["M"]), ("H", (500., 750., 1000.))) for d in ds}
def static_dependence():
    """1.0 M maxima of the measured structures for other static index differences: the values of the coarse and the fine mesh, then two and three times the one used"""
    global STATIC
    keep, out = STATIC, {}; coarse, fine = (float(-np.diff(np.sqrt(S[f"dielectric_tensor_{m}_mesh"][:2]))[0]) for m in ("coarse", "fine"))
    for name, v in (("coarse mesh", coarse), ("fine mesh", fine), ("twice", 2*keep), ("three times", 3*keep)): STATIC = v; out[name] = max(x[0] for d in DEPTHS["H"] for x in scan("H", d, MEASURED, SHEETS, lambda N: np.arange(-90, 91, 2.)).values())
    STATIC = keep; return out
def on_ito():
    """the same maxima on ITO of 50 to 200 nm with two published sets of constants, grouped into measured and relaxed structures"""
    out = {}
    for table in ("konig2014", "minenkov2024"):
        for d in (50., 100., 150., 200.): support(ito(table), d); v = largest(); out[f"{table} {d:g} nm"] = {f+" "+n: max(v[f+" "+t] for t in ts) for f in "MH" for n, ts in (("measured", MEASURED), ("relaxed", RELAXED))}
    support(); return out
def best_spectrum():
    """1.0 M setting, 298 K crystal: spectrum of the stack that gives the most at 500 nm on the scan of largest(), signed positive there"""
    v = max((scan("H", d, ("t298",), SHEETS, lambda N: np.arange(-90, 91, 2.))["t298"]+(d,) for d in DEPTHS["H"])); keep = fl.D["H"]
    fl.D["H"] = v[3]; fs.BASE["H"] = fl.template(fl.ODC["H"], v[3]); a, b, e = sheet("t298"); c = fs.spectra(np.array([[v[2], a, b, e]]), "H", "one", v[1])[0][0]; fl.D["H"] = keep; fs.BASE["H"] = BARE["H"]
    return dict(sheets=v[1], step=v[2], thickness=v[3], cd=c*np.sign(c[at(500)]))
def crystal_600():
    """estimated index difference of the crystal at 600 nm: size of the exciton part with the static term, plus size of the band-to-band part
    (gap placed at 2.65 eV, extinction 0.35 above it). An estimate, not a dielectric function calculated at 600 nm."""
    out = {}
    for t in MEASURED+RELAXED:
        a, b, _, _ = fs.indices(np.array([[0., *sheet(t)]]), "M", "one"); exciton = abs(float((a-b).real[0, at(600)]))
        x, y = (Z[f"band|{t}|{c}|S_E"].astype(float) for c in "xy"); e = 2.65-.3+.004*np.arange(len(x)); g = e > 2.65; k = .7*(y-x)/(x+y).max()
        out[t] = exciton+abs(2/np.pi*np.trapezoid((e*k/(e**2-(1239.84/600)**2))[g], e[g]))
    return out
def judged(w, tail=0):
    """deviations of an archived stack, which must meet every limit of flat_search.admissible(), with tail from 450 to 700 nm"""
    x, m = np.array([w["x"]]), w.get("model", "flex"); j = fs.judge(x, w["film"], m, w["N"]); ok = fs.admissible(j, w["film"], tail).all(); j = {k: float(v[0]) for k, v in j.items()}; a, b, _, _ = fs.indices(x, w["film"], m)
    if not ok: raise ValueError("an archived stack breaks a limit")
    below = dict(misfit_300_to_449=float((abs(fs.spectra(x, w["film"], m, w["N"])[0][0]-fl.CD[w["film"]])/fl.SD[w["film"]])[:at(450)].max())) if tail else {}   # not part of the fit
    return dict(below, sheets=w["N"], split=abs(float(x[0, 1])), misfit=j["z450"], misfit_to_700=j["zall"], tail=j["tail"], index_difference_600=abs(float((a-b).real[0, at(600)])), cd500=j["cd500"], cd516=j["cd516"])
def limited(w):
    """The stack must keep the fit_limits of calculated_sheets.json: the splitting and, at the five knots from 2.32 to 2.62 eV,
    the dichroism stay within the range calculated for the six versions. The sign counts: the axis with the higher exciton is the stronger one."""
    x = np.array(w["x"]); near = x[9:14]; L = S["fit_limits"]; (s0, s1), (e0, e1), low, high = L.values(); s, e = np.array([sheet(t) for t in MEASURED+RELAXED])[:, [0, 2]].T
    assert [round(v, 1) for v in (s.min(), s.max())] == [s0, s1] and e.min() <= e0 and e.max() >= e1
    inside = lambda v, lo, hi: bool(np.all((v >= lo-1e-9) & (v <= hi+1e-9)))
    if not (inside(x[1], s0, s1) and inside(near, e0, e1) and inside(x[5:9], -low, low) and inside(x[14:], -high, high)): raise ValueError("a stack leaves the calculated range")
    return judged(w)
def reflection(w):
    """600 to 700 nm: circular contrast (R+ - R-)/mean R of light reflected from the film side, and whether the reflected and transmitted
    contrasts have opposite signs at every wavelength from both sides. The outer glass surface is left out."""
    i, x = np.arange(at(600), 401), np.array([w["x"]]); a, b, step, d = fs.indices(x, w["film"], w.get("model", "flex")); a, b, N, out = a[0, i], b[0, i], w["N"], []
    for back in (False, True):
        layers = []
        for j in range(N):
            c, s = np.cos(np.radians(step[0, 0]*j)), np.sin(np.radians(step[0, 0]*j)); e = np.zeros((len(i), 3, 3), complex)
            e[:, 0, 0], e[:, 1, 1], e[:, 2, 2] = a*a*c*c+b*b*s*s, a*a*s*s+b*b*c*c, a*b; e[:, 0, 1] = e[:, 1, 0] = (a*a-b*b)*c*s; layers.append((e, np.eye(3), np.zeros((3, 3)), 2*np.pi*d[0, 0]/fl.NM[i]/N))
        if fl.COAT is not None: layers.append((fl.COAT[0][i][:, None, None]**2*np.eye(3), np.eye(3), np.zeros((3, 3)), 2*np.pi*fl.COAT[1]/fl.NM[i]))
        t, r = sv.stack(layers, 0., back); out.append((sv.helicity(t)[1], *sv.helicity(r)))
    return dict(reflected=float((2*out[0][2]/out[0][1]).mean()), opposite=bool(all((o[0]*o[2] < 0).all() for o in out)))
def fitted():
    """every archived stack on its own support"""
    W = json.loads((H/"witnesses.json").read_text()); full = {n: dict(film="H", N=W[n]["N"], x=W[n]["x"], model=W[n]["model"]) for n in ("H_tail_flex", "H_tail_six")}
    out = dict(stacks_checked={n: limited(w) for n, w in S["stacks"].items()}, plotted_stacks={n: judged(dict(film=f, N=4, x=W["shared_flex_4_4_"+f]["x"])) for n, f in (("0.3 M", "M"), ("1.0 M", "H"))},
               full_band={n: judged(w, 1) for n, w in full.items()}, reflection={n: reflection(w) for n, w in full.items()}, ito_stacks={n: {} for n in S["ito_stacks"]})
    for d in ("50", "100", "150", "200"):
        support(ito("minenkov2024"), float(d))
        for n, v in S["ito_stacks"].items(): out["ito_stacks"][n][d] = judged(v[d], 1) if "700" in n else limited(v[d])
        out["reflection"]["ITO "+d] = reflection(S["ito_stacks"]["1.0 M, 450 to 700 nm"][d])
    support(); return out
def red_flank(film):
    """Gaussian width (standard deviation, meV) with the red half-height distance of the film's absorption peak, 600-700 nm mean removed"""
    y, e = fl.ODC[film]-fl.ODC[film][300:].mean(), 1e3*fl.EV; j = 150+int(y[150:300].argmax()); r = j+int(np.argmax(y[j:] < y[j]/2))
    return float((e[j]-np.interp(y[j]/2, [y[r], y[r-1]], [e[r], e[r-1]]))/np.sqrt(2*np.log(2)))
def compute():
    return dict(input_sizes=sizes(H, "ito_constants.csv", "witnesses.json", "../06_direction/lines.npz"), static_difference=abs(STATIC), largest_cd500=largest(), largest_cd500_finer=finer(), largest_cd500_on_ito=on_ito(), largest_cd500_other_static=static_dependence(), crystal_difference_600=crystal_600(), **fitted(), measured_cd500={k: float(fl.CD[k][at(500)]) for k in "MH"},
               every_orientation={str(w): orientation_limits.limits(w) for w in (40, 50)}, narrow_lines={str(w): orientation_limits.narrow(w) for w in (1.5, 2)}, red_flank_width={k: red_flank(k) for k in "MH"},
               starting_curve_error={k: fl.template_error(fl.ODC[k], fl.D[k]) for k in "MH"})
def main():
    new = compute()
    if "--write" in sys.argv: S["results"] = rounded(new); F.write_text(json.dumps(S, indent=1)+"\n")
    wrong = differences(new, S["results"])
    if wrong: sys.exit("calculated_sheets: results differ from the archived values\n"+"\n".join(wrong[:20]))
    top, own, st = new["largest_cd500"], new["crystal_difference_600"], new["stacks_checked"]; m = lambda f, v: max(top[f+" "+t] for t in v)
    print("Sheets with the crystal's calculated anisotropy: up to %.0f and %.0f mdeg (measured structures), %.0f and %.0f (relaxed); film means %.0f and %.0f. On the four ITO thicknesses tested, maxima of about %.0f and %.0f (measured structures)." % (m("M", MEASURED), m("H", MEASURED), m("M", RELAXED), m("H", RELAXED), *new["measured_cd500"].values(), *(max(v[f+" measured"] for v in new["largest_cd500_on_ito"].values()) for f in "MH")))
    print("Index difference at 600 nm: crystal %.3f to %.3f (relaxed up to %.3f), exciton-band fits %.3f and %.2f. Every orientation: maxima of about %.2f (40 meV) and %.2f (50 meV) parts per thousand." % (min(own[t] for t in MEASURED), max(own[t] for t in MEASURED), max(own[t] for t in RELAXED), *(v["index_difference_600"] for v in st.values()), *(v["largest"] for v in new["every_orientation"].values())))
if __name__ == "__main__": main()
